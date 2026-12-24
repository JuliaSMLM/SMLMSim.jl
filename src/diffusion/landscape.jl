# A landscape that diffusing molecules feel: partly permeable line barriers in 2D. The settings (`LineBarriers`, `Landscape`),
# what a run prepares from them (`BarrierField`), and the step of one molecule among barriers (`_roam`).

"""
    LineBarriers(segments; permeability)

Straight barriers in the plane that diffusing molecules cross only now and then: part of a [`Landscape`](@ref).

# Arguments
- `segments`: the barriers, each given by its two ends, `((x1, y1), (x2, y2))` in μm, in the coordinates of the simulation box
  (0 to `box_size` on both axes). Segments that share an end form a longer or a closed barrier. The parts outside the box do nothing

# Keyword arguments
- `permeability`: the permeability κ in μm/s, one number for all or a vector with one for each segment. The flow of molecules
  through a barrier, per μm of its length, is κ times the difference of their density between its two sides. `0` is a wall
  that no molecule crosses, `Inf` is no barrier

# How to choose κ
Barriers across the motion at a distance `L` from each other reduce the diffusion coefficient over long times from `D` to
`D / (1 + D / (κ * L))`. So `κ = D / L` halves it.

# Example
```julia
barriers = LineBarriers([((2.0, 1.0), (2.0, 4.0)), ((2.0, 4.0), (5.0, 4.0))]; permeability=0.5)
```
"""
struct LineBarriers
    segments::Vector{NTuple{2,NTuple{2,Float64}}}
    permeability::Vector{Float64}       # one for each segment

    function LineBarriers(segments; permeability)
        point(p) = (length(p) == 2 || throw(ArgumentError("an end of a barrier must be (x, y), got $p")); (Float64(p[1]), Float64(p[2])))
        ends(s) = (length(s) == 2 || throw(ArgumentError("a barrier must be ((x1, y1), (x2, y2)), got $s")); (point(s[1]), point(s[2])))
        s = NTuple{2,NTuple{2,Float64}}[ends(x) for x in segments]
        all(x -> all(isfinite, x[1]) && all(isfinite, x[2]), s) || throw(ArgumentError("the ends of the barriers must be finite"))
        κ = permeability isa Real ? fill(Float64(permeability), length(s)) : collect(Float64, permeability)
        length(κ) == length(s) ||
            throw(ArgumentError("permeability must be one number or one for each segment: got $(length(κ)) for $(length(s)) segments"))
        all(>=(0), κ) || throw(ArgumentError("permeability must not be negative (μm/s; 0 for a wall, Inf for no barrier)"))
        return new(s, κ)
    end
end
Base.show(io::IO, b::LineBarriers) = print(io, "LineBarriers(", length(b.segments), " segments)")

"""
    Landscape(; barriers, resolution=0.005)

What the molecules of a 2D diffusion run feel where they are. Give it to [`simulate`](@ref) as `landscape`.

# Keyword arguments
- `barriers::LineBarriers`: partly permeable line barriers
- `resolution::Real=0.005`: the length in μm to which the paths are followed near a structure (standard deviation of a move on
  each axis). It should be well below the length of the barriers and the space between them. The results do not depend
  on the `dt` of the run: near a structure a step is cut into as many as this length asks for

# What it needs
A run in 2D whose molecules do not pair (`r_react = 0`).

# What holds
- A straight barrier is crossed at the rate its permeability gives, whatever `dt` is.
- Barriers do not gather or drive away molecules: the density at equilibrium is the same everywhere.
- Without barriers, or with `permeability = Inf`, a run is the same, number for number, as one without a landscape.

# Example
```julia
# a square lattice of barriers, 0.5 μm apart, in a box of 5 μm
lines = 0.25:0.5:5
grid = vcat([((x, 0.0), (x, 5.0)) for x in lines], [((0.0, y), (5.0, y)) for y in lines])
landscape = Landscape(barriers=LineBarriers(grid; permeability=0.2))
params = DiffusionSMLMConfig(box_size=5.0, density=10.0, diff_monomer=0.1, r_react=0.0, dt=0.002, t_max=2.0,
                             camera_framerate=500.0, camera_exposure=0.002)
smld, info = simulate(params; landscape)
```
"""
struct Landscape
    barriers::LineBarriers
    resolution::Float64

    function Landscape(; barriers::LineBarriers, resolution::Real=0.005)
        isfinite(resolution) && resolution > 0 || throw(ArgumentError("resolution must be finite and positive (μm), got $resolution"))
        return new(barriers, resolution)
    end
end

# One barrier ready for a run: its first end `a`, its direction `u` and length `len`, and its permeability `κ`. Internal.
struct Barrier
    a::NTuple{2,Float64}
    u::NTuple{2,Float64}
    len::Float64
    κ::Float64
end
_cross(u, v) = u[1] * v[2] - u[2] * v[1]
_dot(u, v) = u[1] * v[1] + u[2] * v[2]

# The barriers of a run and square cells of size `h` to find them by. The cells cover the box and `margin` around it, where the
# barriers are repeated: shifted for a periodic box, mirrored for a reflecting one, so a move that leaves the box meets what it would
# meet after it is put back. `items[first[c]:first[c+1]-1]` are the barriers in the cell c, and `rings[c]` is how many
# cells away the nearest cell with a barrier is, diagonal neighbors counting as one. Internal.
struct BarrierField
    barriers::Vector{Barrier}
    first::Vector{Int}
    items::Vector{Int}
    rings::Vector{Int}
    n::Int              # cells on a side
    h::Float64
    margin::Float64
    resolution::Float64
end

function BarrierField(landscape::Landscape, params)
    L, margin = params.box_size, params.box_size / 4
    barriers = Barrier[]
    copies = params.boundary == "reflecting" ? (x -> -x, identity, x -> 2L - x) : (x -> x - L, identity, x -> x + L)
    for ((p, q), κ) in zip(landscape.barriers.segments, landscape.barriers.permeability)
        isinf(κ) && continue
        inside = _clip(p, q, L)
        inside === nothing && continue
        for fx in copies, fy in copies
            a, b = map(r -> (fx(r[1]), fy(r[2])), inside)
            all(k -> max(a[k], b[k]) >= -margin && min(a[k], b[k]) <= L + margin, (1, 2)) || continue
            len = _len(b .- a)
            push!(barriers, Barrier(a, (b .- a) ./ len, len, κ))
        end
    end
    n = clamp(ceil(Int, 1.5 * sqrt(length(barriers))), 32, 2000)
    h = (L + 2margin) / n
    # the barriers in each cell: those that come within half a diagonal of its center, and a little more
    held = [Int[] for _ in 1:n^2]
    for (k, b) in enumerate(barriers)
        e = b.a .+ b.len .* b.u
        x, y = (_cells(min(b.a[i], e[i]), max(b.a[i], e[i]), margin, h, n) for i in (1, 2))
        for i in x, j in y
            center = ((i - 0.5) * h - margin, (j - 0.5) * h - margin)
            _apart(center, b) <= 0.7072h && push!(held[i + (j - 1) * n], k)
        end
    end
    return BarrierField(barriers, cumsum([1; length.(held)]), reduce(vcat, held; init=Int[]), _rings(.!isempty.(held), n),
                        n, h, margin, landscape.resolution)
end

# The part of the segment from p to q inside the box [0, L]^2, or `nothing`
function _clip(p, q, L)
    lo, hi, v = 0.0, 1.0, q .- p
    for k in (1, 2)
        if v[k] == 0
            0 <= p[k] <= L || return nothing
        else
            s, t = minmax(-p[k] / v[k], (L - p[k]) / v[k])
            lo, hi = max(lo, s), min(hi, t)
        end
    end
    a, b = p .+ lo .* v, p .+ hi .* v
    return lo < hi && a != b ? (a, b) : nothing
end

_cells(lo, hi, margin, h, n) = clamp(floor(Int, (lo + margin) / h) + 1, 1, n):clamp(floor(Int, (hi + margin) / h) + 1, 1, n)

# Distance of the point x from the barrier b
function _apart(x, b::Barrier)
    v = x .- b.a
    return _len(v .- clamp(_dot(v, b.u), 0.0, b.len) .* b.u)
end

# For each cell of an n × n grid, how many cells away the nearest one with `held` is: the larger of the distances along the two
# axes. A sweep forward and one backward give it exactly
function _rings(held, n)
    r = [x ? 0 : 2n for x in held]
    at(i, j) = 1 <= i <= n && 1 <= j <= n ? r[i + (j - 1) * n] : 2n
    for j in 1:n, i in 1:n
        r[i + (j - 1) * n] = min(at(i, j), 1 + min(at(i - 1, j), at(i - 1, j - 1), at(i, j - 1), at(i + 1, j - 1)))
    end
    for j in n:-1:1, i in n:-1:1
        r[i + (j - 1) * n] = min(at(i, j), 1 + min(at(i + 1, j), at(i + 1, j + 1), at(i, j + 1), at(i - 1, j + 1)))
    end
    return r
end

# A distance from x within which there is no barrier, at most the true one: from the cells when none is near, else measured
function _clearance(f::BarrierField, x)
    isempty(f.barriers) && return Inf
    i, j = (first(_cells(x[k], x[k], f.margin, f.h, f.n)) for k in (1, 2))
    ring = f.rings[i + (j - 1) * f.n]
    ring > 1 && return min((ring - 1) * f.h, f.margin)
    c = f.h
    for jj in max(1, j - 1):min(f.n, j + 1), ii in max(1, i - 1):min(f.n, i + 1)
        cell = ii + (jj - 1) * f.n
        for m in f.first[cell]:f.first[cell+1]-1
            c = min(c, _apart(x, f.barriers[f.items[m]]))
        end
    end
    return min(c, f.margin)
end

# The chance that a molecule passes a straight barrier when its free move of the duration τ ends beyond it; `z` is how far
# the move goes across the line. If it does not pass, it ends at the mirror image. This is exact for a straight barrier at any τ:
# with q = κ sqrt(τ/D), the density beyond is that of free diffusion times 2 sqrt(π) q erfcx(z / (2 sqrt(Dτ)) + 2q), the solution of
# the diffusion equation with a flow κ (difference of the density) through the line. It is 1 for κ -> Inf
function _pass_chance(κ::Float64, D::Float64, τ::Float64, z::Float64)
    κ == 0 && return 0.0
    q = κ * sqrt(τ / D)
    return min(1.0, 2 * sqrt(π) * q * erfcx(z / (2 * sqrt(D * τ)) + 2q))
end

# Where the free move `d` of the duration τ takes a molecule from x: along a straight line, on through the barriers it passes and
# mirrored by those it does not. The chance to pass depends only on the length of the whole move and on its direction at the
# barrier, so every path is as likely as its reverse, which keeps the density at equilibrium even
function _move_among(f::BarrierField, x0, d, D::Float64, τ::Float64)
    s = _len(d)
    s > f.margin && return x0       # longer than the repeated barriers reach: the chance is below 1e-6, and the molecule waits
    x, dir, left, last = x0, d ./ s, s, 0
    for _ in 1:100_000
        t, k = _first_hit(f, x, dir, left, last)
        k == 0 && return left == s ? x0 .+ d : x .+ left .* dir
        b = f.barriers[k]
        across = _cross(b.u, dir)
        x, left, last = x .+ t .* dir, left - t, k
        p = _pass_chance(b.κ, D, τ, s * abs(across))
        # mirrored: the part across the barrier turns; its normal is (-u2, u1)
        rand() < p || (dir = dir .- (2 * across) .* (-b.u[2], b.u[1]))
    end
    return x0       # caught in a corner too narrow to follow
end

# The first barrier on the way from x along `dir` for the length `left`, but for the one just met: `(t, k)`, k = 0 for none. Ends count
# as on the barrier with a margin of 1e-9 μm, so that nothing slips through where two of them join
function _first_hit(f::BarrierField, x, dir, left, last)
    e = x .+ left .* dir
    cx, cy = (_cells(min(x[i], e[i]), max(x[i], e[i]), f.margin, f.h, f.n) for i in (1, 2))
    best, found = left, 0
    for j in cy, i in cx
        cell = i + (j - 1) * f.n
        for m in f.first[cell]:f.first[cell+1]-1
            k = f.items[m]
            k == last && continue
            b = f.barriers[k]
            across = _cross(b.u, dir)
            across == 0 && continue
            v = b.a .- x
            t = _cross(b.u, v) / across
            -1e-12 <= t <= best || continue
            -1e-9 <= _dot(t .* dir .- v, b.u) <= b.len + 1e-9 || continue
            best, found = max(t, 0.0), k
        end
    end
    return best, found
end

# How many standard deviations a path of Brownian motion stays within, but for a chance below 1e-6
const FAR = 5.5

# The place, `dt` later, of a molecule at x with the diffusion coefficient D. Far from barriers it moves freely for as long as it
# cannot reach one; near them in moves of the size `resolution`. How long a move lasts depends only on where it starts
function _roam(f::BarrierField, x::NTuple{2,Float64}, D::Float64, params, dt::Float64)
    D == 0 && (randn(); randn(); return x)      # the draws a free step makes too
    left, shortest = dt, f.resolution^2 / 2D
    while true
        c = _clearance(f, x)
        τ = min(left, max(shortest, (c / FAR)^2 / 2D))
        σ = sqrt(2 * (D * τ))
        d = (σ * randn(), σ * randn())
        x = _into_box(_len(d) < c ? x .+ d : _move_among(f, x, d, D, τ), params)
        left -= τ
        left > 1e-12 * dt || return x
    end
end

# One step of a run with a landscape: every molecule on its own
function _step_in(f::BarrierField, emitters::Vector{E}, track_D::Dict{Int,Float64}, params) where {E<:AbstractDiffusingEmitter}
    return E[restamp(_put(e, _roam(f, _into_box(_pos(e), params), get(track_D, e.track_id, params.diff_monomer), params, params.dt),
                          params.box_size); timestamp=e.timestamp + params.dt) for e in emitters]
end

# What a run with a landscape must be
function _check_landscape(params, emitters)
    params.ndims == 2 || throw(ArgumentError("a landscape needs a run in 2D (ndims = 2)"))
    params.r_react == 0 || throw(ArgumentError("a landscape needs molecules that do not pair: set r_react = 0"))
    any(e -> e.state == :dimer, emitters) && throw(ArgumentError("a landscape needs molecules that are not in pairs"))
    all(e -> e isa DiffusingEmitter2D{Float64}, emitters) || throw(ArgumentError("a landscape needs 2D molecules with Float64 coordinates"))
    return nothing
end
