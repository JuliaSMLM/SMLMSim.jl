# A landscape that diffusing molecules feel in 2D: partly permeable line barriers, a diffusion coefficient that depends on the
# place, and binding to a structure of lines. The settings (`LineBarriers`, `MobilityMap`, `LineBinding`, `Landscape`), what a run
# prepares from them (`LandscapeField`), and the step of one molecule (`_roam`).

"""
    LineBarriers(segments; permeability)

Straight barriers in the plane that diffusing molecules cross only now and then: part of a [`Landscape`](@ref).

# Arguments
- `segments`: the barriers, each given by its two ends, `((x1, y1), (x2, y2))` in μm, in the coordinates of the simulation box
  (0 to `box_size` on both axes). Segments that share an end form a longer or a closed barrier. Where segments lie on each other they
  count as one, with the smallest permeability. The parts outside the box do nothing; `simulate` warns of segments wholly outside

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
        s = _segments(segments)
        κ = permeability isa Real ? fill(Float64(permeability), length(s)) : collect(Float64, permeability)
        length(κ) == length(s) ||
            throw(ArgumentError("permeability must be one number or one for each segment: got $(length(κ)) for $(length(s)) segments"))
        all(>=(0), κ) || throw(ArgumentError("permeability must not be negative (μm/s; 0 for a wall, Inf for no barrier)"))
        return new(s, κ)
    end
end
Base.show(io::IO, b::LineBarriers) = print(io, "LineBarriers(", length(b.segments), " segments)")

# Segments as users give them, each `((x1, y1), (x2, y2))`
function _segments(segments)
    point(p) = length(p) == 2 ? (Float64(p[1]), Float64(p[2])) : throw(ArgumentError("the end of a segment must be (x, y), got $p"))
    ends(s) = length(s) == 2 ? (point(s[1]), point(s[2])) : throw(ArgumentError("a segment must be ((x1, y1), (x2, y2)), got $s"))
    s = NTuple{2,NTuple{2,Float64}}[ends(x) for x in segments]
    all(x -> all(isfinite, x[1]) && all(isfinite, x[2]), s) || throw(ArgumentError("the ends of the segments must be finite"))
    return s
end

"""
    MobilityMap(values; pixel_size)
    MobilityMap(f, box_size; pixel_size=0.02)

A diffusion coefficient that depends on the place: part of a [`Landscape`](@ref). The diffusion coefficient of a molecule is its own
(`diff_monomer`, or its share of `monomer_mobility`) times the value of the map where it is.

# Arguments
- `values::AbstractMatrix`: the factors, one for each pixel, not negative. As in an image, the first index goes along y and the
  second along x, and the pixel `[1, 1]` is the corner at (0, 0). The map must cover the box of the run
- `f`: a function of the place, `f(x, y)` in μm, taken at the center of each pixel of a box of `box_size`

# Keyword arguments
- `pixel_size::Real`: the side of a pixel in μm

# Which diffusion
The density `c` follows `∂c/∂t = ∇·(D ∇c)`: at equilibrium it is the same everywhere, and molecules drift by `∇D` toward faster
places on average (the isothermal, or anti-Itô, convention, which holds for a membrane without forces on the molecules). A slow place does not gather
molecules; for that use [`LineBinding`](@ref). Molecules neither enter nor leave a place with the value 0; for walls, use
`LineBarriers` with `permeability = 0`, which hold at corners too.

# Example
```julia
slow_center = MobilityMap((x, y) -> hypot(x - 2.5, y - 2.5) < 1 ? 0.2 : 1.0, 5.0)
```
"""
struct MobilityMap
    values::Matrix{Float64}
    pixel_size::Float64

    function MobilityMap(values::AbstractMatrix; pixel_size::Real)
        isempty(values) && throw(ArgumentError("the map has no pixels"))
        all(v -> isfinite(v) && v >= 0, values) || throw(ArgumentError("the values of the map must be finite and not negative"))
        isfinite(pixel_size) && pixel_size > 0 || throw(ArgumentError("pixel_size must be finite and positive (μm), got $pixel_size"))
        return new(Matrix{Float64}(values), pixel_size)
    end
end
function MobilityMap(f, box_size::Real; pixel_size::Real=0.02)
    0 < pixel_size <= box_size < Inf || throw(ArgumentError("pixel_size must be positive and not above box_size"))
    n = ceil(Int, box_size / pixel_size * (1 - 1e-9))
    return MobilityMap([f((i - 0.5) * pixel_size, (j - 0.5) * pixel_size) for j in 1:n, i in 1:n]; pixel_size)
end
Base.show(io::IO, m::MobilityMap) =
    print(io, "MobilityMap(", join(size(m.values), " × "), " pixels of ", m.pixel_size, " μm, ", minimum(m.values), " to ", maximum(m.values), ")")

"""
    LineBinding(segments; distance, k_on, k_off)

Binding to a structure made of lines: part of a [`Landscape`](@ref). A free molecule within `distance` of a segment binds
at the rate `k_on`, stays where it is while it is bound, and comes off at the rate `k_off`. Its records have the state `:bound`.

# Arguments
- `segments`: the lines, as for [`LineBarriers`](@ref). They only bind: to hinder molecules too, give the same segments to `LineBarriers`

# Keyword arguments
- `distance::Real`: how close to a line a molecule can bind, in μm
- `k_on::Real`: the rate of binding while within `distance`, 1/s. More than one line within `distance` does not raise it
- `k_off::Real`: the rate of coming off, 1/s

# At equilibrium
With `a` the share of the box within `distance` of a line, the share of time a molecule is bound is `K / (1 + K)`, with
`K = a * k_on / k_off`.
"""
struct LineBinding
    segments::Vector{NTuple{2,NTuple{2,Float64}}}
    distance::Float64
    k_on::Float64
    k_off::Float64

    function LineBinding(segments; distance::Real, k_on::Real, k_off::Real)
        isfinite(distance) && distance > 0 || throw(ArgumentError("distance must be finite and positive (μm), got $distance"))
        for (name, k) in (("k_on", k_on), ("k_off", k_off))
            isfinite(k) && k >= 0 || throw(ArgumentError("$name must be finite and not negative (1/s), got $k"))
        end
        return new(_segments(segments), distance, k_on, k_off)
    end
end
Base.show(io::IO, b::LineBinding) =
    print(io, "LineBinding(", length(b.segments), " segments, distance ", b.distance, " μm, k_on ", b.k_on, "/s, k_off ", b.k_off, "/s)")

"""
    Landscape(; barriers=nothing, mobility=nothing, binding=nothing, resolution=0.005)

What the molecules of a 2D diffusion run feel where they are. Give it to [`simulate`](@ref) as `landscape`.

# Keyword arguments
- `barriers::Union{Nothing,LineBarriers}`: partly permeable line barriers ([`LineBarriers`](@ref))
- `mobility::Union{Nothing,MobilityMap}`: a diffusion coefficient that depends on the place ([`MobilityMap`](@ref))
- `binding::Union{Nothing,LineBinding}`: binding to lines ([`LineBinding`](@ref))
- `resolution::Real=0.005`: the length in μm to which paths are followed near a structure, and everywhere on a map (standard deviation
  of a move on each axis, at most). It should be well below the length of the segments, the space between them, the places that differ
  on the map and the binding distance (the manual page gives the size of the errors). The results do not depend on the `dt` of
  the run: a step is cut into as many moves as this length asks for

# What it needs
A run in 2D whose molecules do not pair (`r_react = 0`).

# What holds
- A straight barrier is crossed at the rate its permeability gives, whatever `dt` is, also where the mobility changes exactly at it.
  Where it changes beside it, closer than about twice the `resolution`, the rate is off (see the manual).
- Neither barriers nor the mobility gather or drive away molecules: the density of free molecules at equilibrium is the same everywhere.
- What has no effect changes nothing: with no segments, `permeability = Inf`, a map of ones or `k_on = 0`, a run is the same, number
  for number, as one without a landscape.

# Example
```julia
# a square lattice of barriers, 0.5 μm apart, in a box of 5 μm; molecules are slower near its center and bind to the lines
lines = 0.25:0.5:5
grid = vcat([((x, 0.0), (x, 5.0)) for x in lines], [((0.0, y), (5.0, y)) for y in lines])
landscape = Landscape(
    barriers=LineBarriers(grid; permeability=0.2),
    mobility=MobilityMap((x, y) -> hypot(x - 2.5, y - 2.5) < 1 ? 0.5 : 1.0, 5.0),
    binding=LineBinding(grid; distance=0.02, k_on=20.0, k_off=5.0)
)
params = DiffusionSMLMConfig(box_size=5.0, density=10.0, diff_monomer=0.1, r_react=0.0, dt=0.002, t_max=2.0,
                             camera_framerate=500.0, camera_exposure=0.002)
smld, info = simulate(params; landscape)
```
"""
struct Landscape
    barriers::Union{Nothing,LineBarriers}
    mobility::Union{Nothing,MobilityMap}
    binding::Union{Nothing,LineBinding}
    resolution::Float64

    function Landscape(; barriers::Union{Nothing,LineBarriers}=nothing, mobility::Union{Nothing,MobilityMap}=nothing,
                       binding::Union{Nothing,LineBinding}=nothing, resolution::Real=0.005)
        isfinite(resolution) && resolution > 0 || throw(ArgumentError("resolution must be finite and positive (μm), got $resolution"))
        return new(barriers, mobility, binding, resolution)
    end
end

# One segment ready for a run: its first end `a`, its direction `u` and length `len`, and its permeability `κ`. Internal.
struct Segment
    a::NTuple{2,Float64}
    u::NTuple{2,Float64}
    len::Float64
    κ::Float64
end
_cross(u, v) = u[1] * v[2] - u[2] * v[1]
_dot(u, v) = u[1] * v[1] + u[2] * v[2]

# The segments of a run and square cells of size `h` to find them by. The cells cover the box and `margin` around it, where the
# segments are repeated: shifted for a periodic box, mirrored for a reflecting one, so a move that leaves the box meets what it would
# meet after it is put back. `items[first[c]:first[c+1]-1]` are the segments in the cell c, and `rings[c]` is how many
# cells away the nearest cell with a segment is, diagonal neighbors counting as one. Internal.
struct SegmentCells
    segments::Vector{Segment}
    first::Vector{Int}
    items::Vector{Int}
    rings::Vector{Int}
    n::Int              # cells on a side
    h::Float64
    margin::Float64
end

function SegmentCells(ends, κs, params)
    L, margin = params.box_size, params.box_size / 4
    segments = Segment[]
    copies = params.boundary == "reflecting" ? (x -> -x, identity, x -> 2L - x) : (x -> x - L, identity, x -> x + L)
    outside = 0
    for ((p, q), κ) in zip(ends, κs)
        inside = _clip(p, q, L)
        inside === nothing && (outside += 1; continue)
        for fx in copies, fy in copies
            a, b = map(r -> (fx(r[1]), fy(r[2])), inside)
            all(k -> max(a[k], b[k]) >= -margin && min(a[k], b[k]) <= L + margin, (1, 2)) || continue
            len = _len(b .- a)
            push!(segments, Segment(a, (b .- a) ./ len, len, κ))
        end
    end
    outside > 0 && @warn string("$outside of the $(length(ends)) segments of the landscape lie outside the box, 0 to $L μm on both axes, and do nothing; ",
                                "segments are given in μm, in the coordinates of the box")
    n = clamp(ceil(Int, 1.5 * sqrt(length(segments))), 32, 2000)
    h = (L + 2margin) / n
    # the segments in each cell: those that come within half a diagonal of its center, and a little more
    held = [Int[] for _ in 1:n^2]
    for (k, b) in enumerate(segments)
        e = b.a .+ b.len .* b.u
        x, y = (_cells(min(b.a[i], e[i]), max(b.a[i], e[i]), margin, h, n) for i in (1, 2))
        for i in x, j in y
            center = ((i - 0.5) * h - margin, (j - 0.5) * h - margin)
            _apart(center, b) <= 0.7072h && push!(held[i + (j - 1) * n], k)
        end
    end
    return SegmentCells(segments, cumsum([1; length.(held)]), collect(Int, Iterators.flatten(held)), _rings(.!isempty.(held), n), n, h, margin)
end

# The mobility map of a run: `shares[i, j]` is the factor for x in the pixel i and y in the pixel j, over `most`, the largest one;
# `least` is the smallest share above 0. No pixels: the factor is `most` everywhere. Internal.
struct MobilityCells
    shares::Matrix{Float64}
    h::Float64
    most::Float64
    least::Float64
end

MobilityCells(::Nothing, params) = MobilityCells(zeros(0, 0), 1.0, 1.0, 1.0)
function MobilityCells(map::MobilityMap, params)
    L, h = params.box_size, map.pixel_size
    n = ceil(Int, L / h * (1 - 1e-9))
    all(>=(n), size(map.values)) ||
        throw(ArgumentError("the mobility map covers $(size(map.values, 2) * h) × $(size(map.values, 1) * h) μm (x, y), less than the box of $L μm"))
    v = permutedims(map.values[1:n, 1:n])
    most = maximum(v)
    allequal(v) && return MobilityCells(zeros(0, 0), h, most, 1.0)
    return MobilityCells(v ./ most, h, most, minimum(x -> x > 0 ? x : Inf, v) / most)
end

# The pixel of x, which can be outside the box, and the factor there over the largest one
function _pixel(m::MobilityCells, x, params)
    n, (i, j) = size(m.shares, 1), _into_box(x, params) ./ m.h
    return clamp(floor(Int, i) + 1, 1, n) + (clamp(floor(Int, j) + 1, 1, n) - 1) * n
end
_share(m::MobilityCells, x, params) = isempty(m.shares) ? 1.0 : m.shares[_pixel(m, x, params)]

# All that a run needs of its landscape. Internal.
struct LandscapeField
    barriers::SegmentCells
    mobility::MobilityCells
    sites::SegmentCells
    distance::Float64
    k_on::Float64
    k_off::Float64
    resolution::Float64
end

function LandscapeField(l::Landscape, params)
    walls = l.barriers === nothing ? Int[] : findall(isfinite, l.barriers.permeability)
    barriers = isempty(walls) ? SegmentCells((), (), params) : SegmentCells(l.barriers.segments[walls], l.barriers.permeability[walls], params)
    b = l.binding === nothing ? LineBinding((); distance=1.0, k_on=0.0, k_off=0.0) : l.binding
    return LandscapeField(barriers, MobilityCells(l.mobility, params), SegmentCells(b.segments, fill(Inf, length(b.segments)), params),
                          b.distance, b.k_on, b.k_off, l.resolution)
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

_cell(x, margin, h, n) = clamp(floor(Int, (x + margin) / h) + 1, 1, n)
_cells(lo, hi, margin, h, n) = _cell(lo, margin, h, n):_cell(hi, margin, h, n)

# Distance of the point x from the segment b
function _apart(x, b::Segment)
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

# A distance from x within which there is no segment, at most the true one: from the cells when none is near, else measured
function _clearance(f::SegmentCells, x)
    isempty(f.segments) && return Inf
    i, j = _cell(x[1], f.margin, f.h, f.n), _cell(x[2], f.margin, f.h, f.n)
    ring = f.rings[i + (j - 1) * f.n]
    ring > 1 && return min((ring - 1) * f.h, f.margin)
    c = f.h
    for jj in max(1, j - 1):min(f.n, j + 1), ii in max(1, i - 1):min(f.n, i + 1)
        cell = ii + (jj - 1) * f.n
        for m in f.first[cell]:f.first[cell+1]-1
            c = min(c, _apart(x, f.segments[f.items[m]]))
        end
    end
    return min(c, f.margin)
end

# Whether a segment comes within the distance r of x
function _within(f::SegmentCells, x, r)
    for j in _cells(x[2] - r, x[2] + r, f.margin, f.h, f.n), i in _cells(x[1] - r, x[1] + r, f.margin, f.h, f.n)
        cell = i + (j - 1) * f.n
        for m in f.first[cell]:f.first[cell+1]-1
            _apart(x, f.segments[f.items[m]]) <= r && return true
        end
    end
    return false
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

# Where the free move `d` of the duration τ takes a molecule from x0: along a straight line, on through the barriers it passes and
# mirrored by those it does not. `D` is the largest coefficient it can have on the map, with which its moves are drawn.
#
# With a map the whole move is accepted with the chance (harmonic mean of the coefficient along the path) / D, and else the molecule
# stays. So it diffuses with the coefficient of the place, and where that changes, the flow across is the one of two layers in series,
# however long the moves are (along a change it is a little low, in proportion to their length). For the chance to pass a barrier, a
# move that goes on into another coefficient counts as one with g = a b log(b/a) / (b - a), a and b the two coefficients, which is the
# mean of that harmonic mean over all moves across.
#
# All these chances are the same for a path and its reverse, which keeps the density at equilibrium even
function _move_among(field::LandscapeField, x0, d, D::Float64, τ::Float64, params)
    f, m, s = field.barriers, field.mobility, _len(d)
    s > f.margin && return x0       # longer than the repeated barriers reach: the chance is below 1e-6, and the molecule waits
    x, dir, left, last, slowness = x0, d ./ s, s, 0, 0.0
    for _ in 1:10_000
        t, k = _first_hit(f, x, dir, left, last)
        slowness += _slowness(m, x, dir, t, params)
        if k == 0
            x1 = left == s ? x0 .+ d : x .+ left .* dir
            isempty(m.shares) && return x1
            blocked = _share(m, x0, params) == 0 || _share(m, x1, params) == 0
            return blocked || rand() * slowness > s ? x0 : x1
        end
        b = f.segments[k]
        normal, across = (-b.u[2], b.u[1]), _cross(b.u, dir)
        x, left, last = x .+ t .* dir, left - t, k
        g = _between(_share(m, x .+ 1e-6 .* normal, params), _share(m, x .- 1e-6 .* normal, params))
        rand() < _pass_chance(g > 0 ? b.κ / g : 0.0, D, τ, s * abs(across)) || (dir = dir .- (2 * across) .* normal)
    end
    return x0       # caught in a corner too narrow to follow
end

# The length t from x along `dir`, each part of it divided by the share of the mobility there: from the middles of eight equal parts
# when it leaves the pixel
function _slowness(m::MobilityCells, x, dir, t, params)
    isempty(m.shares) && return t
    k = _pixel(m, x, params)
    k == _pixel(m, x .+ t .* dir, params) && return t / m.shares[k]
    total = 0.0
    for i in 1:8
        total += 1 / _share(m, x .+ ((i - 0.5) / 8 * t) .* dir, params)
    end
    return t / 8 * total
end
_between(a, b) = a == b ? a : a == 0 || b == 0 ? 0.0 : a * b * log1p((b - a) / a) / (b - a)

# The first barrier on the way from x along `dir` for the length `left`, but for the one just met: `(t, k)`, k = 0 for none. Ends count
# as on the barrier with a margin of 1e-9 μm, so that nothing slips through where two of them join. Barriers that lie on each other
# count as one, with the smallest permeability
function _first_hit(f::SegmentCells, x, dir, left, last)
    e = x .+ left .* dir
    cx = _cells(min(x[1], e[1]), max(x[1], e[1]), f.margin, f.h, f.n)
    cy = _cells(min(x[2], e[2]), max(x[2], e[2]), f.margin, f.h, f.n)
    best, found = left, 0
    for j in cy, i in cx
        cell = i + (j - 1) * f.n
        for m in f.first[cell]:f.first[cell+1]-1
            k = f.items[m]
            k == last && continue
            b = f.segments[k]
            across = _cross(b.u, dir)
            across == 0 && continue
            v = b.a .- x
            off = _cross(b.u, v)
            t = off / across
            -2e-12 <= t <= best + 1e-12 || continue
            -1e-9 <= _dot(t .* dir .- v, b.u) <= b.len + 1e-9 || continue
            # one that lies on the barrier just met has been met with it
            last > 0 && abs(off) <= 1e-9 && abs(_cross(b.u, f.segments[last].u)) <= 1e-9 && continue
            # of two at the same distance, the less permeable one
            found > 0 && t >= best - 1e-12 && b.κ >= f.segments[found].κ && continue
            best, found = max(t, 0.0), k
        end
    end
    return min(best, left), found
end

# How many standard deviations a path of Brownian motion stays within, but for a chance below 1e-6
const FAR = 5.5

# Where a molecule at x is `dt` later, and whether it is bound. D is the largest coefficient it can have on the map. Far from barriers
# and binding sites it moves freely for as long as it cannot get to one; near them, or on a map, in moves of the size `resolution`.
# How long a move lasts depends only on where it starts
function _roam(f::LandscapeField, x::NTuple{2,Float64}, bound::Bool, D::Float64, params, dt::Float64)
    k, mapped = f.k_on + f.k_off, !isempty(f.mobility.shares)
    left, shortest = dt, f.resolution^2 / 2D
    # on a map, moves short enough that about 20 of them are accepted in dt in the slowest place, so that it diffuses there and does not
    # jump now and then; at most 1000 moves
    mapped && (shortest = min(shortest, max(f.mobility.least / 20, 1e-3) * dt))
    while true
        near = f.k_on > 0 ? max(0.0, _clearance(f.sites, x) - f.distance) : Inf     # no farther than where binding begins
        wall = mapped ? 0.0 : _clearance(f.barriers, x)
        τ = min(left, D > 0 ? max(shortest, (min(wall, near) / FAR)^2 / 2D) : Inf)
        s = 0.0
        if !bound
            σ = sqrt(2 * (D * τ))
            d = (σ * randn(), σ * randn())
            s = _len(d)
            x = _into_box(s < wall || s == 0 ? x .+ d : _move_among(f, x, d, D, τ, params), params)
        end
        # binding and coming off at one place, exact for any τ
        if bound || (s >= near && _within(f.sites, x, f.distance))
            rand() * k < (bound ? f.k_off : f.k_on) * -expm1(-k * τ) && (bound = !bound)
        end
        left -= τ
        left > 1e-12 * dt || return x, bound
    end
end

# One step of a run with a landscape: every molecule on its own
_step_in(f::LandscapeField, emitters::Vector{<:AbstractDiffusingEmitter}, track_D::Dict{Int,Float64}, params) =
    map(e -> _step_in(f, e, get(track_D, e.track_id, params.diff_monomer), params), emitters)
function _step_in(f::LandscapeField, e::AbstractDiffusingEmitter, D::Float64, params)
    x, bound = _roam(f, _into_box(_pos(e), params), e.state == :bound, D * f.mobility.most, params, params.dt)
    return restamp(_put(e, x, params.box_size); timestamp=e.timestamp + params.dt, state=bound ? :bound : :monomer)
end

# What a run with a landscape must be
function _check_landscape(params, emitters)
    params.ndims == 2 || throw(ArgumentError("a landscape needs a run in 2D (ndims = 2)"))
    params.r_react == 0 || throw(ArgumentError("a landscape needs molecules that do not pair: set r_react = 0"))
    any(e -> e.state == :dimer, emitters) && throw(ArgumentError("a landscape needs molecules that are not in pairs"))
    all(e -> e isa DiffusingEmitter2D{Float64}, emitters) || throw(ArgumentError("a landscape needs 2D molecules with Float64 coordinates"))
    return nothing
end
