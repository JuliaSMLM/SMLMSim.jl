# One physics step of a diffusion run: `update_system` (at the end), and what it uses: distances, orientation, placement,
# boundaries, the bound step, and the events of a step in the order of their times. When two molecules pair: pairing.jl.

# The angles of the Float64 displacement `v`: ϕ = atan(v2, v1), and in 3D θ = atan(hypot(v1, v2), v3), so nothing
# is squared and a tiny nonzero displacement keeps its direction (docs/src/diffusion/rules.md, Orientation); +x
# when `v` is exactly zero, so coincident partners get a fixed orientation and no NaN
_angles(v::NTuple{2,Float64}) = all(iszero, v) ? 0.0 : atan(v[2], v[1])
_angles(v::NTuple{3,Float64}) = all(iszero, v) ? (0.0, π / 2) : (atan(v[2], v[1]), atan(hypot(v[1], v[2]), v[3]))

# Half the bond along the Float64 displacement `v`: (r cos ϕ, r sin ϕ), or (r sin θ cos ϕ, r sin θ sin ϕ, r cos θ),
# with the angles of `v`; (r, 0, ...) when `v` is zero, with no random draw
function _half_bond(v::NTuple{2,Float64}, r::Float64)
    ϕ = _angles(v)
    return (r * cos(ϕ), r * sin(ϕ))
end
function _half_bond(v::NTuple{3,Float64}, r::Float64)
    all(iszero, v) && return (r, 0.0, 0.0)
    ϕ, θ = _angles(v)
    return (r * sin(θ) * cos(ϕ), r * sin(θ) * sin(ϕ), r * cos(θ))
end

# Separation of freshly dissociated partners with coordinates of type T: r_react plus a margin that
# survives rounding each coordinate to T (|coordinate| ≤ box_size + r_react), at least a relative 1e-9
# (for Float64 the relative term dominates unless box_size exceeds about 5e5 × r_react). Internal.
_unbind_spacing(params, ::Type{T}) where {T<:AbstractFloat} =
    max(params.r_react * (1 + 1e-9),
        params.r_react + 8 * Float64(eps(T)) * max(1.0, params.box_size + params.r_react))

"""
    _anchor(params, e1, e2, D1, D2) -> Union{Nothing,Int}

The `track_id` of the pair member that keeps its position, or `nothing` when the pair is not
anchored. A pair is anchored only when `params.pair_mobility == :min` and one member is immobile
(`D == 0`); that member is the anchor, and if both are immobile the one with the smaller `track_id`.
"""
function _anchor(params, e1, e2, D1::Real, D2::Real)
    (params.pair_mobility == :min && (D1 == 0 || D2 == 0)) || return nothing
    return D1 == 0 && (D2 != 0 || e1.track_id < e2.track_id) ? e1.track_id : e2.track_id
end

# Displacement from p to q on one axis in Float64, rounded once: q - p, less L*round((q - p)/L) when `L` is a box
# size (the minimum image). The subtraction's rounding error is carried (TwoSum), so the result is the exact
# displacement of the stored coordinates rounded once, exactly negated when p and q swap, and the plain difference
# when no image is taken (docs/src/diffusion/rules.md, Distance)
function _disp(p::Float64, q::Float64, L::Union{Nothing,Float64})
    d = q - p
    L === nothing && return d
    t = d - q
    return (d - L * _nimg(p, q, L)) + ((q - (d - t)) + (-p - t))
end

# The image index of q seen from p: round((q - p)/L) on the Float64 difference, which `_disp` and `_image` both
# take, so the image they measure and place is one
_nimg(p::Float64, q::Float64, L::Float64) = round((q - p) / L)

# `_disp` on each axis, and the one distance of formation and dissociation (its Euclidean norm), to the minimum
# image when `L` is `_period(params)` under periodic boundaries (`nothing`: the plain difference)
_dispv(p::NTuple{N,Float64}, q::NTuple{N,Float64}, L::Union{Nothing,Float64}) where {N} =
    ntuple(k -> _disp(p[k], q[k], L), Val(N))
# (scaled by its largest component first when squaring could underflow, below 2^-500, so no normal displacement
# measures as zero; the same value otherwise)
function _sep(p::NTuple{N,Float64}, q::NTuple{N,Float64}, L::Union{Nothing,Float64}) where {N}
    v = _dispv(p, q, L)
    m = maximum(abs, v)
    (m == 0 || m >= 0x1p-500) && return sqrt(sum(abs2, v))
    return m * sqrt(sum(abs2, v ./ m))
end
_period(params) = params.boundary == "reflecting" ? nothing : params.box_size

# `p` at the minimum image of its offset from `r` under periodic boundaries (the image `_disp` measures), in
# Float64; `p` itself under reflecting boundaries. For a position only: orientations come from `_dispv`
function _image(p::NTuple{N,Float64}, r::NTuple{N,Float64}, params) where {N}
    L = _period(params)
    return L === nothing ? p : ntuple(k -> p[k] - L * _nimg(r[k], p[k], L), Val(N))
end

# New positions of the two members of `_unbind` in the coordinate type T, by the dissociation rule
# (docs/src/diffusion/rules.md, Dissociation): `(ok, q1, q2)`, `ok` false when the construction cannot fit.
# `p1`, `p2` are their coordinates and `s` their separation (`_unbind_spacing`); under periodic
# boundaries the other member is taken at its minimum image. The anchor's own entry is its position.
function _unbind_positions(p1::NTuple{N,Float64}, p2::NTuple{N,Float64}, params, anchor, id1, s::Float64,
                           ::Type{T}) where {N,T<:AbstractFloat}
    box, reflecting = params.box_size, params.boundary == "reflecting"
    if anchor !== nothing
        a, m = anchor == id1 ? (p1, p2) : (p2, p1)
        ok, q = _place_from(a, _dir(_dispv(a, m, _period(params))), s, box, reflecting, T)
        at = ntuple(k -> T(a[k]), Val(N))
        return anchor == id1 ? (ok, at, q) : (ok, q, at)
    end
    u, c = _dir(_dispv(p1, p2, _period(params))), (p1 .+ _image(p2, p1, params)) ./ 2
    reflecting && return _place_centered(c, u, s, box, T)
    ok = all(ntuple(k -> s * abs(u[k]) <= box / 2, Val(N)))
    return ok, ntuple(k -> _inbox(T, mod(c[k] - (s / 2) * u[k], box), box), Val(N)),
           ntuple(k -> _inbox(T, mod(c[k] + (s / 2) * u[k], box), box), Val(N))
end

"""
    _unbind(m1, m2, params, D1, D2, unfit=nothing)

Place two freshly dissociated monomers at least `params.r_react` apart along their pair axis (the
minimum-image distance under periodic boundaries), so that they are not within formation
distance only because `d_dimer < r_react`. The distance is formation's (`_sep`, in
Float64 from the stored coordinates, each axis rounded once) with the minimum image under periodic
boundaries; partners `r_react` or more apart by it are returned unchanged. Under `pair_mobility = :min` an immobile member (both
immobile: the lower `track_id`, see `_anchor`) keeps its position and the other is placed from it
(mirrored across it on each axis it would leave a reflecting box); otherwise, including every pair under
`:fixed`, both move apart about their midpoint, shifted inward just far enough that both are inside a
reflecting box, or wrapped under periodic boundaries. Every placed coordinate is inside the box in the
coordinate type, and the separation carries a margin in that precision (`_unbind_spacing`), so Float32
partners are also beyond `r_react` after conversion. When that placement cannot fit along the pair's axis
(docs/src/diffusion/rules.md, Dissociation), the partners are left where the bond held them (0.7.1's
behaviour) and `unfit[]` is set, from which `simulate` warns once per run. Draws no random numbers and
changes positions only.

# Arguments
- `m1, m2`: The partners as monomers, where the bond held them
- `params`: Simulation parameters (`r_react`, `pair_mobility`, `box_size`, `boundary`)
- `D1, D2::Float64`: Monomer diffusion coefficients of `m1` and `m2`
- `unfit::Union{Nothing,Base.RefValue{Bool}}=nothing`: Set to `true` when the placement cannot fit

# Returns
- `Tuple`: The two monomers, moved apart if they were closer than `r_react`
"""
function _unbind(m1::E, m2::E, params, D1::Real, D2::Real,
                 unfit::Union{Nothing,Base.RefValue{Bool}}=nothing) where {E<:AbstractDiffusingEmitter}
    p1, p2 = _pos(m1), _pos(m2)
    _sep(p1, p2, _period(params)) >= params.r_react && return (m1, m2)
    T = typeof(m1.x)
    ok, q1, q2 = _unbind_positions(p1, p2, params, _anchor(params, m1, m2, D1, D2), m1.track_id,
                                   _unbind_spacing(params, T), T)
    ok && return (_at(m1, q1), _at(m2, q2))
    unfit === nothing || (unfit[] = true)
    return (m1, m2)
end

# The bound step's Float64 geometry: the center of `p1` and `p2` (the Float64 positions of
# `e1` and of its partner's minimum image) moved by the translation draws, and the half-bond
# `h` along the orientation of the Float64 displacement `v` from `e1` to `e2` moved by the
# rotation draws, in 0.7.1's draw order (docs/src/diffusion/rules.md, A bound pair and the
# box). Internal.
function _bound_step(p1::NTuple{2,Float64}, p2::NTuple{2,Float64}, diff_trans::Float64,
                     diff_rot::Float64,
                     d_dimer::Float64, dt::Float64, v::NTuple{2,Float64})
    σ_trans = sqrt(2 * diff_trans * dt)
    dx = rand(Normal(0, σ_trans))
    dy = rand(Normal(0, σ_trans))
    c = ((p1[1] + p2[1]) / 2 + dx, (p1[2] + p2[2]) / 2 + dy)
    σ_rot = sqrt(2 * diff_rot * dt)
    ϕ = _angles(v)
    ϕ += rand(Normal(0, σ_rot))
    r = d_dimer / 2
    return c, (r * cos(ϕ), r * sin(ϕ))
end

# `_bound_step` in 3D (rotation: `_turn`)
function _bound_step(p1::NTuple{3,Float64}, p2::NTuple{3,Float64}, diff_trans::Float64,
                     diff_rot::Float64,
                     d_dimer::Float64, dt::Float64, v::NTuple{3,Float64})
    σ_trans = sqrt(2 * diff_trans * dt)
    dx = rand(Normal(0, σ_trans))
    dy = rand(Normal(0, σ_trans))
    dz = rand(Normal(0, σ_trans))
    c = ((p1[1] + p2[1]) / 2 + dx, (p1[2] + p2[2]) / 2 + dy, (p1[3] + p2[3]) / 2 + dz)
    return c, _turn(v, diff_rot * dt, d_dimer / 2)
end

# The vector of length r along `v` after rotational diffusion by `x` = D_rot * dt: a random walk on the sphere
# in equal steps y of at most 0.1. One step is a normal displacement in the plane perpendicular to the
# direction, and the direction turns by its length along the great circle, so every direction turns alike and
# none is preferred in the long run. Its variance 2y(1 - y/3) on each axis makes the mean cosine exp(-2y) and
# the second moment exp(-6y) to second order in y: the decay rates are right to within 0.05% at any `x`.
# Beyond x = 5 the start is forgotten (exp(-10)), and the direction is drawn uniformly. Internal.
function _turn(v::NTuple{3,Float64}, x::Float64, r::Float64)
    if x > 5
        return r .* _dir((randn(), randn(), randn()))
    end
    n = max(1, ceil(Int, x / 0.1))
    y = x / n
    σ = sqrt(2 * y * (1 - y / 3))
    h = _half_bond(v, r)
    for _ in 1:n
        a, b = σ * randn(), σ * randn()
        α = hypot(a, b)
        α == 0 && continue   # no rotation leaves `_half_bond`'s value as it is
        ϕ, θ = _angles(h)
        u = (sin(θ) * cos(ϕ), sin(θ) * sin(ϕ), cos(θ))
        # along increasing ϕ, then θ
        w = (-a * sin(ϕ) + b * cos(θ) * cos(ϕ), a * cos(ϕ) + b * cos(θ) * sin(ϕ), -b * sin(θ))
        h = r .* (cos(α) .* u .+ (sin(α) / α) .* w)
    end
    return h
end

# Rigid-pair placement (docs/src/diffusion/rules.md, A bound pair and the box), shared by pair formation and
# bound motion.
# Positions are computed in Float64 from the partners' coordinates and returned in the coordinate
# type T, inside [0, _top(T, box)] on every axis. Internal.

# The largest value of T that is <= box, and x converted to T and clamped into [0, that value]
_top(::Type{T}, box::Float64) where {T<:AbstractFloat} = T(box) <= box ? T(box) : prevfloat(T(box))
_inbox(::Type{T}, x::Float64, box::Float64) where {T<:AbstractFloat} = clamp(T(x), zero(T), _top(T, box))

_coords(e::DiffusingEmitter2D) = (e.x, e.y)
_coords(e::DiffusingEmitter3D) = (e.x, e.y, e.z)
_pos(e::AbstractDiffusingEmitter) = Float64.(_coords(e))
_at(e::DiffusingEmitter2D{T}, p::NTuple{2,T}) where {T} =
    DiffusingEmitter2D{T}(p[1], p[2], e.photons, e.timestamp, e.frame, e.dataset, e.track_id, e.state, e.partner_id)
_at(e::DiffusingEmitter3D{T}, p::NTuple{3,T}) where {T} =
    DiffusingEmitter3D{T}(p[1], p[2], p[3], e.photons, e.timestamp, e.frame, e.dataset, e.track_id, e.state,
                          e.partner_id)

# x folded into [lo, hi] as often as it crosses either end (a triangle wave); lo when hi <= lo
function _fold(x::Float64, lo::Float64, hi::Float64)
    hi <= lo && return lo
    w = hi - lo
    y = mod(x - lo, 2w)
    return lo + (y <= w ? y : 2w - y)
end

# x reflected off the walls of [0, box] as often as it crosses them
function _reflect(x::Real, box::Float64)
    y = x < 0 ? -x : x > box ? 2box - x : x
    return 0 <= y <= box ? y : _fold(Float64(x), 0.0, box)
end

# Unit vector from p to q (their plain difference, through _disp); (1, 0, ...) when they coincide
_axis(p::NTuple{N,Float64}, q::NTuple{N,Float64}) where {N} = _dir(_dispv(p, q, nothing))

# Unit vector along the displacement v; (1, 0, ...) only when it is exactly zero. One too small to square
# without underflow is first scaled by its largest component, so it keeps its direction
function _dir(v::NTuple{N,Float64}) where {N}
    m = maximum(abs, v)
    m == 0 && return ntuple(k -> k == 1 ? 1.0 : 0.0, Val(N))
    w = m < 0x1p-500 ? v ./ m : v
    return w ./ sqrt(sum(abs2, w))
end

# The point `s` from the fixed point `a` along `u`. Reflecting: each axis that would leave the box
# [0, box] is mirrored across `a`, and `ok` is false when some axis fits neither way. Periodic: wrapped,
# and `ok` is false unless every s|u_k| <= box/2, so the offset is its own minimum image.
function _place_from(a::NTuple{N,Float64}, u::NTuple{N,Float64}, s::Float64, box::Float64, reflecting::Bool,
                     ::Type{T}) where {N,T<:AbstractFloat}
    fits(x) = 0 <= x <= box
    ok = all(ntuple(k -> reflecting ? fits(a[k] + s * u[k]) || fits(a[k] - s * u[k]) : s * abs(u[k]) <= box / 2, Val(N)))
    q = ntuple(Val(N)) do k
        x = a[k] + s * u[k]
        _inbox(T, reflecting ? (fits(x) ? x : a[k] - s * u[k]) : mod(x, box), box)
    end
    return ok, q
end

# Two points `s` apart along `u`, centered on `c`, in a reflecting box [0, box]: the center keeps
# (s/2)|u_k| from each wall, clamped there when placing, or folded into that interval as often as it
# crosses when moving (`reflect = true`); `ok` is false when some s|u_k| exceeds the box.
function _place_centered(c::NTuple{N,Float64}, u::NTuple{N,Float64}, s::Float64, box::Float64,
                         ::Type{T}; reflect::Bool=false) where {N,T<:AbstractFloat}
    h = ntuple(k -> (s / 2) * abs(u[k]), Val(N))
    ok = all(ntuple(k -> 2h[k] <= box, Val(N)))
    m = ntuple(k -> reflect ? _fold(c[k], h[k], box - h[k]) : clamp(c[k], h[k], box - h[k]), Val(N))
    return ok, ntuple(k -> _inbox(T, m[k] - (s / 2) * u[k], box), Val(N)), ntuple(k -> _inbox(T, m[k] + (s / 2) * u[k], box), Val(N))
end

# A pair just formed from monomers `e1`, `e2`, by the placement rule
# (docs/src/diffusion/rules.md, A bound pair and the box), in Float64 from the stored
# coordinates and the partner's minimum image, oriented along the Float64 displacement `v`
# from `e1` to `e2`, each end converted to the coordinate type once: an anchored pair keeps
# the anchor at its stored position and places the other partner `d_dimer` from it along `v`, or leaves it where it was when that cannot fit; a mobile pair
# is placed `d_dimer/2` either side of the midpoint, each end wrapped into the box under
# periodic boundaries, or in a reflecting box with an end outside moved to its midpoint
# shifted inward just enough (each end reflected on its own when it cannot fit). Internal.
function _place_pair(e1::E, e2::E, anchor::Union{Nothing,Int}, v::NTuple{N,Float64},
                     params::DiffusionSMLMConfig) where {N,E<:AbstractDiffusingEmitter}
    T = typeof(e1.x)
    box, reflecting = params.box_size, params.boundary == "reflecting"
    d1 = restamp(e1; state=:dimer, partner_id=e2.track_id)
    d2 = restamp(e2; state=:dimer, partner_id=e1.track_id)
    if anchor !== nothing
        fixed, mover = anchor == e1.track_id ? (e1, e2) : (e2, e1)
        a = _pos(fixed)
        u = _dir(anchor == e1.track_id ? v : .-v)
        ok, q = _place_from(a, u, params.d_dimer, box, reflecting, T)
        p = ok ? q : _coords(mover)
        return anchor == e1.track_id ? (_at(d1, _coords(e1)), _at(d2, p)) :
                                       (_at(d1, p), _at(d2, _coords(e2)))
    end
    p1 = _pos(e1)
    p2 = _image(_pos(e2), p1, params)
    c, h = (p1 .+ p2) ./ 2, _half_bond(v, params.d_dimer / 2)
    q1, q2 = c .- h, c .+ h
    if !reflecting
        return _put(d1, map(x -> mod(x, box), q1), box),
               _put(d2, map(x -> mod(x, box), q2), box)
    end
    fits(q) = all(x -> 0 <= x <= box, q)
    fits(q1) && fits(q2) && return _put(d1, q1, box), _put(d2, q2, box)
    ok, r1, r2 = _place_centered(c, _axis(p1, p2), params.d_dimer, box, T)
    ok && return _at(d1, r1), _at(d2, r2)
    return _put(d1, map(x -> _reflect(x, box), q1), box), _put(d2, map(x -> _reflect(x, box), q2), box)
end

# A mobile pair after a bound step, from its Float64 center `c` and half-bond `h` (`_bound_step`), with the
# boundary applied in Float64 and each end converted to the coordinate type once (`e1`, `e2` carry the other
# fields): under periodic boundaries the center is wrapped into the box and each end c ∓ h then wrapped; in a
# reflecting box with an end outside, the center folds off the walls moved in by each end's half-extent, keeping
# the carried direction and bond length (each end reflected on its own when it cannot fit). Internal.
function _move_pair(e1::E, e2::E, c::NTuple{N,Float64}, h::NTuple{N,Float64}, d_dimer::Float64,
                    params::DiffusionSMLMConfig) where {N,E<:AbstractDiffusingEmitter}
    box = params.box_size
    if params.boundary != "reflecting"
        cw = map(x -> mod(x, box), c)
        return _put(e1, map(x -> mod(x, box), cw .- h), box), _put(e2, map(x -> mod(x, box), cw .+ h), box)
    end
    q1, q2 = c .- h, c .+ h
    all(x -> 0 <= x <= box, q1) && all(x -> 0 <= x <= box, q2) && return _put(e1, q1, box), _put(e2, q2, box)
    ok, p1, p2 = _place_centered(c, h ./ (d_dimer / 2), d_dimer, box, typeof(e1.x); reflect=true)
    ok && return _at(e1, p1), _at(e2, p2)
    return _put(e1, map(x -> _reflect(x, box), q1), box), _put(e2, map(x -> _reflect(x, box), q2), box)
end

# `e` at the Float64 point `q`, converted to its coordinate type once and clamped into [0, box]
_put(e::AbstractDiffusingEmitter, q::NTuple{N,Float64}, box::Float64) where {N} =
    _at(e, map(x -> _inbox(typeof(e.x), x, box), q))

# One step in continuous time. Molecules move freely from event to event; an event is a pair that forms, where two paths
# meet (pairing.jl), or a pair that breaks. Events are taken in the order of their times, and the molecules of each go on
# from there.

# At the time `t` of a step the molecules `i` and `j` pair (`:forms`), their pair breaks (`:breaks`), or the test whether
# they pair goes on from there (`:look`), having stopped at an earlier event of one of them. An event holds only while
# neither molecule has been in another one: `gi` and `gj` are their counts of events. Internal.
struct PairEvent
    t::Float64
    kind::Symbol
    i::Int
    j::Int
    gi::Int
    gj::Int
end

# The molecules during one step. For each: `e`, as it was at the time `t0` of its last event; `D`, its monomer diffusion
# coefficient; `partner`, the index of its partner if bound, else 0; `gen`, its count of events; and if it is free its path,
# not put into the box: `p`, where it was at `t0`, `q`, where it ends the step, `known`, the points between drawn so far,
# in the order of time, and `reach`, how far from `p` it can get (but for a chance below 1e-6) plus half of r_react.
# `field` holds the maps of a landscape, on which the moves of a path are known from the start (`_trail`); `D_path` is the coefficient of
# the path between known points, `D` itself without maps. `next` is the time of the first pairing found for it so far. `events` are those to come, the next one last. Internal.
struct StepState{N,E}
    e::Vector{E}
    D::Vector{Float64}
    t0::Vector{Float64}
    p::Vector{NTuple{N,Float64}}
    q::Vector{NTuple{N,Float64}}
    known::Vector{Vector{Tuple{Float64,NTuple{N,Float64}}}}
    reach::Vector{Float64}
    next::Vector{Float64}
    partner::Vector{Int}
    gen::Vector{Int}
    events::Vector{PairEvent}
    field::Union{Nothing,LandscapeField}
    D_path::Vector{Float64}
end

# (behind those of the same time, so that a `:look` comes after the event it stopped at)
function _push_event!(s::StepState, t::Float64, kind::Symbol, i::Int, j::Int)
    ev = PairEvent(t, kind, i, j, s.gen[i], s.gen[j])
    insert!(s.events, searchsortedfirst(s.events, ev; by=x -> -x.t), ev)
    return nothing
end

# A point at the time f (0 to 1) of a Brownian path from p to q whose variance is v on each axis
_on_path(p::NTuple{N,Float64}, q::NTuple{N,Float64}, f::Float64, v::Float64) where {N} =
    ntuple(k -> p[k] + f * (q[k] - p[k]) + sqrt(v * f * (1 - f)) * randn(), Val(N))

# Where the path of the free molecule `i` is at the time `t` of a step of length `dt`, drawn between its neighbors in time
# and kept
function _at_time!(s::StepState, i::Int, t::Float64, dt::Float64)
    (t <= s.t0[i] || s.D[i] == 0) && return s.p[i]
    t >= dt && return s.q[i]
    known = s.known[i]
    n = searchsortedfirst(known, (t, s.p[i]); by=first)
    n <= length(known) && known[n][1] == t && return known[n][2]
    ta, a = n == 1 ? (s.t0[i], s.p[i]) : known[n-1]
    tb, b = n > length(known) ? (dt, s.q[i]) : known[n]
    x = _on_path(a, b, (t - ta) / (tb - ta), 2 * (s.D_path[i] * (tb - ta)))
    isempty(known) && (known = s.known[i] = sizehint!(similar(known, 0), 16))    # the empty list is shared
    insert!(known, n, (t, x))
    return x
end

# Whether the free molecules `i` and `j` start too far apart to meet: a quick test that leaves out nearly all pairs. The
# margin covers the rounding of the difference
function _far_apart(s::StepState, i::Int, j::Int, params)
    v, L = s.p[j] .- s.p[i], params.box_size
    params.boundary == "reflecting" || (v = v .- L .* round.(v ./ L))
    return sum(abs2, v) > (s.reach[i] + s.reach[j] + 1e-12 * L)^2
end

# Test whether the free molecules `i` and `j` pair between the time `t` and the end of the step, or, if one of them has an
# earlier pairing in view, until then
function _test_pair!(s::StepState, rule::PairingRule, i::Int, j::Int, t::Float64, params, dt::Float64)
    _far_apart(s, i, j, params) && return nothing
    stop = min(s.next[i] > t ? s.next[i] : Inf, s.next[j] > t ? s.next[j] : Inf)
    a, b = _at_time!(s, i, t, dt), _at_time!(s, j, t, dt)
    tp, forms = _first_pairing!(s, rule, i, j, t, dt, a, b, s.q[i], s.q[j], stop, params, dt)
    if forms
        s.next[i], s.next[j] = min(stop, tp), min(stop, tp)
        _push_event!(s, tp, :forms, i, j)
    elseif isfinite(tp)
        _push_event!(s, tp, :look, i, j)
    end
    return nothing
end

# Whether the molecules `i` and `j`, at a and b at the time t0 and at a1 and b1 at t1, pair between: `(t, true)` when they do
# at the time t, `(Inf, false)` when not, and `(t, false)` when the test stopped at the time t, at or after `stop`
function _first_pairing!(s::StepState, rule::PairingRule, i::Int, j::Int, t0::Float64, t1::Float64, a, b, a1, b1,
                         stop::Float64, params, dt::Float64)
    R, τ, D1, D2 = params.r_react, t1 - t0, s.D_path[i], s.D_path[j]
    d0, d1 = _distance(a, b, params), _distance(a1, b1, params)
    v = 2 * ((D1 + D2) * τ)
    # how far the distance can change on straight lines, and off them. Off the walls it changes no more than the
    # separation of the two paths, but a wall can turn one path back and not the other
    if params.boundary == "reflecting"
        move = _len(a1 .- a) + _len(b1 .- b)
        off = STRAY * (sqrt(2 * (D1 * τ)) + sqrt(2 * (D2 * τ)))
    else
        move = _len((b1 .- b) .- (a1 .- a))
        off = STRAY * sqrt(v)
    end
    (d0 + d1 - move) / 2 - R > off && return Inf, false
    t0 >= stop && return t0, false
    tm = t0 + τ / 2
    if _short(rule, t0, t1, v, move, R) || !(t0 < tm < t1) || !isfinite(v)
        t = _try!(s, rule, i, j, t0, t1, d0, d1, v, params, dt)
        return t, isfinite(t)
    end
    am, bm = _at_time!(s, i, tm, dt), _at_time!(s, j, tm, dt)
    t, forms = _first_pairing!(s, rule, i, j, t0, tm, a, b, am, bm, stop, params, dt)
    isfinite(t) && return t, forms
    return _first_pairing!(s, rule, i, j, tm, t1, am, bm, a1, b1, stop, params, dt)
end

# The molecule `i` is free from the time `t`: draw where it ends the step
function _set_free!(s::StepState{N}, i::Int, t::Float64, params, dt::Float64) where {N}
    p = _into_box(_pos(s.e[i]), params)      # a molecule can start outside
    if s.field === nothing
        σ = sqrt(2 * (s.D[i] * (dt - t)))
        q = ntuple(k -> p[k] + σ * randn(), Val(N))
        isempty(s.known[i]) || (s.known[i] = similar(s.known[i], 0))
    else
        s.known[i], q, s.D_path[i] = _trail(s.field, p, s.D[i] * s.field.mobility.most, params, t, dt)
        σ = sqrt(2 * (s.D_path[i] * (dt - t)))
    end
    s.p[i], s.q[i] = p, q
    s.reach[i] = _len(q .- p) + STRAY * σ + params.r_react / 2
    s.t0[i], s.next[i], s.partner[i] = t, Inf, 0
    return nothing
end

# The molecules `i` and `j` are a pair from the time `t`: draw when it breaks. The shortest hold, a millionth of the step,
# bounds the number of events in a step whatever `k_off` is
function _set_bound!(s::StepState, i::Int, j::Int, t::Float64, params, dt::Float64)
    s.partner[i], s.partner[j] = j, i
    s.t0[i] = s.t0[j] = t
    hold = -log(rand())
    params.k_off > 0 || return nothing
    tb = t + max(hold / params.k_off, 1e-6 * dt)
    tb < dt && _push_event!(s, tb, :breaks, i, j)
    return nothing
end

# Move the pair of `i` and `j` on to the time `t`: a rigid bond that translates and rotates, kept in the box
# (docs/src/diffusion/rules.md, A bound pair and the box). A pair held by an immobile partner stays, with no draws
function _move_bound!(s::StepState, i::Int, j::Int, t::Float64, params, dt::Float64)
    e1, e2, D1, D2 = s.e[i], s.e[j], s.D[i], s.D[j]
    _anchor(params, e1, e2, D1, D2) === nothing || return nothing
    D_pair, D_rot = _pair_motion(params, D1, D2)
    if s.field !== nothing
        s.e[i], s.e[j] = _roam_pair(s.field, e1, e2, D_pair, D_rot, params, t - s.t0[i], dt)
        return nothing
    end
    # the center from the partner's Float64 minimum image, never a rounded one, and the direction from the
    # minimum-image displacement; then the boundary, in Float64, and each end converted once
    p1 = _pos(e1)
    c, h = _bound_step(p1, _image(_pos(e2), p1, params), D_pair, D_rot, params.d_dimer, t - s.t0[i],
                       _dispv(p1, _pos(e2), _period(params)))
    s.e[i], s.e[j] = _move_pair(e1, e2, c, h, params.d_dimer, params)
    return nothing
end

# Take the event `ev`: the pair forms, by the placement rule, or it breaks and its partners are free, or its test goes on
function _take_event!(s::StepState, ev::PairEvent, rule::PairingRule, params, dt::Float64, unfit)
    i, j, t = ev.i, ev.j, ev.t
    ev.kind === :look && return _test_pair!(s, rule, i, j, t, params, dt)
    s.gen[i] += 1
    s.gen[j] += 1
    if ev.kind === :forms
        a, b = _into_box(_at_time!(s, i, t, dt), params), _into_box(_at_time!(s, j, t, dt), params)
        v = _dispv(a, b, _period(params))
        far = 1 - params.r_react / _len(v)
        if far > 0      # a first touch: the time was drawn knowing that they touch, the places were not
            g = s.D[i] / (s.D[i] + s.D[j])
            a, b = _into_box(a .+ (g * far) .* v, params), _into_box(b .- ((1 - g) * far) .* v, params)
        end
        e1, e2 = _put(s.e[i], a, params.box_size), _put(s.e[j], b, params.box_size)
        s.e[i], s.e[j] = _place_pair(e1, e2, _anchor(params, e1, e2, s.D[i], s.D[j]), v, params)
        _set_bound!(s, i, j, t, params, dt)
        return nothing
    end
    _move_bound!(s, i, j, t, params, dt)
    m1 = restamp(s.e[i]; state=:monomer, partner_id=nothing)
    m2 = restamp(s.e[j]; state=:monomer, partner_id=nothing)
    s.e[i], s.e[j] = params.r_react > 0 ? _release(rule, m1, m2, params, s.D[i], s.D[j], unfit) : (m1, m2)
    _set_free!(s, i, t, params, dt)
    _set_free!(s, j, t, params, dt)
    params.r_react > 0 || return nothing
    _test_pair!(s, rule, i, j, t, params, dt)
    for k in eachindex(s.e), m in (i, j)
        s.partner[k] == 0 && k != i && k != j && _test_pair!(s, rule, k, m, t, params, dt)
    end
    return nothing
end

# The step itself, but for the timestamps, compiled for the pairing rule and the dimension. `partner` holds the index of each
# molecule's partner, and holds it after the step
function _advance(e::Vector{E}, partner::Vector{Int}, D::Vector{Float64}, rule::PairingRule, params, dt::Float64,
                  unfit, ::NTuple{N,Float64}, field=nothing) where {E,N}
    n = length(e)
    points() = Vector{NTuple{N,Float64}}(undef, n)
    s = StepState{N,E}(copy(e), D, zeros(n), points(), points(), fill(Tuple{Float64,NTuple{N,Float64}}[], n), zeros(n),
                       fill(Inf, n), partner, zeros(Int, n), PairEvent[], field, field === nothing ? D : copy(D))
    for i in 1:n
        partner[i] == 0 ? _set_free!(s, i, 0.0, params, dt) : partner[i] > i && _set_bound!(s, i, partner[i], 0.0, params, dt)
    end
    if params.r_react > 0
        for i in 1:n-1, j in i+1:n
            partner[i] == 0 && partner[j] == 0 && _test_pair!(s, rule, i, j, 0.0, params, dt)
        end
    end
    while !isempty(s.events)
        ev = pop!(s.events)
        ev.gi == s.gen[ev.i] && ev.gj == s.gen[ev.j] && _take_event!(s, ev, rule, params, dt, unfit)
    end
    for i in 1:n
        if partner[i] == 0
            s.e[i] = _put(s.e[i], _into_box(s.q[i], params), params.box_size)
        elseif partner[i] > i
            _move_bound!(s, i, partner[i], dt, params, dt)
        end
    end
    return s.e
end

# Into how many equal parts a step is cut, so that the separation of two molecules changes by at most an eighth of the box in
# one, on each axis (standard deviation). The motion has no memory, so the result is the same process; in a longer part no two
# molecules could be told to be too far apart to meet. At most 1000 parts: beyond that only the time it takes grows
function _parts(D::Vector{Float64}, box::Float64, dt::Float64)
    length(D) > 1 || return 1
    x = 2 * (sum(partialsort(D, 1:2; rev=true)) * dt) / (box / 8)^2
    return x > 1 ? ceil(Int, min(x, 1000.0)) : 1
end

"""
    update_system(emitters::Vector{<:AbstractDiffusingEmitter}, params::DiffusionSMLMConfig, dt::Float64;
                  track_D=nothing, moved_immobile=nothing, split_unfit=nothing, field=nothing)

Move all molecules on by the time `dt`. Monomers diffuse with `track_D[track_id]` when the track has an entry,
otherwise with `params.diff_monomer`, and pair where their paths meet, by the rule `params.k_bind` gives
(`FirstTouch`, `BindingRate`); pairs move as rigid bodies and break at the rate `params.k_off`, at any time within the
step. The molecules keep their order.

# Arguments
- `emitters::Vector{<:AbstractDiffusingEmitter}`: Current emitters state
- `params::DiffusionSMLMConfig`: Simulation parameters
- `dt::Float64`: Time step
- `track_D::Union{Nothing,Dict{Int,Float64}}=nothing`: Per-track monomer diffusion coefficients
- `moved_immobile::Union{Nothing,Base.RefValue{Bool}}=nothing`: Set to `true` when, under `pair_mobility = :fixed`,
  a formation, a bound step or a dissociation moves a member whose monomer D is 0 (`simulate` warns once per run
  from it)
- `split_unfit::Union{Nothing,Base.RefValue{Bool}}=nothing`: Set to `true` when a dissociated pair closer than
  `r_react` cannot be placed `r_react` apart along its axis and stays where it is (`simulate` warns once per run
  from it)
- `field=nothing`: the prepared maps of a [`Landscape`](@ref), for a 2D run

# Returns
- `Vector{<:AbstractDiffusingEmitter}`: Updated emitters
"""
function update_system(emitters::Vector{<:AbstractDiffusingEmitter}, params::DiffusionSMLMConfig, dt::Float64;
                       track_D::Union{Nothing,Dict{Int,Float64}}=nothing,
                       moved_immobile::Union{Nothing,Base.RefValue{Bool}}=nothing,
                       split_unfit::Union{Nothing,Base.RefValue{Bool}}=nothing,
                       field::Union{Nothing,LandscapeField}=nothing)
    isempty(emitters) && return copy(emitters)
    index = Dict(e.track_id => i for (i, e) in enumerate(emitters))
    partner = [e.state == :dimer ? get(index, e.partner_id, 0) : 0 for e in emitters]
    lost = [e.state == :dimer && k == 0 for (e, k) in zip(emitters, partner)]
    if any(lost)
        e1 = emitters[findfirst(lost)]
        @warn "dimer partner $(e1.partner_id) of track $(e1.track_id) not found; the emitter is dropped, as in 0.7" maxlog=1
        return update_system(emitters[.!lost], params, dt; track_D, moved_immobile, split_unfit, field)
    end
    D = Float64[track_D === nothing ? params.diff_monomer : get(track_D, e.track_id, params.diff_monomer)
                for e in emitters]
    parts = params.r_react > 0 ? _parts(field === nothing ? D : D .* field.mobility.most, params.box_size, dt) : 1
    out = emitters
    for _ in 1:parts
        out = _advance(out, partner, D, _pairing_rule(params), params, dt / parts, split_unfit, _pos(first(emitters)), field)
    end
    out = [restamp(o; timestamp=e.timestamp + dt) for (o, e) in zip(out, emitters)]
    if moved_immobile !== nothing && params.pair_mobility == :fixed
        # one that starts outside the box is put into it, which is not a move
        home(e) = _coords(_put(e, _into_box(_pos(e), params), params.box_size))
        any(i -> D[i] == 0 && _coords(out[i]) != home(emitters[i]), eachindex(D)) && (moved_immobile[] = true)
    end
    return out
end
