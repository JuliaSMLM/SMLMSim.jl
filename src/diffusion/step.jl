# One physics step of a diffusion run: `update_system` (at the end), and what it uses: distances,
# orientation, placement, boundaries, diffusion, binding and unbinding.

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

"""
    can_dimerize(e1::AbstractDiffusingEmitter, e2::AbstractDiffusingEmitter, r_react::Float64, period=nothing)

Check if two emitters can form a dimer: both are monomers and their distance is below `r_react`. The
distance is measured in Float64 from the stored coordinates, each axis's difference rounded once, to the
minimum image when `period` is the box size of periodic boundaries (docs/src/diffusion/rules.md, Distance);
dissociation measures the same distance, so a pair it leaves in place cannot pass this check, unless its
placement cannot fit (the partners then stay where they are).

# Arguments
- `e1::AbstractDiffusingEmitter`: First emitter
- `e2::AbstractDiffusingEmitter`: Second emitter
- `r_react::Float64`: Reaction radius in microns
- `period::Union{Nothing,Float64}=nothing`: The box size under periodic boundaries (`_period(params)`), or
  `nothing` for the plain difference

# Returns
- `Bool`: True if emitters can form a dimer
"""
function can_dimerize(e1::AbstractDiffusingEmitter, e2::AbstractDiffusingEmitter, r_react::Float64,
                      period::Union{Nothing,Float64}=nothing)
    e1.state == :monomer &&
    e2.state == :monomer &&
    _sep(_pos(e1), _pos(e2), period) < r_react
end

"""
    should_dissociate(e::AbstractDiffusingEmitter, k_off::Float64, dt::Float64)

Check if a dimer should dissociate based on stochastic rate.

# Arguments
- `e::AbstractDiffusingEmitter`: Emitter to check
- `k_off::Float64`: Dissociation rate (s⁻¹)
- `dt::Float64`: Time step (s)

# Returns
- `Bool`: True if dimer should dissociate
"""
function should_dissociate(e::AbstractDiffusingEmitter, k_off::Float64, dt::Float64)
    e.state == :dimer && rand() < k_off * dt
end

"""
    dissociate(e::DiffusingEmitter2D, emitters::Vector{<:AbstractDiffusingEmitter})

Create two new monomers from a dimer.

# Arguments
- `e::DiffusingEmitter2D`: Emitter part of a dimer
- `emitters::Vector{<:AbstractDiffusingEmitter}`: All emitters in the system

# Returns
- `Tuple{DiffusingEmitter2D, DiffusingEmitter2D}`: Two new emitters in monomer state
"""
function dissociate(e::DiffusingEmitter2D{T}, emitters::Vector{<:AbstractDiffusingEmitter}) where T <: AbstractFloat
    # Find partner
    if isnothing(e.partner_id)
        error("Emitter is not part of a dimer")
    end
    
    partner_idx = findfirst(em -> em.track_id == e.partner_id, emitters)
    if isnothing(partner_idx)
        error("Partner emitter not found")
    end
    
    partner = emitters[partner_idx]
    
    # Create new monomer emitters at same positions
    m1 = DiffusingEmitter2D{T}(
        e.x, e.y,           # Position
        e.photons,          # Photons
        e.timestamp,        # Timestamp
        e.frame,            # Frame
        e.dataset,          # Dataset
        e.track_id,          # ID
        :monomer,           # State
        nothing             # Partner ID
    )
    
    m2 = DiffusingEmitter2D{T}(
        partner.x, partner.y,  # Position
        partner.photons,       # Photons
        partner.timestamp,     # Timestamp
        partner.frame,         # Frame
        partner.dataset,       # Dataset
        partner.track_id,       # ID
        :monomer,              # State
        nothing                # Partner ID
    )
    
    return (m1, m2)
end

"""
    dissociate(e::DiffusingEmitter3D, emitters::Vector{<:AbstractDiffusingEmitter})

Create two new monomers from a 3D dimer.

# Arguments
- `e::DiffusingEmitter3D`: Emitter part of a dimer
- `emitters::Vector{<:AbstractDiffusingEmitter}`: All emitters in the system

# Returns
- `Tuple{DiffusingEmitter3D, DiffusingEmitter3D}`: Two new emitters in monomer state
"""
function dissociate(e::DiffusingEmitter3D{T}, emitters::Vector{<:AbstractDiffusingEmitter}) where T <: AbstractFloat
    # Find partner
    if isnothing(e.partner_id)
        error("Emitter is not part of a dimer")
    end
    
    partner_idx = findfirst(em -> em.track_id == e.partner_id, emitters)
    if isnothing(partner_idx)
        error("Partner emitter not found")
    end
    
    partner = emitters[partner_idx]
    
    # Create new monomer emitters at same positions
    m1 = DiffusingEmitter3D{T}(
        e.x, e.y, e.z,      # Position
        e.photons,          # Photons
        e.timestamp,        # Timestamp
        e.frame,            # Frame
        e.dataset,          # Dataset
        e.track_id,         # ID
        :monomer,           # State
        nothing             # Partner ID
    )
    
    m2 = DiffusingEmitter3D{T}(
        partner.x, partner.y, partner.z,  # Position
        partner.photons,                  # Photons
        partner.timestamp,                # Timestamp
        partner.frame,                    # Frame
        partner.dataset,                  # Dataset
        partner.track_id,                 # ID
        :monomer,                         # State
        nothing                           # Partner ID
    )
    
    return (m1, m2)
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
minimum-image distance under periodic boundaries), so that the formation check (`can_dimerize`) cannot
re-capture them at the next step only because `d_dimer < r_react`. The distance is formation's (`_sep`, in
Float64 from the stored coordinates, each axis rounded once) with the minimum image under periodic
boundaries; partners `r_react` or more apart by it are returned unchanged. Under `pair_mobility = :min` an immobile member (both
immobile: the lower `track_id`, see `_anchor`) keeps its position and the other is placed from it
(mirrored across it on each axis it would leave a reflecting box); otherwise, including every pair under
`:fixed`, both move apart about their midpoint, shifted inward just far enough that both are inside a
reflecting box, or wrapped under periodic boundaries. Every placed coordinate is inside the box in the
coordinate type, and the separation carries a margin in that precision (`_unbind_spacing`), so Float32
partners are also beyond `r_react` after conversion. When that placement cannot fit along the pair's axis
(docs/src/diffusion/rules.md, Dissociation), the partners are left where `dissociate` put them (0.7.1's
behaviour) and `unfit[]` is set, from which `simulate` warns once per run. Draws no random numbers and
changes positions only.

# Arguments
- `m1, m2`: The monomers returned by `dissociate`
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

"""
    diffuse(e::DiffusingEmitter2D, diff_coef::Float64, dt::Float64)

Create a new emitter with updated position based on Brownian motion.

# Arguments
- `e::DiffusingEmitter2D`: Emitter to update
- `diff_coef::Float64`: Diffusion coefficient (μm²/s)
- `dt::Float64`: Time step (s)

# Returns
- `DiffusingEmitter2D`: New emitter with updated position
"""
function diffuse(e::DiffusingEmitter2D{T}, diff_coef::Float64, dt::Float64) where T <: AbstractFloat
    σ = sqrt(2 * diff_coef * dt)
    
    # Apply Brownian motion
    new_x = e.x + rand(Normal(0, σ))
    new_y = e.y + rand(Normal(0, σ))
    
    # Create new emitter with updated position
    DiffusingEmitter2D{T}(
        new_x, new_y,       # Updated position
        e.photons,          # Photons
        e.timestamp + dt,   # Updated timestamp
        e.frame,            # Frame
        e.dataset,          # Dataset
        e.track_id,         # ID
        e.state,            # State
        e.partner_id        # Partner ID
    )
end

"""
    diffuse(e::DiffusingEmitter3D, diff_coef::Float64, dt::Float64)

Create a new 3D emitter with updated position based on Brownian motion.

# Arguments
- `e::DiffusingEmitter3D`: Emitter to update
- `diff_coef::Float64`: Diffusion coefficient (μm²/s)
- `dt::Float64`: Time step (s)

# Returns
- `DiffusingEmitter3D`: New emitter with updated position
"""
function diffuse(e::DiffusingEmitter3D{T}, diff_coef::Float64, dt::Float64) where T <: AbstractFloat
    σ = sqrt(2 * diff_coef * dt)
    
    # Apply Brownian motion
    new_x = e.x + rand(Normal(0, σ))
    new_y = e.y + rand(Normal(0, σ))
    new_z = e.z + rand(Normal(0, σ))
    
    # Create new emitter with updated position
    DiffusingEmitter3D{T}(
        new_x, new_y, new_z,  # Updated position
        e.photons,            # Photons
        e.timestamp + dt,     # Updated timestamp
        e.frame,              # Frame
        e.dataset,            # Dataset
        e.track_id,           # ID
        e.state,              # State
        e.partner_id          # Partner ID
    )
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
# the anchor at its stored position and places the other partner `d_dimer` from it along the
# axis to its minimum image, or leaves it where it was when that cannot fit; a mobile pair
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
        u = _dir(_dispv(a, _pos(mover), _period(params)))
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

"""
    apply_boundary(e::AbstractDiffusingEmitter, box_size::Float64, boundary::String)

Apply boundary conditions to an emitter (generic fallback).

# Arguments
- `e::AbstractDiffusingEmitter`: Emitter to apply boundary to
- `box_size::Float64`: Simulation box size in microns
- `boundary::String`: Boundary condition type ("periodic" or "reflecting")

# Returns
- `AbstractDiffusingEmitter`: Emitter with boundary conditions applied
"""
function apply_boundary(e::AbstractDiffusingEmitter, box_size::Float64, boundary::String)
    error("No boundary method implemented for $(typeof(e))")
end

"""
    apply_boundary(e::DiffusingEmitter2D, box_size::Float64, boundary::String)

Apply boundary conditions to a 2D emitter.

# Arguments
- `e::DiffusingEmitter2D`: Emitter to apply boundary to
- `box_size::Float64`: Simulation box size in microns
- `boundary::String`: Boundary condition type ("periodic" or "reflecting")

# Returns
- `DiffusingEmitter2D`: New emitter with position constrained to the box
"""
function apply_boundary(e::DiffusingEmitter2D{T}, box_size::Float64, boundary::String) where T <: AbstractFloat
    new_x = e.x
    new_y = e.y
    
    if boundary == "periodic"
        new_x = mod(new_x, box_size)
        new_y = mod(new_y, box_size)
    else  # reflecting
        new_x = _reflect(new_x, box_size)
        new_y = _reflect(new_y, box_size)
    end
    
    # Inside [0, box_size] in T: a Float32 coordinate can round past the wall
    new_x, new_y = _inbox(T, Float64(new_x), box_size), _inbox(T, Float64(new_y), box_size)

    # Only create a new emitter if the position changed
    if new_x != e.x || new_y != e.y
        return DiffusingEmitter2D{T}(
            new_x, new_y,      # Updated position
            e.photons,         # Photons
            e.timestamp,       # Timestamp
            e.frame,           # Frame
            e.dataset,         # Dataset
            e.track_id,        # ID
            e.state,           # State
            e.partner_id       # Partner ID
        )
    else
        return e
    end
end

"""
    apply_boundary(e::DiffusingEmitter3D, box_size::Float64, boundary::String)

Apply boundary conditions to a 3D emitter.

# Arguments
- `e::DiffusingEmitter3D`: Emitter to apply boundary to
- `box_size::Float64`: Simulation box size in microns
- `boundary::String`: Boundary condition type ("periodic" or "reflecting")

# Returns
- `DiffusingEmitter3D`: New emitter with position constrained to the box
"""
function apply_boundary(e::DiffusingEmitter3D{T}, box_size::Float64, boundary::String) where T <: AbstractFloat
    new_x = e.x
    new_y = e.y
    new_z = e.z
    
    if boundary == "periodic"
        new_x = mod(new_x, box_size)
        new_y = mod(new_y, box_size)
        new_z = mod(new_z, box_size)
    else  # reflecting
        new_x = _reflect(new_x, box_size)
        new_y = _reflect(new_y, box_size)
        new_z = _reflect(new_z, box_size)
    end
    
    # Inside [0, box_size] in T: a Float32 coordinate can round past the wall
    new_x, new_y, new_z = _inbox(T, Float64(new_x), box_size), _inbox(T, Float64(new_y), box_size),
                          _inbox(T, Float64(new_z), box_size)

    # Only create a new emitter if the position changed
    if new_x != e.x || new_y != e.y || new_z != e.z
        return DiffusingEmitter3D{T}(
            new_x, new_y, new_z,  # Updated position
            e.photons,            # Photons
            e.timestamp,          # Timestamp
            e.frame,              # Frame
            e.dataset,            # Dataset
            e.track_id,           # ID
            e.state,              # State
            e.partner_id          # Partner ID
        )
    else
        return e
    end
end

# Under :fixed, note in `flag` a pair step (formation, bound motion or dissociation) that moved an immobile member. Internal.
function _note_immobile!(flag, params::DiffusionSMLMConfig, D1, D2, e1, e2, d1, d2)
    (flag === nothing || params.pair_mobility != :fixed) && return nothing
    ((D1 == 0 && _coords(d1) != _coords(e1)) || (D2 == 0 && _coords(d2) != _coords(e2))) && (flag[] = true)
    return nothing
end

"""
    update_system(emitters::Vector{<:AbstractDiffusingEmitter}, params::DiffusionSMLMConfig, dt::Float64;
                  track_D=nothing, moved_immobile=nothing, split_unfit=nothing)

Update all emitters based on Smoluchowski diffusion dynamics. Monomers diffuse with
`track_D[track_id]` when the track has an entry, otherwise with `params.diff_monomer`.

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

# Returns
- `Vector{<:AbstractDiffusingEmitter}`: Updated emitters
"""
function update_system(emitters::Vector{<:AbstractDiffusingEmitter}, params::DiffusionSMLMConfig, dt::Float64;
                       track_D::Union{Nothing,Dict{Int,Float64}}=nothing,
                       moved_immobile::Union{Nothing,Base.RefValue{Bool}}=nothing,
                       split_unfit::Union{Nothing,Base.RefValue{Bool}}=nothing)
    monomer_D(id) = track_D === nothing ? params.diff_monomer : get(track_D, id, params.diff_monomer)
    # Create new array for updated emitters
    new_emitters = Vector{eltype(emitters)}()
    
    # Create a set of IDs that have been processed
    processed = Set{Int}()
    
    # Process all emitters
    for (i, e1) in enumerate(emitters)
        e1.track_id in processed && continue
        
        if e1.state == :monomer
            # Check if this monomer forms a dimer with any other monomer
            found_dimer = false
            
            for j in i+1:length(emitters)
                e2 = emitters[j]
                e2.track_id in processed && continue
                e2.state == :monomer || continue
                
                if can_dimerize(e1, e2, params.r_react, _period(params))
                    # Create new dimer pair
                    D1, D2 = monomer_D(e1.track_id), monomer_D(e2.track_id)
                    # Under :min an immobile partner keeps its position (both immobile: the lower track_id)
                    anchor = _anchor(params, e1, e2, D1, D2)
                    # The placement rule, once in Float64, oriented along the Float64
                    # minimum-image displacement (+x only when it is exactly zero)
                    v = _dispv(_pos(e1), _pos(e2), _period(params))
                    d1, d2 = _place_pair(e1, e2, anchor, v, params)
                    _note_immobile!(moved_immobile, params, D1, D2, e1, e2, d1, d2)
                    push!(new_emitters, d1, d2)
                    push!(processed, e1.track_id, e2.track_id)
                    found_dimer = true
                    break
                end
            end
            
            # If didn't form a dimer, update as monomer
            if !found_dimer
                # Apply diffusion
                new_e = diffuse(e1, monomer_D(e1.track_id), dt)
                
                # Apply boundary conditions
                new_e = apply_boundary(new_e, params.box_size, params.boundary)
                
                push!(new_emitters, new_e)
                push!(processed, e1.track_id)
            end
        elseif e1.state == :dimer && !(e1.track_id in processed)
            # Check for dissociation
            if should_dissociate(e1, params.k_off, dt)
                # Find partner and create two new monomers
                m1, m2 = dissociate(e1, emitters)
                D1, D2 = monomer_D(m1.track_id), monomer_D(m2.track_id)
                u1, u2 = _unbind(m1, m2, params, D1, D2, split_unfit)
                _note_immobile!(moved_immobile, params, D1, D2, m1, m2, u1, u2)
                m1, m2 = u1, u2
                
                # Apply diffusion to each new monomer
                m1 = diffuse(m1, monomer_D(m1.track_id), dt)
                m2 = diffuse(m2, monomer_D(m2.track_id), dt)
                
                # Apply boundary conditions
                m1 = apply_boundary(m1, params.box_size, params.boundary)
                m2 = apply_boundary(m2, params.box_size, params.boundary)
                
                push!(new_emitters, m1, m2)
                push!(processed, e1.track_id, e1.partner_id)
            else
                # Find partner and update dimer
                partner_idx = findfirst(e -> e.track_id == e1.partner_id, emitters)
                if !isnothing(partner_idx) && !(emitters[partner_idx].track_id in processed)
                    e2 = emitters[partner_idx]
                    
                    D1, D2 = monomer_D(e1.track_id), monomer_D(e2.track_id)
                    D_pair, rot = _pair_motion(params, D1, D2)
                    if _anchor(params, e1, e2, D1, D2) !== nothing
                        # An immobile partner pins the pair: no translation, rotation or RNG draws
                        d1 = restamp(e1; timestamp=e1.timestamp + dt)
                        d2 = restamp(e2; timestamp=e2.timestamp + dt)
                    else
                        # Apply dimer diffusion to the bond (the center from the partner's
                        # Float64 minimum image, never a rounded one), oriented along the
                        # Float64 minimum-image displacement; then the boundary to the pair
                        # as a rigid body, in Float64, each end converted once
                        v = _dispv(_pos(e1), _pos(e2), _period(params))
                        p1 = _pos(e1)
                        c, h = _bound_step(p1, _image(_pos(e2), p1, params), D_pair, rot,
                                           params.d_dimer, dt, v)
                        d1, d2 = _move_pair(restamp(e1; timestamp=e1.timestamp + dt),
                                            restamp(e2; timestamp=e2.timestamp + dt), c, h, params.d_dimer, params)
                        _note_immobile!(moved_immobile, params, D1, D2, e1, e2, d1, d2)
                    end
                    
                    push!(new_emitters, d1, d2)
                    push!(processed, e1.track_id, e2.track_id)
                else
                    @warn "dimer partner $(e1.partner_id) of track $(e1.track_id) not found; the emitter is dropped, as in 0.7" maxlog=1
                end
            end
        end
    end
    
    return new_emitters
end
