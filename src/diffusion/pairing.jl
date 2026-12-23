# When two free molecules pair, and where the partners of a broken pair start.
#
# Each free molecule ends a step at a normal displacement from its start. Given both ends, the path of the separation of
# two molecules between them is a Brownian bridge, so whether it came within the reaction radius can be sampled, and
# the length of the step does not decide it (Clifford and Green, Mol. Phys. 57:123, 1986; Johnston et al., 2018 MATRIX
# Annals, "Accurate particle-based reaction algorithms for fixed timestep simulators"). The bridge is sampled at its
# middle, and again at the middle of each half, only where the path can come near the radius, until a part is so short
# that the sphere is flat to it.

"""
    PairingRule

How two molecules within `r_react` of each other pair: [`FirstTouch`](@ref) or [`BindingRate`](@ref). `simulate` takes
it from `k_bind`. A new rule needs a method of `_meet`, when and where a pair forms on a path, and of `_release`, where
the partners of a broken pair start. Internal.
"""
abstract type PairingRule end

"""
    FirstTouch <: PairingRule

Two molecules pair as soon as they are within `r_react`; the partners of a broken pair start at the bond's length, or
just outside `r_react` when the bond is shorter. Internal.
"""
struct FirstTouch <: PairingRule end

"""
    BindingRate <: PairingRule

Two molecules pair at the rate `k` (1/s) while they are within `r_react` (Doi, J. Phys. A 9:1465, 1976), and the
partners of a broken pair start at a random separation within it. Each move then has its reverse (detailed balance), so
the fraction bound at equilibrium follows from `k`, `r_react` and `k_off` alone. Internal.
"""
struct BindingRate <: PairingRule
    k::Float64
end

_pairing_rule(params) = isinf(params.k_bind) ? FirstTouch() : BindingRate(params.k_bind)

# The length of a vector; no normal one measures as zero
function _len(v)
    s = sum(abs2, v)
    return 1e-290 < s < Inf ? sqrt(s) : hypot(v...)
end

# The distance of the origin from the segment from a to b
function _segment_distance(a::NTuple{N,Float64}, b::NTuple{N,Float64}) where {N}
    d = b .- a
    dd = sum(abs2, d)
    s = dd == 0 ? 0.0 : clamp(-sum(a .* d) / dd, 0.0, 1.0)
    return _len(a .+ s .* d)
end

# Whether a Brownian path from a to b whose separation spreads by the variance v on each axis stays farther than R
# from the origin, but for a chance below 1e-6: exp(-2 gap^2 / v), the chance that it strays that far from the segment
_out_of_reach(a, b, v::Float64, R::Float64) = _segment_distance(a, b) - R > sqrt(7v)

# The middle of a Brownian path from a to b of variance v
_midpoint(a::NTuple{N,Float64}, b::NTuple{N,Float64}, v::Float64) where {N} =
    ntuple(i -> (a[i] + b[i]) / 2 + sqrt(v) / 2 * randn(), Val(N))

# A part of a path sees a flat wall when its spread on each axis is at most this share of the radius
const FLAT = 0.25

"""
    _first_contact(a, b, τ, D, R, t0=0.0) -> (t, w)

The first time a Brownian path from `a` to `b` in the time `τ`, with diffusion coefficient `D`, is within `R` of the
origin, counted from `t0`, and where it is then; `(Inf, b)` when it never is. For the separation of two molecules `D` is
the sum of theirs. A flat wall at distances x and y from the ends is touched with the probability `exp(-2xy/v)`, with
`v = 2Dτ`. Internal.
"""
function _first_contact(a::NTuple{N,Float64}, b::NTuple{N,Float64}, τ::Float64, D::Float64, R::Float64,
                        t0::Float64=0.0) where {N}
    ra = _len(a)
    ra <= R && return t0, a
    v = 2D * τ
    _out_of_reach(a, b, v, R) && return Inf, b
    if v <= (FLAT * R)^2
        rb = _len(b)
        touched = rb <= R || rand() < exp(-2 * (ra - R) * (rb - R) / v)
        return touched ? (t0 + τ / 2, (R / ra) .* a) : (Inf, b)
    end
    m = _midpoint(a, b, v)
    t, w = _first_contact(a, m, τ / 2, D, R, t0)
    isfinite(t) && return t, w
    return _first_contact(m, b, τ / 2, D, R, t0 + τ / 2)
end

"""
    _first_reaction(a, b, τ, D, R, k, left, t0=0.0) -> (t, w, left)

As [`_first_contact`](@ref), for a pair that forms at the rate `k` while the path is within `R`: `left` is what remains
of an exponential waiting time, in units of 1/`k`, and is returned with what is left of it at `b`. Internal.
"""
function _first_reaction(a::NTuple{N,Float64}, b::NTuple{N,Float64}, τ::Float64, D::Float64, R::Float64, k::Float64,
                         left::Float64, t0::Float64=0.0) where {N}
    v = 2D * τ
    _out_of_reach(a, b, v, R) && return Inf, b, left
    ra, rb = _len(a), _len(b)
    deep = R - max(ra, rb)              # a sphere is convex: the whole segment is this far inside
    inside = deep >= sqrt(7v)
    # short against the radius, and against the depth sqrt(D/k) a path gets to before the pair forms
    if inside || v <= min((FLAT * R)^2, D / 4k)
        used = k * τ * (inside ? 1.0 : ((ra < R) + (rb < R)) / 2)
        used < left && return Inf, b, left - used
        s = left / used
        return t0 + s * τ, a .+ s .* (b .- a), 0.0
    end
    m = _midpoint(a, b, v)
    t, w, left = _first_reaction(a, m, τ / 2, D, R, k, left, t0)
    isfinite(t) && return t, w, left
    return _first_reaction(m, b, τ / 2, D, R, k, left, t0 + τ / 2)
end

# When and where two free molecules pair while their separation goes from `a` to `b` in the time `τ`; the time is Inf
# when they do not
_meet(::FirstTouch, a, b, τ, D, R) = _first_contact(a, b, τ, D, R)
function _meet(rule::BindingRate, a, b, τ, D, R)
    _out_of_reach(a, b, 2D * τ, R) && return Inf, b     # before a waiting time is drawn
    t, w, _ = _first_reaction(a, b, τ, D, R, rule.k, -log(rand()))
    return t, w
end

# The partners of a pair that breaks, as monomers where they start: `m1` and `m2` stand where the bond held them
_release(::FirstTouch, m1, m2, params, D1, D2, unfit) = _unbind(m1, m2, params, D1, D2, unfit)
function _release(::BindingRate, m1, m2, params, D1, D2, unfit)
    p1, p2 = _pos(m1), _pos(m2)
    sep = _uniform_ball(params.r_react, p1)
    at(m, q) = _put(m, _into_box(q, params), params.box_size)
    anchor = _anchor(params, m1, m2, D1, D2)
    if anchor === nothing
        c = (p1 .+ _image(p2, p1, params)) ./ 2
        return at(m1, c .- sep ./ 2), at(m2, c .+ sep ./ 2)
    end
    return anchor == m1.track_id ? (m1, at(m2, p1 .+ sep)) : (at(m1, p2 .- sep), m2)
end

# A random point of the ball of radius R about the origin, of the dimension of `like`
function _uniform_ball(R::Float64, like::NTuple{N,Float64}) where {N}
    while true
        u = ntuple(_ -> 2rand() - 1, Val(N))
        sum(abs2, u) <= 1 && return R .* u
    end
end

# A point after a move of any length, put into the box: wrapped, or folded off the walls
_into_box(q, params) = params.boundary == "reflecting" ? map(x -> _reflect(x, params.box_size), q) :
                       map(x -> 0 <= x <= params.box_size ? x : mod(x, params.box_size), q)
