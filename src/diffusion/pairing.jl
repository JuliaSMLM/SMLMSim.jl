# When two free molecules pair, and where the partners of a broken pair start.
#
# Each free molecule has one path in a step: Brownian motion from where it is to where it ends the step, drawn first, with
# the points between drawn when they are needed and then kept (`_at_time!`). A pair is tested by halving the time as long as
# the two paths can come within the reaction radius in it. So every test of a molecule sees the same path, and the length
# of the step decides nothing. The paths ignore the box; a point is put into it (wrapped, or folded off the walls) when a
# distance is taken, which gives periodic and reflecting boundaries exactly.
#
# Clifford and Green, Mol. Phys. 57:123 (1986), for the touch of a wall between two known ends; Johnston et al., "Accurate
# particle-based reaction algorithms for fixed timestep simulators" (2018 MATRIX Annals).

"""
    PairingRule

How two molecules within `r_react` of each other pair: [`FirstTouch`](@ref) or [`BindingRate`](@ref). `simulate` takes
it from `k_bind`. A new rule needs a method of `_try!`, whether and when a pair forms in a stretch of time too short to
halve, and of `_release`, where the partners of a broken pair start. Internal.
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

Two molecules pair at the rate `k` (1/s) while they are within `r_react` (Doi, J. Phys. A 9:1465, 1976). The bond forms
along the line between them, and the partners of a broken pair start along the bond, as far apart as two molecules
placed at random within `r_react` are. Each move then has its reverse (detailed balance), so the fraction bound at
equilibrium follows from `k`, `r_react` and `k_off` alone. Internal.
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

# A Brownian path pinned at both ends, with the variance v on each axis, strays farther than STRAY * sqrt(v) from the line
# between them in a given direction, here toward another molecule, with a chance below 1e-6: exp(-2 STRAY^2)
const STRAY = sqrt(7)

# A stretch of a path sees the sphere as a flat wall when its spread on each axis is at most this share of the radius
const FLAT = 0.25

# The time, as a fraction of a stretch, at which a Brownian path of variance v that starts x above a wall first touches it,
# given that it does and ends y above or below it. With s = f / (1 - f) the pinned path is a free one with a drift, whose
# first passage has the inverse Gaussian law of mean x / y and shape x^2 / v (drawn as Michael, Schucany and Haas, 1976)
function _first_passage(x::Float64, y::Float64, v::Float64)
    z = randn()^2
    s = x^2 / (v * z)               # y = 0
    if y > 0
        μ = x / y
        w = μ * z * v / (2x^2)
        m = μ / (1 + w + sqrt(2w + w^2))
        s = rand() * (μ + m) <= μ ? m : μ * (μ / m)
    end
    return isfinite(s) ? s / (1 + s) : 1.0
end

# Whether and when (Inf: not) the molecules `i` and `j` pair in the stretch from t0 to t1, at whose ends they are d0 and d1
# apart; `v` is the variance of their separation on each axis, `move` how far it changes
_short(::FirstTouch, t0, t1, v, move, R) = v <= (FLAT * R)^2 && move <= R
_short(rule::BindingRate, t0, t1, v, move, R) = rule.k * (t1 - t0) <= 1

function _try!(s, ::FirstTouch, i, j, t0, t1, d0, d1, v, params, dt)
    R = params.r_react
    d0 <= R && return t0
    touched = d1 <= R || rand() < exp(-2 * (d0 - R) * (d1 - R) / v)
    return touched ? t0 + (t1 - t0) * _first_passage(d0 - R, abs(d1 - R), v) : Inf
end

# chances to pair come at the rate k; one is taken if the two are within the radius then
function _try!(s, rule::BindingRate, i, j, t0, t1, d0, d1, v, params, dt)
    t = t0 - log(rand()) / rule.k
    while t < t1
        _distance(_at_time!(s, i, t, dt), _at_time!(s, j, t, dt), params) <= params.r_react && return t
        t = max(t - log(rand()) / rule.k, nextfloat(t))
    end
    return Inf
end

# The partners of a pair that breaks, as monomers where they start: `m1` and `m2` stand where the bond held them
_release(::FirstTouch, m1, m2, params, D1, D2, unfit) = _unbind(m1, m2, params, D1, D2, unfit)
function _release(::BindingRate, m1, m2, params, D1, D2, unfit)
    p1, p2 = _pos(m1), _pos(m2)
    sep = params.r_react * rand()^(1 / length(p1)) .* _dir(_dispv(p1, p2, _period(params)))
    at(m, q) = _put(m, _into_box(q, params), params.box_size)
    anchor = _anchor(params, m1, m2, D1, D2)
    if anchor === nothing
        c = (p1 .+ _image(p2, p1, params)) ./ 2
        return at(m1, c .- sep ./ 2), at(m2, c .+ sep ./ 2)
    end
    return anchor == m1.track_id ? (m1, at(m2, p1 .+ sep)) : (at(m1, p2 .- sep), m2)
end

# A point after a move of any length, put into the box: wrapped, or folded off the walls
function _into_box(q, params)
    L = params.box_size
    all(x -> 0 <= x <= L, q) && return q
    return params.boundary == "reflecting" ? map(x -> _reflect(x, L), q) : map(x -> 0 <= x <= L ? x : mod(x, L), q)
end

# The distance of two points in the box, to the nearest copy under periodic boundaries
_distance(a, b, params) = _sep(_into_box(a, params), _into_box(b, params), _period(params))
