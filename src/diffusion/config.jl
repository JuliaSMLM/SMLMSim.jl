# The settings of a diffusion run, and the quantities computed from them.

"""
    DiffusionSMLMConfig <: SMLMSimParams

Parameters for diffusion-based SMLM simulation using Smoluchowski dynamics.

# Fields
- `density::Float64`: number density (molecules/um² in 2D, molecules/um³ in 3D)
- `box_size::Float64`: simulation box size (μm)
- `diff_monomer::Float64`: monomer diffusion coefficient (μm²/s)
- `diff_dimer::Float64`: dimer diffusion coefficient (μm²/s)
- `diff_dimer_rot::Float64`: dimer rotational diffusion coefficient (rad²/s)
- `k_off::Float64`: dimer dissociation rate (s⁻¹)
- `r_react::Float64`: reaction radius (μm), 0 for molecules that never pair (pairs given at the start stay until they
  break): two monomers closer than this at the
  end of a step form a pair, by their distance in Float64 from the stored coordinates, to the minimum image under periodic boundaries (0.7.1 took the plain
  difference, so no pair formed across a periodic edge)
- `d_dimer::Float64`: monomer separation in dimer (μm)
  On dissociation the partners are placed at least `r_react` apart along the pair axis (the
  minimum-image distance under periodic boundaries), so a pair does not re-form at the next step only
  because `d_dimer < r_react`. Under `pair_mobility = :min` an immobile partner stays put and the other
  is placed from it, mirrored across it on each axis it would leave a reflecting box (if both are
  immobile, the lower `track_id` stays and the higher one moves); otherwise, including every pair under
  `:fixed`, both move apart about their midpoint, shifted inward just enough to fit a reflecting box or
  wrapped under periodic boundaries. When that cannot fit along the pair's axis (a box of about
  `2·r_react` or less), the partners stay where they are, and `simulate` warns once per run. Partners
  already `r_react` or more apart (by minimum image, computed in Float64 from their stored coordinates)
  keep their positions: every pair bound at `d_dimer`, when `d_dimer` exceeds `r_react` by more than
  rounding and the box is at least `2·d_dimer`. In a smaller box a pair can be closer than `d_dimer` (a
  reflecting anchored formation that kept its separation, or a periodic bond whose minimum image is
  shorter), and one closer than `r_react` moves at the split. The rules: docs/src/diffusion/rules.md.
  A mobile partner can still diffuse back within `r_react` in its free step and re-form: that is
  geminate re-encounter in the contact model, not a re-capture bug. With `d_dimer <= r_react` the partners
  start again at `r_react` itself, and the shorter `dt`, the more of them re-form at once: the fraction of
  molecules bound goes toward 1 as `dt` gets smaller, whatever `k_off` is. `simulate` warns. Use `d_dimer > r_react`.
- `dt::Float64`: physics step (s). Two monomers pair only if they are within `r_react` at the end of a step, so
  the step also decides how often they pair. One step changes a pair's separation by `sqrt(2*(D1 + D2)*dt)` on
  each axis; when that is half of `r_react` in 2D, or a quarter in 3D, molecules in a box 1 μm wide meet
  about 15% less often than diffusion theory says, and longer steps lose more. The partners of a broken pair,
  which start close together, lose more still (docs/src/diffusion/overview.md has the numbers). At the defaults
  molecules meet at 0.08 of the rate of theory, and every default run warns. `simulate`
  warns above those steps and names the `dt` that meets them. Without `γ` it decides the brightness too: each
  record carries 1000 photons, so a step ten times shorter makes a frame ten times brighter; give `simulate` the
  rate `γ`. The step also sets the sub-steps per frame (motion blur):
  camera_exposure and 1/camera_framerate should be integer multiples of dt (otherwise
  `simulate` rounds to the nearest step count and warns)
- `t_max::Float64`: total simulation time (s); rounded down to whole frame periods
  (`t_max` shorter than one frame period simulates one frame, with a warning)
- `ndims::Int`: number of dimensions (2 or 3)
- `boundary::String`: boundary condition type ("periodic" or "reflecting")
- `camera_framerate::Float64`: camera frames per second (Hz)
- `camera_exposure::Float64`: camera exposure time per frame (s)
- `monomer_mobility::Vector{Tuple{Float64,Float64}}`: optional mixture of monomer mobility
  populations, each entry `(fraction, D)` with fractions summing to 1 and `D` in μm²/s.
  Each molecule draws its population once, at initialization or when it enters through
  `starting_conditions` without a saved D (a `DiffusionState`, or an SMLD from `simulate`,
  carries each molecule's D and class), and keeps its own `D` as a monomer, including after
  dissociation. Empty (default) means every monomer uses `diff_monomer`. Under
  `pair_mobility = :fixed` dimers always use `diff_dimer`. The drawn values are stored in
  `smld.metadata["monomer_D"]` (track_id => D; a track at `diff_monomer` has no entry, so
  read it with `get(smld.metadata["monomer_D"], id, diff_monomer)`), and each molecule's
  population index in `smld.metadata["monomer_class"]` (track_id => Int). Both are empty for a run
  without a mixture, unless the `starting_conditions` carry them; a carried class is an index
  into the mixture that drew it.
- `pair_mobility::Symbol`: how a bound pair diffuses. `:fixed` (default, the 0.7 behaviour):
  every pair diffuses with `diff_dimer` and rotates with `diff_dimer_rot`. `:min`: a pair moves at
  `min(D1, D2) × diff_dimer/diff_monomer`, with `D1`, `D2` the partners' monomer D (from
  `monomer_mobility`, or `diff_monomer`), so two partners at `diff_monomer` move at `diff_dimer` (as
  under `:fixed`) and a pair with an immobile partner does not move; the rotation scales the same way
  (`diff_dimer_rot × D_pair/diff_dimer`; with `diff_dimer = 0` a `:min` pair does not rotate, while a
  `:fixed` pair still rotates with `diff_dimer_rot`). On formation an immobile partner keeps its
  position and the other is placed `d_dimer` from it (in a reflecting box, mirrored across the immobile
  partner on each axis it would leave, so the bond stays `d_dimer` long; if some axis fits neither way,
  possible only when `box_size < 2·d_dimer`, it keeps its position); if both are immobile the lower
  `track_id` stays. `:min` requires `diff_monomer > 0`. Stored in `smld.metadata["pair_mobility"]`.
  Under either setting a mobile pair in a reflecting box is rigid: at formation, if an end is outside
  the box, both partners move to `d_dimer/2` either side of their midpoint, shifted inward just enough
  to fit, and while bound the pair's center folds off the walls moved in by each end's half-extent as
  often as it crosses them, so both partners stay inside at `d_dimer` apart (when `box_size < d_dimer`
  each partner is reflected on its own, as often as it crosses a wall). Under periodic boundaries, the default, a bound
  pair moves from its partner's minimum image, so a pair straddling the boundary moves by one step, and a
  pair forms from its partner's minimum image too (across the edge as anywhere else), with each partner
  wrapped into the box on the formation step.
  Under `:fixed` forming a pair places both partners `d_dimer` apart about their midpoint and a bound
  pair moves and rotates, even when a member is immobile (monomer D = 0), and on dissociation a pair
  closer than `r_react` is spread about its midpoint; `simulate` warns once per run when a step moves an
  immobile member, recorded or not; `:min` keeps such a pair in place.

Photons: `simulate` takes `γ`, the emission rate in photons/s. Each of the
`n_sub` records of a frame (`smld.metadata["n_substeps"]`) carries `γ·dt`, so a frame holds `γ·n_sub·dt`
photons: `γ·camera_exposure` when `camera_exposure` is an integer multiple of `dt` and not longer
than the frame period `1/camera_framerate`. There is no field for γ; it is a keyword of `simulate`.

# Examples
```julia
# Default parameters
params = DiffusionSMLMConfig()

# Custom parameters
params = DiffusionSMLMConfig(
    density = 1.0,           # 1 molecule per um³ in this 3D example (per um² in 2D)
    box_size = 5.0,          # 5um × 5um × 5um box
    diff_monomer = 0.2,      # 0.2 μm²/s
    diff_dimer = 0.1,        # 0.1 μm²/s
    diff_dimer_rot = 0.8,    # 0.8 rad²/s
    k_off = 0.1,             # 0.1 s⁻¹
    r_react = 0.05,          # 50nm reaction radius
    d_dimer = 0.06,          # 60nm dimer separation
    dt = 0.0001,             # 0.1ms time step: a pair's separation steps by 9nm on each axis
    t_max = 2.0,             # 2s simulation
    ndims = 3,               # 3D simulation
    boundary = "reflecting", # reflecting boundaries
    camera_framerate = 20.0, # 20 frames per second
    camera_exposure = 0.04   # 40ms exposure per frame
)

# Mixed mobility: 85% immobile, 5% slow, 10% mobile monomers
params = DiffusionSMLMConfig(
    monomer_mobility = [(0.85, 0.0), (0.05, 0.08), (0.10, 0.38)],
    r_react = 0.04,
    dt = 0.00025             # for the fastest population
)
```
"""
Base.@kwdef mutable struct DiffusionSMLMConfig <: SMLMSimParams
    density::Float64 = 1.0
    box_size::Float64 = 10.0
    diff_monomer::Float64 = 0.1
    diff_dimer::Float64 = 0.05
    diff_dimer_rot::Float64 = 0.5
    k_off::Float64 = 0.2
    r_react::Float64 = 0.01
    d_dimer::Float64 = 0.05
    dt::Float64 = 0.01
    t_max::Float64 = 10.0
    ndims::Int = 2
    boundary::String = "periodic"
    
    # Camera imaging parameters
    camera_framerate::Float64 = 10.0     # Frames per second
    camera_exposure::Float64 = 0.1       # Exposure time in seconds

    # Monomer mobility mixture: (fraction, D) entries; empty means diff_monomer for all
    monomer_mobility::Vector{Tuple{Float64,Float64}} = Tuple{Float64,Float64}[]

    # Rule for the diffusion of a bound pair: :fixed (diff_dimer for every pair) or :min
    pair_mobility::Symbol = :fixed
    
    function DiffusionSMLMConfig(
        density, box_size, diff_monomer, diff_dimer, diff_dimer_rot,
        k_off, r_react, d_dimer, dt, t_max, ndims, boundary,
        camera_framerate, camera_exposure, monomer_mobility, pair_mobility
    )
        # Input validation
        if density <= 0
            throw(ArgumentError("Density must be positive"))
        end
        if box_size <= 0
            throw(ArgumentError("Box size must be positive"))
        end
        if diff_monomer < 0
            throw(ArgumentError("Monomer diffusion coefficient must be non-negative"))
        end
        if diff_dimer < 0
            throw(ArgumentError("Dimer diffusion coefficient must be non-negative"))
        end
        if diff_dimer_rot < 0
            throw(ArgumentError("Dimer rotational diffusion coefficient must be non-negative"))
        end
        if k_off < 0
            throw(ArgumentError("Dissociation rate must be non-negative"))
        end
        if r_react < 0
            throw(ArgumentError("Reaction radius must be non-negative"))
        end
        if d_dimer <= 0
            throw(ArgumentError("Dimer separation must be positive"))
        end
        if dt <= 0
            throw(ArgumentError("Time step must be positive"))
        end
        if t_max <= 0
            throw(ArgumentError("Maximum simulation time must be positive"))
        end
        if ndims != 2 && ndims != 3
            throw(ArgumentError("Number of dimensions must be 2 or 3"))
        end
        if boundary != "periodic" && boundary != "reflecting"
            throw(ArgumentError("Boundary condition must be 'periodic' or 'reflecting'"))
        end
        # Camera parameter validation
        if camera_framerate <= 0
            throw(ArgumentError("Camera framerate must be positive"))
        end
        if camera_exposure <= 0
            throw(ArgumentError("Camera exposure time must be positive"))
        end
        # Monomer mobility mixture validation
        if !isempty(monomer_mobility)
            if any(m -> !(m[1] > 0), monomer_mobility)
                throw(ArgumentError("Monomer mobility fractions must be positive"))
            end
            if any(m -> !(isfinite(m[2]) && m[2] >= 0), monomer_mobility)
                throw(ArgumentError("Monomer mobility diffusion coefficients must be non-negative"))
            end
            if !(abs(sum(m -> m[1], monomer_mobility) - 1) <= 1e-9)
                throw(ArgumentError("Monomer mobility fractions must sum to 1"))
            end
        end
        # Pair mobility rule validation
        if pair_mobility != :fixed && pair_mobility != :min
            throw(ArgumentError("pair_mobility must be :fixed or :min"))
        end
        if pair_mobility == :min && !(diff_monomer > 0)
            throw(ArgumentError("pair_mobility = :min requires diff_monomer > 0 (it is the scale reference)"))
        end
        
        new(density, box_size, diff_monomer, diff_dimer, diff_dimer_rot,
            k_off, r_react, d_dimer, dt, t_max, ndims, boundary,
            camera_framerate, camera_exposure, monomer_mobility, pair_mobility)
    end
end

"""
    substeps_per_frame(params::DiffusionSMLMConfig) -> (n_sub, steps_per_frame)

Number of physics steps `dt` inside one exposure (`n_sub`) and in one frame period
(`steps_per_frame`). Internal. Timing that is not an integer multiple of `dt` is rounded
to the nearest step count, and an exposure longer than the frame period is capped at the
frame period; each case warns with the rule applied.
"""
function substeps_per_frame(params::DiffusionSMLMConfig)
    r_sub = params.camera_exposure / params.dt
    r_frame = 1 / (params.camera_framerate * params.dt)
    n_sub = max(1, round(Int, r_sub))
    steps_per_frame = max(1, round(Int, r_frame))
    if abs(r_sub - n_sub) > 1e-9 * max(1, r_sub)
        @warn "camera_exposure=$(params.camera_exposure) is not an integer multiple of dt=$(params.dt); using n_sub=$n_sub sub-steps per frame (effective exposure $(n_sub * params.dt) s)"
    end
    if abs(r_frame - steps_per_frame) > 1e-9 * max(1, r_frame)
        @warn "the frame period 1/camera_framerate=$(1 / params.camera_framerate) is not an integer multiple of dt=$(params.dt); using $steps_per_frame steps per frame (effective frame period $(steps_per_frame * params.dt) s)"
    end
    if n_sub > steps_per_frame
        @warn "camera_exposure=$(params.camera_exposure) is longer than the frame period 1/camera_framerate=$(1 / params.camera_framerate); capping the exposure at the frame period ($steps_per_frame sub-steps); use camera_exposure ≤ 1/camera_framerate"
        n_sub = steps_per_frame
    end
    return n_sub, steps_per_frame
end

# Warn when `dt` decides how often molecules pair. `emitters` are the molecules a run starts from and `D_of(id)` gives
# each one's monomer diffusion coefficient. The end of a step is the only moment a pair can form, so a step long
# against r_react jumps over most encounters. For the two fastest molecules that can be free, the step may be half of
# r_react in 2D and a quarter in 3D: molecules in a box 1 μm wide then meet at about 0.85 of the rate of diffusion
# theory. Partners of a pair no longer than r_react start again at r_react, where the share that re-forms at once grows
# as dt shrinks. Internal.
function _warn_binding_step(params::DiffusionSMLMConfig, emitters, D_of)
    D = Float64[D_of(e.track_id) for e in emitters if e.state == :monomer || params.k_off > 0]
    (length(D) < 2 || !(params.r_react > 0)) && return nothing
    D12 = sum(partialsort(D, 1:2; rev=true))
    D12 > 0 || return nothing
    step, r = sqrt(2 * D12 * params.dt), params.r_react
    share, words = length(_coords(first(emitters))) == 3 ? (0.25, "a quarter") : (0.5, "half")
    nm(x) = string(round(1000x; sigdigits=3), " nm")
    if step > share * (1 + 1e-6) * r                        # 1e-6: settings given as Float32
        dt_max = round((share * r)^2 / (2 * D12), RoundDown; sigdigits=2)
        @warn string("dt=$(params.dt) s is too long for r_react=$r μm: one step changes the separation of two ",
                     "molecules by $(nm(step)) on each axis (standard deviation), and they pair only if a step ends ",
                     "with them within $(nm(r)), so they form pairs less often than diffusion theory says; ",
                     "for a step of $words of r_react use dt <= $dt_max s, or r_react = 0 for molecules that never pair (pass γ, the ",
                     "emission rate: without it a shorter dt makes every frame brighter)")
    end
    if params.k_off > 0 && params.d_dimer <= r
        @warn string("d_dimer=$(params.d_dimer) μm is not larger than r_react=$r μm: the partners of a broken pair ",
                     "start again at r_react, and how many re-form at once, and so the fraction bound, depends on ",
                     "dt=$(params.dt) s however short it is; use d_dimer > r_react")
    end
    return nothing
end

"""
    draw_monomer_class(params::DiffusionSMLMConfig) -> Int

Draw the index of the `params.monomer_mobility` component a monomer belongs to (`1` when
the mixture is empty, with no random draw). Internal.
"""
function draw_monomer_class(params::DiffusionSMLMConfig)
    isempty(params.monomer_mobility) && return 1
    u = rand()
    c = 0.0
    for (k, (frac, _)) in enumerate(params.monomer_mobility)
        c += frac
        u < c && return k
    end
    return length(params.monomer_mobility)
end

"""
    _pair_motion(params::DiffusionSMLMConfig, D1::Real, D2::Real) -> (D, D_rot)

Translational and rotational diffusion coefficients of a bound pair whose partners have
monomer coefficients `D1` and `D2`. `:fixed` gives `(diff_dimer, diff_dimer_rot)`. `:min` gives
`(0, 0)` when either partner is immobile (the pair is anchored), otherwise
`D = min(D1, D2) * diff_dimer / diff_monomer` and `D_rot = diff_dimer_rot * D / diff_dimer`
(`0` when `diff_dimer == 0`): two partners at `diff_monomer` give `(diff_dimer, diff_dimer_rot)`,
as under `:fixed`. Internal.
"""
function _pair_motion(params::DiffusionSMLMConfig, D1::Real, D2::Real)
    params.pair_mobility == :min || return params.diff_dimer, params.diff_dimer_rot
    (D1 == 0 || D2 == 0) && return 0.0, 0.0
    D = min(D1, D2) * params.diff_dimer / params.diff_monomer
    return D, params.diff_dimer > 0 ? params.diff_dimer_rot * (D / params.diff_dimer) : 0.0
end
