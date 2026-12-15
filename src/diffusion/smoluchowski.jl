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
- `r_react::Float64`: reaction radius (μm): two monomers closer than this form a pair, by their distance in
  Float64 from the stored coordinates, to the minimum image under periodic boundaries (0.7.1 took the plain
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
  geminate re-encounter in the contact model, not a re-capture bug.
- `dt::Float64`: physics step (s); also sets the sub-steps per frame (motion blur):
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
  population index in `smld.metadata["monomer_class"]` (track_id => Int; 1 when empty,
  unless the `starting_conditions` carry the class; a carried class is an index into the
  mixture that drew it).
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
  each partner is reflected on its own, as in 0.7.1). Under periodic boundaries, the default, a bound
  pair moves from its partner's minimum image, so a pair straddling the boundary moves by one step, and a
  pair forms from its partner's minimum image too (across the edge as anywhere else), with each partner
  wrapped into the box on the formation step.
  Under `:fixed` forming a pair places both partners `d_dimer` apart about their midpoint and a bound
  pair moves and rotates, even when a member is immobile (monomer D = 0), and on dissociation a pair
  closer than `r_react` is spread about its midpoint; `simulate` warns once per run when a step moves an
  immobile member, recorded or not; `:min` keeps such a pair in place.

Photons: `simulate` takes `γ`, the emission rate in photons/s. Each of the
`n_sub` records of a frame (`substeps_per_frame`) carries `γ·dt`, so a frame holds `γ·n_sub·dt`
photons: `γ·camera_exposure` when `camera_exposure` is an integer multiple of `dt` and not longer
than the frame period `1/camera_framerate`. There is no field for γ; it is a keyword of `simulate`.

# Examples
```julia
# Default parameters
params = DiffusionSMLMConfig()

# Custom parameters
params = DiffusionSMLMConfig(
    density = 1.0,           # 1 molecule per um³ in this 3D example (per um² in 2D)
    box_size = 20.0,         # 20um × 20um × 20um box
    diff_monomer = 0.2,      # 0.2 μm²/s
    diff_dimer = 0.1,        # 0.1 μm²/s
    diff_dimer_rot = 0.8,    # 0.8 rad²/s
    k_off = 0.1,             # 0.1 s⁻¹
    r_react = 0.02,          # 20nm reaction radius
    d_dimer = 0.06,          # 60nm dimer separation
    dt = 0.005,              # 5ms time step
    t_max = 20.0,            # 20s simulation
    ndims = 3,               # 3D simulation
    boundary = "reflecting", # reflecting boundaries
    camera_framerate = 20.0, # 20 frames per second
    camera_exposure = 0.04   # 40ms exposure per frame
)

# Mixed mobility: 85% immobile, 5% slow, 10% mobile monomers
params = DiffusionSMLMConfig(
    monomer_mobility = [(0.85, 0.0), (0.05, 0.08), (0.10, 0.38)]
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
        if r_react <= 0
            throw(ArgumentError("Reaction radius must be positive"))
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
frame period; each case warns (once) with the rule applied.
"""
function substeps_per_frame(params::DiffusionSMLMConfig)
    r_sub = params.camera_exposure / params.dt
    r_frame = 1 / (params.camera_framerate * params.dt)
    n_sub = max(1, round(Int, r_sub))
    steps_per_frame = max(1, round(Int, r_frame))
    if abs(r_sub - n_sub) > 1e-9 * max(1, r_sub)
        @warn "camera_exposure=$(params.camera_exposure) is not an integer multiple of dt=$(params.dt); using n_sub=$n_sub sub-steps per frame (effective exposure $(n_sub * params.dt) s)" maxlog=1
    end
    if abs(r_frame - steps_per_frame) > 1e-9 * max(1, r_frame)
        @warn "the frame period 1/camera_framerate=$(1 / params.camera_framerate) is not an integer multiple of dt=$(params.dt); using $steps_per_frame steps per frame (effective frame period $(steps_per_frame * params.dt) s)" maxlog=1
    end
    if n_sub > steps_per_frame
        @warn "camera_exposure=$(params.camera_exposure) is longer than the frame period 1/camera_framerate=$(1 / params.camera_framerate); capping the exposure at the frame period ($steps_per_frame sub-steps); use camera_exposure ≤ 1/camera_framerate" maxlog=1
        n_sub = steps_per_frame
    end
    return n_sub, steps_per_frame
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

"""
    initialize_emitters(params::DiffusionSMLMConfig, photons::Union{Nothing,Real}=nothing;
                        γ=nothing, override_count::Union{Nothing, Int}=nothing)

Deprecated, removed in 0.8.0 (internal; `simulate` no longer calls it). Create initial emitter
positions for the simulation.

# Arguments
- `params::DiffusionSMLMConfig`: Simulation parameters
- `photons`: Deprecated (removed in 0.8.0). Photons per emitter record, as in 0.7.
  Pass `γ` instead.

# Keyword Arguments
- `γ`: Emission rate, photons/s; each emitter carries `γ·dt` photons (the photons of one
  sub-step), so a frame holds γ·camera_exposure photons. Passing both `photons` and `γ`
  throws `ArgumentError`. With neither, each emitter carries 1000.0 photons.
- `override_count::Union{Nothing, Int}=nothing`: Optional override for the number of molecules

# Returns
- `Vector{<:AbstractDiffusingEmitter}`: Vector of initialized emitters
"""
function initialize_emitters(params::DiffusionSMLMConfig, photons::Union{Nothing,Real}=nothing;
                             γ::Union{Nothing,Real}=nothing, override_count::Union{Nothing, Int}=nothing)
    photons !== nothing && γ !== nothing &&
        throw(ArgumentError("pass γ or the deprecated positional photons, not both"))
    if photons !== nothing
        Base.depwarn("the positional photons argument is deprecated and will be removed in 0.8.0; pass the keyword γ (photons/s)", :initialize_emitters; force=true)
        per_record = Float64(photons)
    elseif γ !== nothing
        per_record = Float64(γ) * params.dt
    else
        per_record = 1000.0
    end
    return build_emitters(params, per_record, override_count)
end

# Emitters at random positions, each carrying `photons` per record. Internal.
function build_emitters(params::DiffusionSMLMConfig, photons::Float64, override_count::Union{Nothing, Int})
    # Calculate number of molecules
    n_molecules = if override_count !== nothing
        override_count
    else
        round(Int, params.density * params.box_size^params.ndims)
    end
    
    # Create array for emitters
    if params.ndims == 2
        emitters = Vector{DiffusingEmitter2D{Float64}}(undef, n_molecules)
        
        # Create emitters at random positions
        for i in 1:n_molecules
            x = rand(Uniform(0, params.box_size))
            y = rand(Uniform(0, params.box_size))
            
            # Create emitter with initial properties
            emitters[i] = DiffusingEmitter2D{Float64}(
                x, y,                      # Position
                photons,                   # Photons per record
                0.0,                       # Initial timestamp
                1,                         # Initial frame
                1,                         # Dataset
                i,                         # track_id
                :monomer,                  # Initial state
                nothing                    # No partner initially
            )
        end
    else  # 3D
        emitters = Vector{DiffusingEmitter3D{Float64}}(undef, n_molecules)
        
        # Create emitters at random positions
        for i in 1:n_molecules
            x = rand(Uniform(0, params.box_size))
            y = rand(Uniform(0, params.box_size))
            z = rand(Uniform(0, params.box_size))
            
            # Create emitter with initial properties
            emitters[i] = DiffusingEmitter3D{Float64}(
                x, y, z,                   # Position
                photons,                   # Photons per record
                0.0,                       # Initial timestamp
                1,                         # Initial frame
                1,                         # Dataset
                i,                         # track_id
                :monomer,                  # Initial state
                nothing                    # No partner initially
            )
        end
    end
    
    return emitters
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

"""
    restamp(e::AbstractDiffusingEmitter; photons, timestamp, frame, state, partner_id)

Copy of a diffusing emitter with the given fields replaced. Internal.
"""
restamp(e::DiffusingEmitter2D{T}; photons=e.photons, timestamp=e.timestamp, frame=e.frame,
        state=e.state, partner_id=e.partner_id) where T =
    DiffusingEmitter2D{T}(e.x, e.y, photons, timestamp, frame, e.dataset, e.track_id, state, partner_id)
restamp(e::DiffusingEmitter3D{T}; photons=e.photons, timestamp=e.timestamp, frame=e.frame,
        state=e.state, partner_id=e.partner_id) where T =
    DiffusingEmitter3D{T}(e.x, e.y, e.z, photons, timestamp, frame, e.dataset, e.track_id, state, partner_id)

"""
    add_camera_frame_emitters!(camera_emitters, emitters, time, frame_num, params)

Deprecated, removed in 0.8.0 (internal). Add emitters to camera frames when `time` falls
within the exposure window of frame `frame_num`; `simulate` no longer calls it.

# Arguments
- `camera_emitters::Vector{<:AbstractDiffusingEmitter}`: Collection of emitters for camera frames
- `emitters::Vector{<:AbstractDiffusingEmitter}`: Current emitters from simulation
- `time::Float64`: Current simulation time
- `frame_num::Int`: Current frame number
- `params::DiffusionSMLMConfig`: Simulation parameters

# Returns
- `Nothing`
"""
function add_camera_frame_emitters!(camera_emitters, emitters, time, frame_num, params::DiffusionSMLMConfig)
    Base.depwarn("add_camera_frame_emitters! is internal and deprecated; it will be removed in 0.8.0", :add_camera_frame_emitters!; force=true)
    # Check if this timepoint falls within a camera exposure window
    exposure_start = (frame_num - 1) / params.camera_framerate
    exposure_end = exposure_start + params.camera_exposure

    if time >= exposure_start && time <= exposure_end
        # Add all current emitters to the camera frame
        for e in emitters
            push!(camera_emitters, restamp(e; timestamp=time, frame=frame_num))
        end
    end

    return nothing
end

"""
    _record_frame!(camera_emitters, emitters, time, frame_num)

Record the current emitters as one sub-step record of camera frame `frame_num`.
Each record carries the live emitter's photons (`γ·dt` for a rate `γ`), so the `n_sub`
records of a frame sum to `γ·n_sub·dt`. `simulate` decides by integer step which
sub-steps to record. Internal.
"""
function _record_frame!(camera_emitters, emitters, time, frame_num)
    for e in emitters
        push!(camera_emitters, restamp(e; timestamp=time, frame=frame_num))
    end
    return nothing
end

"""
    simulate(params::DiffusionSMLMConfig;
             starting_conditions::Union{Nothing, DiffusionState, SMLD,
                                        Vector{<:AbstractDiffusingEmitter}}=nothing,
             γ::Union{Nothing, Real}=nothing,
             photons::Union{Nothing, Real}=nothing,
             override_count::Union{Nothing, Int}=nothing,
             kwargs...)

Run a Smoluchowski diffusion simulation and return `(smld, info)`: a BasicSMLD of emitters that
have both frame number and timestamp information, and a SimInfo.

# Arguments
- `params::DiffusionSMLMConfig`: Simulation parameters

# Keyword Arguments
- `starting_conditions=nothing`: where to start instead of random positions.
  - `info.end_state` of an earlier run (a [`DiffusionState`](@ref)) continues that run
    exactly: each molecule keeps its position, state, partner, its emission rate (photons
    per record scaled by this `dt` over the state's `dt`, unless `γ` is given) and the D and
    class drawn for it from a mixture. A run of 2n frames and the same random stream run as
    n frames continued for n more give the same records, except that each run numbers its
    frames from 1 and its times from 0: frame f, time t of the continuation are frame n + f,
    time t_end + t of the whole run, with n and t_end the frame and timestamp the state's
    emitters carry. The state's molecules must have this config's `ndims` and lie in its box
    (`ArgumentError` otherwise). A molecule without a saved D (from a run without a mixture)
    gets what a new molecule gets: `diff_monomer`, or a draw from `monomer_mobility`. A
    molecule whose population this config's `monomer_mobility` no longer has at its D keeps
    both, with a warning; its class then refers to the mixture that drew it. An empty state
    continues as a run with no molecules.
  - A Vector of diffusing emitters keeps each emitter's own `photons`, gets fresh D draws,
    and is deduplicated to the latest record per track_id (with a warning) if track_ids
    repeat.
  - An SMLD from `simulate` is deprecated (one warning per session) and removed in 0.8.0;
    pass `info.end_state` instead. It still resumes at the end state recovered from the
    records (`extract_end_state`) and carries each track's D and γ forward.
- `γ::Union{Nothing, Real}=nothing`: emission rate, photons/s (finite, ≥ 0); each of the
  n_sub records in a frame carries γ·dt, so a frame holds γ·n_sub·dt photons (γ·camera_exposure
  when the exposure is a whole number of steps and not capped at the frame period).
  An explicit γ restamps starting emitters to γ·dt. Default for new emitters: 1000 photons
  per record (γ = 1000/dt, 0.7's default; 0.8.0 will change the default to a fixed rate).
  `smld.metadata["rate_source"]` records how the rate was set: `"γ"`, `"photons"` or `"default"`.
  Without γ, a `DiffusionState` start keeps each molecule's rate and records `"photons"`; to
  continue such a run again keep passing its `info.end_state` (or γ): continued from its
  records at another `dt`, each molecule would keep its photons per record instead. An SMLD
  start whose rate was set with γ continues at that rate (every molecule restamped to γ·dt
  at this `dt`); any other source (default, `photons`, a 0.7.1 SMLD, a Vector) keeps each
  molecule's photons per record, as in 0.7.1.
- `photons::Union{Nothing, Real}=nothing`: deprecated, removed in 0.8.0. Photons per record,
  as in 0.7; for new emitters `photons = p` is `γ = p/dt` with identical output. It is ignored with
  `starting_conditions`, as in 0.7, where `γ` restamps every molecule. Passing both `photons` and
  `γ` throws `ArgumentError`.
- `override_count::Union{Nothing, Int}=nothing`: Optional override for the number of molecules
- `camera::Union{Nothing, AbstractCamera}=nothing`: Camera model (default: IdealCamera with 100nm pixels)
  - If `nothing`, creates an IdealCamera of 100 nm pixels, the fewest that cover the box (a box
    within a relative 1e-6 of a whole number of pixels, as Float64 or Float32 rounding leaves
    it, gets exactly that many)
  - Can specify SCMOSCamera for realistic noise modeling
  - The box [0, box_size] in each dimension is the sample, and a camera is a view into it: a
    camera smaller than the box sees molecules diffuse in and out of view, and pixels of a camera
    that lie outside the box can never hold a molecule (`simulate` warns once, naming them)
- Additional keywords are ignored with a warning naming them (once). This use is deprecated
  and will throw in 0.8.0. Through 0.7.3 additional keywords were ignored silently.
- Dissociation uses the per-step probability `k_off * dt`. If it exceeds 1, `simulate` warns
  once: every bound pair dissociates at the next step, giving a mean lifetime of `dt` seconds
  rather than `1/k_off`. The output is unchanged. Through 0.7.3 this saturation was silent.

# Warnings
Each warns once and then runs with the stated rule: `camera_exposure` or the frame period not an
integer multiple of `dt` (rounded to the nearest step count), `camera_exposure` longer than the
frame period (capped at the frame period), `t_max` under one frame period (one frame is
simulated), Vector `starting_conditions` with repeated track_id (latest record per track), a
`DiffusionState` whose molecules' populations this `monomer_mobility` no longer has (each
keeps its D and class), dimers without a matching partner (converted to monomers), and a
passed camera that reaches outside the box (its pixels outside the box stay empty).

# Returns
- `Tuple{BasicSMLD, SimInfo}`: (smld, info)
    - smld: SMLD object containing all emitters across all frames
    - info: SimInfo containing timing and simulation statistics, and `info.end_state`, the
      `DiffusionState` at the end of the run

# Example
```julia
# Set up parameters with camera settings
params = DiffusionSMLMConfig(
    density = 0.5,           # molecules per μm²
    box_size = 10.0,         # μm
    camera_framerate = 20.0, # 20 fps
    camera_exposure = 0.04   # 40ms exposure
)

# Run basic simulation
smld, info = simulate(params)

# Run simulation with exactly 2 particles
smld, info = simulate(params; override_count=2)

# Continue the run where it ended
smld_continued, info_continued = simulate(params; starting_conditions=info.end_state)
```
"""
function simulate(params::DiffusionSMLMConfig;
                 starting_conditions::Union{Nothing, DiffusionState, SMLD,
                                            Vector{<:AbstractDiffusingEmitter}}=nothing,
                 γ::Union{Nothing, Real}=nothing,
                 photons::Union{Nothing, Real}=nothing,
                 override_count::Union{Nothing, Int}=nothing,
                 camera::Union{Nothing, AbstractCamera}=nothing,
                 kwargs...)

    start_time = time_ns()

    if !isempty(kwargs)
        @warn "simulate(::DiffusionSMLMConfig): ignored keywords: $(join(keys(kwargs), ", ")); extra keywords are deprecated and will throw in 0.8.0" maxlog=1
    end

    if params.k_off * params.dt > 1
        @warn "k_off=$(params.k_off) s⁻¹ and dt=$(params.dt) s give k_off * dt=$(params.k_off * params.dt) > 1; every bound pair dissociates at the next step, so the mean lifetime is dt=$(params.dt) s rather than 1/k_off=$(1 / params.k_off) s" maxlog=1
    end

    photons !== nothing && γ !== nothing &&
        throw(ArgumentError("pass γ or the deprecated photons, not both"))
    γ === nothing || (isfinite(γ) && γ >= 0) ||
        throw(ArgumentError("γ must be finite and >= 0 (photons/s), got $γ"))
    if photons !== nothing
        Base.depwarn("the photons keyword is deprecated and will be removed in 0.8.0; pass γ, the emission rate in photons/s (for new emitters γ = photons/dt gives identical output; with starting_conditions photons is ignored, as in 0.7, while γ restamps every molecule to γ·dt)", :simulate; force=true)
    end

    # Photons per record for new emitters, the rate stored in the metadata, and how it was set
    record_photons = photons !== nothing ? Float64(photons) :
                     γ !== nothing ? Float64(γ) * params.dt : 1000.0
    γ_new = photons !== nothing ? Float64(photons) / params.dt :
            γ !== nothing ? Float64(γ) : 1000.0 / params.dt
    rate_source = γ !== nothing ? "γ" : photons !== nothing ? "photons" : "default"

    # Sub-steps per exposure and per frame (warns and rounds if dt does not divide the camera timing)
    n_sub, steps_per_frame = substeps_per_frame(params)
    n_frames = floor(Int, params.t_max * params.camera_framerate + 1e-9)
    if n_frames < 1
        @warn "t_max ($(params.t_max) s) is shorter than one frame period (1/camera_framerate = $(1 / params.camera_framerate) s); simulating one frame" maxlog=1
        n_frames = 1
    end

    # Create camera if not provided: the fewest 100 nm pixels that cover the box. A box within a
    # relative 1e-6 of a whole number of pixels, as rounding leaves it (box_size = 24 * 0.1 is
    # 24.000000000000004 pixels; 16 * 0.1f0 is 16.00000024 pixels), gets exactly that many;
    # through 0.7.2 it got one more, which no molecule could reach.
    if camera === nothing
        pixel_size = 0.1  # 100nm pixels
        r = params.box_size / pixel_size
        n_pixels = isapprox(r, round(r); rtol=1e-6) ? round(Int, r) : ceil(Int, r)
        camera = IdealCamera(1:n_pixels, 1:n_pixels, pixel_size)
    else
        _warn_camera_outside_box(camera, params.box_size)
    end

    # Where the run starts: random positions, or one of the kinds of `starting_conditions`
    # (one `_start` method each, below), then the checks every start shares
    prior_D = prior_class = prior_mix = sim_params = nothing
    γ_val = γ_new
    if starting_conditions === nothing
        emitters = build_emitters(params, record_photons, override_count)
    else
        s = _start(starting_conditions, params, γ, rate_source)
        prior_D, prior_class, prior_mix, sim_params = s.D, s.class, s.mix, s.sim_params
        rate_source = s.rate_source
        start_emitters = s.emitters

        # Every dimer needs a dimer partner that points back to it; others become monomers
        by_id = Dict(e.track_id => e for e in start_emitters)
        orphan(e) = e.state == :dimer && begin
            partner = e.partner_id === nothing ? nothing : get(by_id, e.partner_id, nothing)
            partner === nothing || partner.state != :dimer || partner.partner_id != e.track_id ||
                e.partner_id == e.track_id
        end
        if any(orphan, start_emitters)
            @warn "starting_conditions has dimers without a matching dimer partner; converted to monomers" maxlog=1
            start_emitters = [orphan(e) ? restamp(e; state=:monomer, partner_id=nothing) : e
                              for e in start_emitters]
        end

        # Times restart at 0.0 and frames at 1; `_start` set each molecule's photons per
        # record
        emitters = [restamp(e; timestamp=0.0, frame=1) for e in start_emitters]
        γ_val = s.γ_restamp !== nothing ? s.γ_restamp : _common_rate(emitters, params.dt)
    end
    n_initial_emitters = length(emitters)

    # Monomer diffusion coefficient per track, drawn once per molecule
    track_D = Dict{Int,Float64}()
    track_class = Dict{Int,Int}()
    # A saved D and its class are properties of the molecule and are kept even if the new mixture differs; any
    # other track draws a class from a non-empty mixture (saved) or uses diff_monomer at run time (never saved).
    # Without a saved class, it is recovered from the saved D against the source run's mixture
    src_mix = prior_mix !== nothing ? prior_mix :
              sim_params isa DiffusionSMLMConfig ? sim_params.monomer_mobility : params.monomer_mobility
    for e in emitters
        id = e.track_id
        if prior_D !== nothing && haskey(prior_D, id)
            track_D[id] = Float64(prior_D[id])
            track_class[id] = prior_class !== nothing && haskey(prior_class, id) ? Int(prior_class[id]) :
                something(findfirst(c -> c[2] == track_D[id], src_mix), 1)
        elseif !isempty(params.monomer_mobility)
            k = draw_monomer_class(params)
            track_D[id] = params.monomer_mobility[k][2]
            track_class[id] = k
        end
    end
    if prior_D !== nothing && prior_mix !== nothing && params.monomer_mobility != prior_mix &&
       any(e -> haskey(prior_D, e.track_id), emitters)
        @warn string("starting_conditions: tracks keep their saved D (metadata ",
                     "\"monomer_D\") although this config's monomer_mobility differs from ",
                     "the source run's; the new mixture applies only to tracks without a ",
                     "saved D; pass info.end_state.emitters of the source run (and γ, to ",
                     "keep a γ rate) for fresh draws") maxlog=1
    end

    # Store camera-frame emitters
    camera_emitters = Vector{eltype(emitters)}()

    # Set when a step under :fixed moves an immobile member, at formation, while bound or at dissociation (warned
    # after the run)
    moved_immobile = Ref(false)
    # Set when a dissociated pair closer than r_react cannot be placed r_react apart (warned after the run)
    split_unfit = Ref(false)

    # Simulation loop in integer steps; the first n_sub steps of each frame are recorded
    for f in 1:n_frames, j in 0:steps_per_frame-1
        k = (f - 1) * steps_per_frame + j
        j < n_sub && _record_frame!(camera_emitters, emitters, k * params.dt, f)
        emitters = update_system(emitters, params, params.dt; track_D=isempty(track_D) ? nothing : track_D,
                                 moved_immobile=moved_immobile, split_unfit=split_unfit)
    end

    # Under :fixed, formation, bound motion and dissociation move immobile members: say so once per run
    moved_immobile[] && @warn "pair_mobility = :fixed moved immobile molecules (monomer D = 0): forming a pair places both partners d_dimer apart about their midpoint, a bound pair moves with diff_dimer and rotates with diff_dimer_rot, and on dissociation a pair closer than r_react is spread r_react apart about its midpoint; use pair_mobility = :min to keep such pairs in place"

    split_unfit[] && @warn "box_size=$(params.box_size) is too small to place dissociated partners r_react=$(params.r_react) apart along their axis; they stayed where they were (0.7.1's behaviour) and may have re-formed at once"

    # Convert to SMLD
    smld = create_smld(camera_emitters, camera, params; track_D=track_D, track_class=track_class, γ=γ_val,
                       rate_source=rate_source, n_frames=n_frames)

    # Live emitters are now at the start of the next frame: the exact end state for continuation
    t_end = n_frames * steps_per_frame * params.dt
    ends = [restamp(e; timestamp=t_end, frame=n_frames) for e in emitters]
    smld.metadata["last_frame_latest"] = _last_frame_latest(smld.emitters)
    smld.metadata["final_state"] = ends
    end_state = DiffusionState(copy(ends), copy(track_D), copy(track_class),
                               Float64(params.dt))

    elapsed_s = (time_ns() - start_time) / 1e9

    # Build SimInfo (diffusion doesn't have smld_true/smld_model)
    info = SimInfo(
        elapsed_s=elapsed_s,
        backend=:cpu,
        device_id=-1,
        seed=nothing,
        smld_true=nothing,
        smld_model=nothing,
        n_patterns=0,
        n_emitters=n_initial_emitters,
        n_localizations=length(smld.emitters),
        n_frames=n_frames,
        end_state=end_state
    )

    return smld, info
end

"""
    convert_to_diffusing_emitters(emitters::Vector{<:AbstractEmitter}, photons::Float64=1000.0, state::Symbol=:monomer)

Convert regular emitters to diffusing emitters for use as starting conditions.
Kept through 0.7.x; whether it stays public is decided for 0.8.0.

# Arguments
- `emitters::Vector{<:AbstractEmitter}`: Vector of static emitters to convert
- `photons::Float64=1000.0`: Number of photons to assign (kept as given by `simulate` unless `γ` is passed)
- `state::Symbol=:monomer`: Initial state (:monomer or :dimer)

# Returns
- `Vector{<:AbstractDiffusingEmitter}`: Vector of diffusing emitters

# Example
```julia
# Convert static emitters to diffusing emitters
static_emitters = smld_static.emitters
diffusing_emitters = SMLMSim.InteractionDiffusion.convert_to_diffusing_emitters(static_emitters)

# Use as starting conditions for a diffusion simulation
params = DiffusionSMLMConfig(t_max=10.0)
smld, info = simulate(params; starting_conditions=diffusing_emitters)
```
"""
function convert_to_diffusing_emitters(emitters::Vector{<:AbstractEmitter}, photons::Float64=1000.0, state::Symbol=:monomer)
    diffusing_emitters = Vector{Union{DiffusingEmitter2D{Float64}, DiffusingEmitter3D{Float64}}}()
    
    for (i, e) in enumerate(emitters)
        if isa(e, Emitter2D) || isa(e, Emitter2DFit)
            # Create a new diffusing emitter from the static one
            diffusing_e = DiffusingEmitter2D{Float64}(
                e.x, e.y,           # Position
                photons,            # Photons
                0.0,                # Initial timestamp
                1,                  # Initial frame
                e.dataset,          # Dataset
                e.track_id,         # ID
                state,              # Initial state
                nothing             # No partner initially
            )
            push!(diffusing_emitters, diffusing_e)
        elseif isa(e, Emitter3D) || isa(e, Emitter3DFit)
            # Create new 3D diffusing emitter
            diffusing_e = DiffusingEmitter3D{Float64}(
                e.x, e.y, e.z,      # Position
                photons,            # Photons
                0.0,                # Initial timestamp
                1,                  # Initial frame
                e.dataset,          # Dataset
                e.track_id,         # ID
                state,              # Initial state
                nothing             # No partner initially
            )
            push!(diffusing_emitters, diffusing_e)
        else
            error("Unsupported emitter type: $(typeof(e))")
        end
    end
    
    return diffusing_emitters
end

"""
    extract_end_state(smld::BasicSMLD{T,E}) where {T, E<:AbstractDiffusingEmitter}

Deprecated, removed in 0.8.0: continue a run from `info.end_state`, the
[`DiffusionState`](@ref) `simulate` returns, which needs none of the checks below. Warns
once per session.

Reduce a diffusion simulation to its exact end state, for use as `starting_conditions`.
Returns a `BasicSMLD` with one emitter per track and photons unchanged.

`simulate` stores the exact end state (the live emitters at the start of the frame after
the last) in `smld.metadata["final_state"]`, and that is returned when the SMLD's last frame is
unchanged from that run (the latest record per track of the last frame matches
`metadata["last_frame_latest"]`). Otherwise (filtered, edited or re-wrapped
without metadata) the record with the largest timestamp per track in the last frame present is
used, with its photons as they are; tracks absent from that frame are not resumed. The result carries
copies of `"γ"`, `"rate_source"`, `"dt"`, `"monomer_mobility"`, `"monomer_D"` and `"monomer_class"` when
present. A concatenation or merge of runs has unknown provenance: metadata `"concatenated_from"` or
`"merged_from"` (written by SMLMData's `cat_smld` and `merge_smld`), or, as a backstop, a last frame
holding two records of one track at the same timestamp, which no single run produces. Then the latest
record per track (the first of tied ones) is resumed, `"γ"`, `"rate_source"`, `"monomer_D"` and
`"monomer_class"` are left out, and one warning is given. `simulate` then applies the continuation rule: a γ-set rate is restamped to γ·dt only if
every molecule carries γ·dt at the saved dt, and otherwise photons per record are kept; a kept D stays,
other tracks take the current setting. Extracting twice gives the same result. Continuation assumes the
SMLD comes from one simulation run, or a filtered subset of one; continuing a concatenation of different
runs is unsupported, and the γ check is a consistency check that cannot detect a molecule from another
run that happens to carry γ·dt.

# Arguments
- `smld::BasicSMLD`: SMLD of diffusing emitters from `simulate`

# Returns
- `BasicSMLD`: One emitter per track, `n_frames = 1`, every emitter at `frame = 1`

# Example
```julia
params = DiffusionSMLMConfig(t_max=5.0)
smld, info = simulate(params)

# Deprecated: continue from the records
params_new = DiffusionSMLMConfig(t_max=10.0, diff_monomer=0.2)
smld_continued, info2 = simulate(params_new; starting_conditions=extract_end_state(smld))
# Instead:
smld_continued, info2 = simulate(params_new; starting_conditions=info.end_state)
```
"""
function extract_end_state(smld::BasicSMLD{T,E}) where {T, E<:AbstractDiffusingEmitter}
    @warn string("extract_end_state is deprecated and will be removed in 0.8.0; ",
                 "continue a run from info.end_state, the DiffusionState simulate ",
                 "returns") maxlog=1
    return _extract_end_state(smld)
end

# Another SMLD type continues through its own `extract_end_state` method, as through 0.7.3.
# Internal.
_extract_end_state(smld::SMLD) = extract_end_state(smld)

# `extract_end_state` without its deprecation warning, for the deprecated SMLD start of
# `simulate`. Internal.
function _extract_end_state(smld::BasicSMLD{T,E}) where {T, E<:AbstractDiffusingEmitter}
    # SMLMData's cat_smld / merge_smld keys, or (a backstop for a hand-built concatenation) two last-frame records of
    # one track at one timestamp, which no single run produces: unknown provenance
    tie = haskey(smld.metadata, "concatenated_from") || haskey(smld.metadata, "merged_from") || _has_tie(smld.emitters)
    final = get(smld.metadata, "final_state", nothing)
    exact = !tie && final !== nothing && _final_state_matches(smld, final)
    resumed = exact ? final : _last_frame_latest(smld.emitters)
    final_emitters = [restamp(e; frame=1) for e in resumed]

    metadata = Dict{String,Any}("n_substeps" => 1)
    for key in ("simulation_type", "simulation_parameters", "dt", "camera_framerate", "camera_exposure", "γ", "rate_source",
                "monomer_mobility", "monomer_D", "monomer_class")
        tie && key in ("γ", "rate_source", "monomer_D", "monomer_class") && continue
        haskey(smld.metadata, key) && (metadata[key] = _md_copy(smld.metadata[key]))
    end
    tie && @warn "extract_end_state: a concatenation or merge of runs (metadata \"concatenated_from\" or \"merged_from\", or two last-frame records of one track at the same timestamp), which continuation does not support; provenance unknown: no γ, rate source or saved D is carried, so each molecule keeps its photons per record and takes the current diff_monomer or monomer_mobility" maxlog=1
    # A second extraction takes the stored path and returns the same emitters in the same order
    metadata["final_state"] = final_emitters
    metadata["last_frame_latest"] = _last_frame_latest(final_emitters)
    return BasicSMLD(final_emitters, smld.camera, 1, smld.n_datasets, metadata)
end

# Relative tolerance of the continuation check that a molecule carries γ·dt, so an SMLD converted to Float32 or
# written and read back keeps its rate
const CONTINUATION_RTOL = 1e-6

# The extract's metadata holds copies, so editing it leaves the source unchanged. Internal.
_md_copy(v::Union{AbstractDict,AbstractVector}) = copy(v)
_md_copy(v::SMLMSimParams) = deepcopy(v)
_md_copy(v) = v

# Two records of one track at one timestamp in the last frame present. Internal.
function _has_tie(emitters)
    isempty(emitters) && return false
    max_frame = maximum(e -> e.frame, emitters)
    seen = Set{Tuple{Int,Float64}}()
    for e in emitters
        e.frame == max_frame || continue
        key = (e.track_id, Float64(e.timestamp))
        key in seen && return true
        push!(seen, key)
    end
    return false
end

# The stored final state belongs to the emitters only if their last frame is the one the run
# recorded: the latest record per track there equals the stored copy. Filters, concatenation
# and edits that change the last frame fail this. Internal.
function _final_state_matches(smld::SMLD, final)
    ref = get(smld.metadata, "last_frame_latest", nothing)
    ref === nothing && return false
    return _last_frame_latest(smld.emitters) == ref
end

# One emitter per track: the record with the largest timestamp, sorted by track_id. Internal.
function _latest_per_track(emitters)
    latest = Dict{Int,eltype(emitters)}()
    for e in emitters
        if !haskey(latest, e.track_id) || e.timestamp > latest[e.track_id].timestamp
            latest[e.track_id] = e
        end
    end
    return [latest[id] for id in sort!(collect(keys(latest)))]
end

# Where a run starts, one method per kind of `starting_conditions`: the starting emitters
# with their photons per record for this run (`emitters`), each molecule's saved D and class
# (`D`, `class`; `nothing`: none), the source run's mixture and settings (`mix`,
# `sim_params`; SMLD only), the rate every molecule was restamped to (`γ_restamp`;
# `nothing`: each keeps its own) and how the rate was set (`rate_source`). Internal.
function _start(state::DiffusionState, params::DiffusionSMLMConfig, γ, rate_source)
    es = state.emitters
    _check_state(es, state.monomer_D, state.monomer_class, state.dt)
    i = findfirst(e -> length(_coords(e)) != params.ndims, es)
    i === nothing || throw(ArgumentError(string(
        "starting_conditions: the state holds $(length(_coords(es[i])))-dimensional ",
        "molecules and this config has ndims = $(params.ndims)")))
    i = findfirst(e -> any(c -> !(0 <= c <= params.box_size), _coords(e)), es)
    i === nothing || throw(ArgumentError(string(
        "starting_conditions: molecule $(es[i].track_id) of the state lies outside this ",
        "config's box, [0, $(params.box_size)] μm")))
    _mixture_kept(state, params.monomer_mobility) || @warn string(
        "starting_conditions: each molecule of the DiffusionState keeps the D and class ",
        "it was drawn, although this config's monomer_mobility no longer has its ",
        "population at that D; its class refers to the mixture that drew it; pass ",
        "info.end_state.emitters for fresh draws") maxlog=1
    # each molecule keeps its emission rate: photons per record scale with the step
    γ_restamp = γ === nothing ? nothing : Float64(γ)
    scale = params.dt / state.dt
    emitters = γ_restamp !== nothing ?
               [restamp(e; photons=γ_restamp * params.dt) for e in es] :
               params.dt == state.dt ? es :
               [restamp(e; photons=e.photons * scale) for e in es]
    return (emitters=emitters, D=state.monomer_D, class=state.monomer_class, mix=nothing,
            sim_params=nothing, γ_restamp=γ_restamp,
            rate_source=γ === nothing ? "photons" : rate_source)
end

function _start(smld::SMLD, params::DiffusionSMLMConfig, γ, rate_source)
    _check_records(smld)
    @warn string("simulate: continuing a diffusion run from its output records (an SMLD ",
                 "as starting_conditions) is deprecated and will be removed in 0.8.0; ",
                 "pass info.end_state of that run") maxlog=1
    # Exact end state of the previous run, one emitter per track
    start_smld = _extract_end_state(smld)
    es = start_smld.emitters
    isempty(es) && error("Starting conditions contain no emitters")
    eltype(es) <: AbstractDiffusingEmitter ||
        error("Starting conditions must contain diffusing emitters")
    md = start_smld.metadata
    γ_restamp, rate_source = γ !== nothing ? (Float64(γ), rate_source) : _saved_rate(md, es)
    emitters = γ_restamp === nothing ? es :
               [restamp(e; photons=γ_restamp * params.dt) for e in es]
    # A saved D belongs to the tracks extract_end_state kept it for; a run without a mixture
    # saves none
    saved_D = get(md, "monomer_D", nothing)
    D = saved_D === nothing || isempty(saved_D) ? nothing : saved_D
    return (emitters=emitters, D=D, class=get(md, "monomer_class", nothing),
            mix=get(md, "monomer_mobility", nothing),
            sim_params=get(md, "simulation_parameters", nothing), γ_restamp=γ_restamp,
            rate_source=rate_source)
end

function _start(es::AbstractVector{<:AbstractDiffusingEmitter},
                params::DiffusionSMLMConfig, γ, rate_source)
    ids = [e.track_id for e in es]
    if length(unique(ids)) != length(ids)
        @warn string("starting_conditions has repeated track_id values; deduplicated to ",
                     "the latest record per track; pass info.end_state of a run to ",
                     "continue it exactly") maxlog=1
        es = _latest_per_track(es)
    end
    isempty(params.monomer_mobility) || @warn string(
        "Vector starting_conditions get fresh monomer_mobility draws; pass ",
        "info.end_state of a run to keep each molecule's D") maxlog=1
    isempty(es) && error("Starting conditions contain no emitters")
    γ_restamp = γ === nothing ? nothing : Float64(γ)
    emitters = γ_restamp === nothing ? es :
               [restamp(e; photons=γ_restamp * params.dt) for e in es]
    return (emitters=emitters, D=nothing, class=nothing, mix=nothing, sim_params=nothing,
            γ_restamp=γ_restamp, rate_source=γ === nothing ? "photons" : rate_source)
end

# An SMLD start needs the records of a diffusion run; another SMLD type is left to its own
# `extract_end_state`. Internal.
_check_records(::BasicSMLD{T,E}) where {T, E<:AbstractDiffusingEmitter} = nothing
_check_records(smld::BasicSMLD) = throw(ArgumentError(string(
    "starting_conditions: an SMLD start needs the records of a diffusion run (diffusing ",
    "emitters); got records of type $(eltype(smld.emitters))")))
_check_records(::SMLD) = nothing

# Without γ, an SMLD start restamps only when the source's rate was set with γ and every
# molecule carries γ·dt_saved; otherwise each keeps its photons per record, as in 0.7.1.
# Returns the rate to restamp to (or nothing) and the rate source. Internal.
function _saved_rate(md, es)
    saved_γ, saved_dt = get(md, "γ", nothing), get(md, "dt", nothing)
    claims_γ = get(md, "rate_source", nothing) == "γ"
    carries(e) = saved_γ isa Real && saved_dt isa Real &&
                 isapprox(e.photons, saved_γ * saved_dt; rtol=CONTINUATION_RTOL)
    claims_γ && all(carries, es) && return (Float64(saved_γ), "γ")
    claims_γ && @warn string(
        "starting_conditions: the source's rate was set with γ = $saved_γ, but not every ",
        "resumed molecule carries γ·dt at its saved dt (edited photons or missing dt); ",
        "each keeps its photons per record, as in 0.7.1; pass γ to restamp every ",
        "molecule") maxlog=1
    return (nothing, get(md, "rate_source", nothing) == "default" ? "default" : "photons")
end

# Whether each molecule's saved class names a population of `mix` at the molecule's saved D
# (a D saved without a class is looked up by D). Internal.
_mixture_kept(state::DiffusionState, mix) = all(state.monomer_D) do (id, D)
    k = get(state.monomer_class, id, nothing)
    k === nothing ? any(c -> c[2] == D, mix) : 1 <= k <= length(mix) && mix[k][2] == D
end

# The rate shared by every emitter's photons per record at step dt, or nothing. Internal.
function _common_rate(es, dt)
    isempty(es) && return nothing
    p1 = es[1].photons
    return all(e -> e.photons == p1, es) ? Float64(p1) / dt : nothing
end

# Latest record of each track in the largest frame present. Internal.
function _last_frame_latest(emitters)
    isempty(emitters) && return similar(emitters, 0)
    max_frame = maximum(e -> e.frame, emitters)
    return _latest_per_track([e for e in emitters if e.frame == max_frame])
end

"""
    extract_final_state(smld::SMLD)

Deprecated, removed in 0.8.0: continue a run from `info.end_state`, the
[`DiffusionState`](@ref) `simulate` returns.

Returns a `Vector`. For an SMLD of diffusing emitters, one emitter per track: the record with
the largest timestamp in the last frame, photons unchanged, sorted by track_id. For any other
SMLD (for example fitted emitters, which have no timestamp), every record in the largest frame,
as in 0.7.1.
"""
function extract_final_state(smld::SMLD)
    Base.depwarn(string("extract_final_state is deprecated and will be removed in 0.8.0; ",
                        "select the records of the largest frame directly: filter(e -> ",
                        "e.frame == maximum(e -> e.frame, smld.emitters), smld.emitters)"),
                 :extract_final_state; force=true)
    max_frame = maximum(e -> e.frame, smld.emitters)
    return filter(e -> e.frame == max_frame, smld.emitters)
end

function extract_final_state(smld::BasicSMLD{T,E}) where {T, E<:AbstractDiffusingEmitter}
    Base.depwarn(string("extract_final_state is deprecated and will be removed in 0.8.0; ",
                        "continue a run from info.end_state, the DiffusionState simulate ",
                        "returns"), :extract_final_state; force=true)
    return _last_frame_latest(smld.emitters)
end

# Contiguous runs of sorted indices as text: [1, 2, 3, 7] -> "1-3, 7". Internal.
function _index_runs(v::Vector{Int})
    runs = String[]
    i = 1
    while i <= length(v)
        j = i
        while j < length(v) && v[j+1] == v[j] + 1
            j += 1
        end
        push!(runs, i == j ? string(v[i]) : "$(v[i])-$(v[j])")
        i = j + 1
    end
    return join(runs, ", ")
end

# A passed camera is a view into the box [0, box] (the sample). Warn once when part of it lies
# outside the box, naming the pixel columns and rows wholly outside (they can never hold a
# molecule) and those partly outside. Edges within a relative 1e-6 of the box count as on it,
# the tolerance the default camera is built with. Internal.
function _warn_camera_outside_box(camera::AbstractCamera, box::Real)
    tol = 1e-6 * box
    lo, hi = -tol, box + tol
    ex, ey = camera.pixel_edges_x, camera.pixel_edges_y
    first(ex) >= lo && last(ex) <= hi && first(ey) >= lo && last(ey) <= hi && return nothing
    outside(e) = [i for i in 1:length(e)-1 if e[i+1] <= tol || e[i] >= box - tol]
    partly(e) = [i for i in 1:length(e)-1 if !(e[i+1] <= tol || e[i] >= box - tol) && (e[i] < lo || e[i+1] > hi)]
    describe(kind, v) = isempty(v) ? nothing : "$kind $(_index_runs(v))"
    whole = filter(!isnothing, [describe("columns", outside(ex)), describe("rows", outside(ey))])
    part = filter(!isnothing, [describe("columns", partly(ex)), describe("rows", partly(ey))])
    msg = "the camera spans x $(first(ex)) to $(last(ex)) μm and y $(first(ey)) to $(last(ey)) μm, " *
          "but molecules live only in the box, 0 to $box μm"
    isempty(whole) || (msg *= "; pixel " * join(whole, " and ") * " lie wholly outside it and can never hold a molecule")
    isempty(part) || (msg *= "; pixel " * join(part, " and ") * " lie partly outside it")
    @warn msg maxlog=1
    return nothing
end
