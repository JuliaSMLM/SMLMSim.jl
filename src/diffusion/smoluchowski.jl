# A diffusion run: the starting molecules, `simulate`, and the records it returns as an SMLD.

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
             landscape::Union{Nothing, Landscape}=nothing,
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
- `override_count::Union{Nothing, Int}=nothing`: Optional override for the number of molecules; ignored, with a
  warning, when `starting_conditions` is given
- `landscape::Union{Nothing, Landscape}=nothing`: what the molecules feel where they are, such as partly permeable
  barriers ([`Landscape`](@ref)). For a 2D run; with barriers or binding, one whose molecules do not pair (`r_react = 0`). With a
  [`DensityMap`](@ref), a new run starts its molecules at random places drawn from the map. To continue a run, give it again
- `camera::Union{Nothing, AbstractCamera}=nothing`: Camera model (default: IdealCamera with 100nm pixels)
  - If `nothing`, creates an IdealCamera of 100 nm pixels, the fewest that cover the box (a box
    within a relative 1e-6 of a whole number of pixels, as Float64 or Float32 rounding leaves
    it, gets exactly that many)
  - Can specify SCMOSCamera for realistic noise modeling
  - The box [0, box_size] in each dimension is the sample, and a camera is a view into it: a
    camera smaller than the box sees molecules diffuse in and out of view, and pixels of a camera
    that lie outside the box can never hold a molecule (`simulate` warns, naming them)
- Additional keywords are ignored with a warning naming them. This use is deprecated
  and will throw in 0.8.0. Through 0.7.3 additional keywords were ignored silently.

# Warnings
Each warns once in every run it applies to, and the run goes on by the stated rule: an `r_react`
above 0 and below 0.001 μm, at which molecules still pair, a `d_dimer`
not larger than `r_react` with `k_bind = Inf`, so that pairs hardly ever come apart (see [`DiffusionSMLMConfig`](@ref)), `camera_exposure` or the frame period not an
integer multiple of `dt` (rounded to the nearest step count), `camera_exposure` longer than the
frame period (capped at the frame period), `t_max` under one frame period (one frame is
simulated), Vector `starting_conditions` with repeated track_id (latest record per track), a
`DiffusionState` whose molecules' populations this `monomer_mobility` no longer has (each
keeps its D and class), dimers without a matching partner (converted to monomers), a vector
or SMLD start whose molecules are not `ndims`-dimensional (they keep their dimension) or lie
outside the box (they stay there until a step moves them in), `override_count` with
`starting_conditions` (ignored), and a passed camera that reaches outside the box (no molecule is ever in its pixels
outside the box).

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
                 landscape::Union{Nothing, Landscape}=nothing,
                 kwargs...)

    start_time = time_ns()

    if !isempty(kwargs)
        @warn "simulate(::DiffusionSMLMConfig): ignored keywords: $(join(keys(kwargs), ", ")); extra keywords are deprecated and will throw in 0.8.0"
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
        @warn "t_max ($(params.t_max) s) is shorter than one frame period (1/camera_framerate = $(1 / params.camera_framerate) s); simulating one frame"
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
    # (one `_start` method each, in continuation.jl), then the checks every start shares
    prior_D = prior_class = prior_mix = sim_params = nothing
    γ_val = γ_new
    if starting_conditions === nothing
        emitters = build_emitters(params, record_photons, override_count)
    else
        override_count === nothing || @warn string(
            "simulate: override_count is ignored with starting_conditions, which set the ",
            "molecules of the run")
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
            @warn "starting_conditions has dimers without a matching dimer partner; converted to monomers"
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
                     "keep a γ rate) for fresh draws")
    end

    _warn_pairing(params, emitters, id -> get(track_D, id, params.diff_monomer))
    landscape === nothing || _check_landscape(landscape, params, emitters)
    field = landscape === nothing ? nothing : LandscapeField(landscape, params)
    # a new run starts at the equilibrium of the density map
    starting_conditions === nothing && field !== nothing && !isempty(field.density.shares) &&
        (emitters = [_put(e, _random_place(field, params), params.box_size) for e in emitters])
    # molecules that pair, or are in pairs, move together, on the maps if there are any
    paired = params.r_react > 0 || any(e -> e.state == :dimer, emitters)
    maps = field !== nothing && _mapped(field) ? field : nothing
    # what a structure held in an earlier run is free where nothing binds
    (landscape === nothing || landscape.binding === nothing) && any(e -> e.state == :bound, emitters) &&
        (emitters = [e.state == :bound ? restamp(e; state=:monomer) : e for e in emitters])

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
        emitters = field !== nothing && !paired ? _step_in(field, emitters, track_D, params) :
                   update_system(emitters, params, params.dt; track_D=isempty(track_D) ? nothing : track_D,
                                 moved_immobile=moved_immobile, split_unfit=split_unfit, field=maps)
    end

    # Under :fixed, formation, bound motion and dissociation move immobile members: say so once per run
    moved_immobile[] && @warn "pair_mobility = :fixed moved immobile molecules (monomer D = 0): forming a pair places both partners d_dimer apart about their midpoint, a bound pair moves with diff_dimer and rotates with diff_dimer_rot, and on dissociation a pair closer than r_react is spread r_react apart about its midpoint; use pair_mobility = :min to keep such pairs in place"

    split_unfit[] && @warn "box_size=$(params.box_size) is too small to place dissociated partners r_react=$(params.r_react) apart along their axis; they stayed where they were (0.7.1's behaviour) and may have re-formed at once"

    # Convert to SMLD
    smld = create_smld(camera_emitters, camera, params; track_D=track_D, track_class=track_class, γ=γ_val,
                       rate_source=rate_source, n_frames=n_frames, n_sub=n_sub)
    landscape === nothing || (smld.metadata["landscape"] = landscape)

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
Internal, and kept through 0.7.

# Arguments
- `emitters::Vector{<:AbstractEmitter}`: Vector of static emitters to convert
- `photons::Float64=1000.0`: Number of photons to assign (kept as given by `simulate` unless `γ` is passed)
- `state::Symbol=:monomer`: Initial state (:monomer or :dimer)

# Returns
- `Vector{<:AbstractDiffusingEmitter}`: Vector of diffusing emitters. An `Emitter2D` or `Emitter3D`, which has no
  dataset or track_id, gets dataset 1 and a track_id above the largest in `emitters`, in input order.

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
    has_id(e) = e isa Union{Emitter2DFit, Emitter3DFit}
    last_id = maximum(e -> has_id(e) ? e.track_id : 0, emitters; init=0)
    
    for e in emitters
        track_id = has_id(e) ? e.track_id : (last_id = Base.Checked.checked_add(last_id, 1))
        if isa(e, Emitter2D) || isa(e, Emitter2DFit)
            # Create a new diffusing emitter from the static one
            diffusing_e = DiffusingEmitter2D{Float64}(
                e.x, e.y,           # Position
                photons,            # Photons
                0.0,                # Initial timestamp
                1,                  # Initial frame
                has_id(e) ? e.dataset : 1,   # Dataset
                track_id,           # ID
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
                has_id(e) ? e.dataset : 1,   # Dataset
                track_id,           # ID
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
    @warn msg
    return nothing
end

# SMLD conversion utilities
"""
    create_smld(emitters::Vector{<:AbstractDiffusingEmitter}, camera::AbstractCamera, params::DiffusionSMLMConfig)

Convert a collection of diffusing emitters to a BasicSMLD object.

# Arguments
- `emitters::Vector{<:AbstractDiffusingEmitter}`: Collection of emitters from simulation
- `camera::AbstractCamera`: Camera model for imaging
- `params::DiffusionSMLMConfig`: Simulation parameters, stored as `metadata["simulation_parameters"]`; its `dt`
  is also stored as `metadata["dt"]`, a snapshot that later edits of the mutable config do not change
- `track_D::Dict{Int,Float64}`: Per-track monomer diffusion coefficients, stored as `metadata["monomer_D"]`; the
  config's mixture is stored as `metadata["monomer_mobility"]`, a copy that later edits of the config do not change
- `track_class::Dict{Int,Int}`: Per-track mobility class (index into `monomer_mobility`), stored as `metadata["monomer_class"]`
- `γ::Union{Nothing,Real}=nothing`: Emission rate, photons/s, stored as `metadata["γ"]`; no key when `nothing`
- `rate_source::Union{Nothing,String}=nothing`: How the rate was set (`"γ"`, `"photons"` or `"default"`), stored as
  `metadata["rate_source"]`; no key when `nothing`
- `n_frames::Union{Nothing,Int}=nothing`: Frame count of the movie; the largest frame present when `nothing`
- `n_sub::Int`: Records of each molecule in a frame, stored as `metadata["n_substeps"]`; computed from `params` by default

# Returns
- `BasicSMLD`: SMLD containing all emitters for further analysis or visualization
"""
function create_smld(emitters::Vector{<:AbstractDiffusingEmitter}, camera::AbstractCamera, params::DiffusionSMLMConfig;
                     track_D::Dict{Int,Float64}=Dict{Int,Float64}(),
                     track_class::Dict{Int,Int}=Dict{Int,Int}(),
                     γ::Union{Nothing,Real}=nothing, rate_source::Union{Nothing,String}=nothing,
                     n_frames::Union{Nothing,Int}=nothing,
                     n_sub::Int=substeps_per_frame(params)[1])
    # Determine max frame number
    max_frame = n_frames !== nothing ? n_frames : isempty(emitters) ? 0 : maximum(e -> e.frame, emitters)
    
    # Create metadata
    metadata = Dict{String,Any}(
        "simulation_type" => "diffusion",
        "simulation_parameters" => params,
        "dt" => params.dt,
        "camera_framerate" => params.camera_framerate,
        "camera_exposure" => params.camera_exposure,
        "n_substeps" => n_sub,
        "monomer_D" => track_D,
        "monomer_class" => track_class,
        "monomer_mobility" => copy(params.monomer_mobility),
        "pair_mobility" => params.pair_mobility
    )
    γ === nothing || (metadata["γ"] = γ)
    rate_source === nothing || (metadata["rate_source"] = rate_source)
    
    # Create SMLD object
    return BasicSMLD(
        emitters,
        camera,
        max_frame,       # nframes based on camera framerate
        maximum(e -> e.dataset, emitters; init=1),  # molecules a run starts from keep their dataset
        metadata
    )
end

"""
    get_frame(smld::BasicSMLD, frame_num::Int)

Extract emitters from a specific frame.

# Arguments
- `smld::BasicSMLD`: SMLD containing all emitters
- `frame_num::Int`: Frame number to extract

# Returns
- `BasicSMLD`: New SMLD containing only emitters from the specified frame. They keep their frame number, and the
  SMLD keeps the frame count of `smld`, so `gen_images` of it renders every frame, all blank but this one. For the
  image of frame `k` alone, call `gen_images(smld, psf; frames=[k])`.
"""
function get_frame(smld::BasicSMLD, frame_num::Int)
    # Filter emitters by frame
    frame_emitters = filter(e -> e.frame == frame_num, smld.emitters)
    
    # Create new SMLD with same metadata
    return BasicSMLD(
        frame_emitters,
        smld.camera,
        smld.n_frames,  # the emitters keep their frame number
        smld.n_datasets,
        copy(smld.metadata)
    )
end
