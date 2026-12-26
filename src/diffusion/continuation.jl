# Starting a run where another ended: what each kind of `starting_conditions` starts from, and the
# deprecated functions that rebuild an end state from a run's records. The checks every start shares
# (partners of dimers, saved D and class against the mixture) are in `simulate`, in smoluchowski.jl.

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
params_new = DiffusionSMLMConfig(t_max=10.0, diff_monomer=0.05)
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
    tie && @warn "extract_end_state: a concatenation or merge of runs (metadata \"concatenated_from\" or \"merged_from\", or two last-frame records of one track at the same timestamp), which continuation does not support; provenance unknown: no γ, rate source or saved D is carried, so each molecule keeps its photons per record and takes the current diff_monomer or monomer_mobility"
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
    _check_one_dataset(es, params)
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
        "info.end_state.emitters for fresh draws")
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
    # the records it starts from: parts of one continued run, joined as datasets, end in the last alone
    records = smld isa BasicSMLD ? smld.emitters : es
    last_frame = maximum(e -> e.frame, records; init=0)
    _check_one_dataset([e for e in records if e.frame == last_frame], params)
    isempty(es) && error("Starting conditions contain no emitters")
    eltype(es) <: AbstractDiffusingEmitter ||
        error("Starting conditions must contain diffusing emitters")
    _check_start_fit(es, params)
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
    _check_one_dataset(es, params)      # before molecules numbered alike are taken for one
    ids = [e.track_id for e in es]
    if length(unique(ids)) != length(ids)
        @warn string("starting_conditions has repeated track_id values; deduplicated to ",
                     "the latest record per track; pass info.end_state of a run to ",
                     "continue it exactly")
        es = _latest_per_track(es)
    end
    isempty(params.monomer_mobility) || @warn string(
        "Vector starting_conditions get fresh monomer_mobility draws; pass ",
        "info.end_state of a run to keep each molecule's D")
    isempty(es) && error("Starting conditions contain no emitters")
    _check_start_fit(es, params)
    γ_restamp = γ === nothing ? nothing : Float64(γ)
    emitters = γ_restamp === nothing ? es :
               [restamp(e; photons=γ_restamp * params.dt) for e in es]
    return (emitters=emitters, D=nothing, class=nothing, mix=nothing, sim_params=nothing,
            γ_restamp=γ_restamp, rate_source=γ === nothing ? "photons" : rate_source)
end

# Molecules of several datasets are of independent runs, and would pair with each other. Internal.
function _check_one_dataset(es, params::DiffusionSMLMConfig)
    params.r_react == 0 || allequal(e.dataset for e in es) || throw(ArgumentError(string(
        "starting_conditions: the molecules are of several datasets, which are independent, and would pair with each other; ",
        "start a run from each dataset by itself, or set r_react = 0")))
    return nothing
end

# Molecules given as a vector or an SMLD against the config: a warning when their dimension is not `ndims` or
# some lie outside the box, an error when they are of two dimensions, which no step can move together. (A
# `DiffusionState` that does not fit is an error.) Internal.
function _check_start_fit(es, params::DiffusionSMLMConfig)
    nd = length(_coords(first(es)))
    all(e -> length(_coords(e)) == nd, es) ||
        throw(ArgumentError("starting_conditions: the molecules are partly 2D and partly 3D"))
    nd == params.ndims || @warn string(
        "starting_conditions: the molecules are $nd-dimensional and this config has ndims = ",
        "$(params.ndims); the run keeps the molecules' dimension")
    n = count(e -> any(c -> !(0 <= c <= params.box_size), _coords(e)), es)
    n == 0 || @warn string(
        "starting_conditions: $n of $(length(es)) molecules start outside this config's box, ",
        "[0, $(params.box_size)] μm; they are recorded there until a step moves them into the ",
        "box, and a pair held by an immobile partner stays outside")
    return nothing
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
        "molecule")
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
