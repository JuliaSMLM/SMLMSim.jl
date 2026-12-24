"""
    Analysis functions for diffusion simulations.

This file contains functions for analyzing diffusion simulations,
including dimer detection and analysis of diffusion dynamics.
"""

"""
    get_dimers(smld::BasicSMLD)

Extract a new BasicSMLD containing only emitters in dimer state.

# Arguments
- `smld::BasicSMLD`: Original SMLD with all emitters

# Returns
- `BasicSMLD`: New SMLD containing only dimers

# Example
```julia
# Extract only dimers from simulation results
smld, info = simulate(params)
dimer_smld = get_dimers(smld)
```
"""
function get_dimers(smld::BasicSMLD)
    # Extract emitters in dimer state
    dimer_emitters = filter(e -> e.state == :dimer, smld.emitters)
    
    # Create new SMLD with same parameters but only dimer emitters
    BasicSMLD(
        dimer_emitters,
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        copy(smld.metadata)
    )
end

"""
    get_monomers(smld::BasicSMLD)

Extract a new BasicSMLD containing only emitters in monomer state.

# Arguments
- `smld::BasicSMLD`: Original SMLD with all emitters

# Returns
- `BasicSMLD`: New SMLD containing only monomers
"""
function get_monomers(smld::BasicSMLD)
    # Extract emitters in monomer state
    monomer_emitters = filter(e -> e.state == :monomer, smld.emitters)
    
    # Create new SMLD with same parameters but only monomer emitters
    BasicSMLD(
        monomer_emitters,
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        copy(smld.metadata)
    )
end

"""
    filter_by_state(smld::BasicSMLD, state::Symbol)

Filter emitters by their state (monomer or dimer).

# Arguments
- `smld::BasicSMLD`: The original SMLD with diffusing emitters
- `state::Symbol`: State to filter by (:monomer or :dimer)

# Returns
- `BasicSMLD`: New SMLD containing only emitters with the specified state

# Example
```julia
# Get only monomers
monomer_smld = SMLMSim.InteractionDiffusion.filter_by_state(smld, :monomer)

# Get only dimers
dimer_smld = SMLMSim.InteractionDiffusion.filter_by_state(smld, :dimer)
```
"""
function filter_by_state(smld::BasicSMLD, state::Symbol)
    # Filter emitters by state
    filtered_emitters = filter(e -> e.state == state, smld.emitters)
    
    # Create new SMLD with same metadata
    return BasicSMLD(
        filtered_emitters,
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        copy(smld.metadata)
    )
end

"""
    analyze_dimer_fraction(smld::BasicSMLD)

Calculate the exposure-averaged fraction of molecules bound in dimers per frame, in [0, 1].
For each molecule (dataset and track_id) and frame, count the fraction of records with `state == :dimer`, then
average those fractions over the molecules in each frame, those of every dataset. Record order does not affect the
result; only `frame`, `track_id`, and `state` are needed from each emitter, and `dataset` counts when it is there. Runs joined
without a dataset number of their own throw an `ArgumentError`.
Through 0.7.3 the numerator counted sub-step records and divided by two, so the reported
value depended on the number of sub-steps and could exceed 1; with one record per molecule
it reported half the fraction of molecules bound.

# Arguments
- `smld::BasicSMLD`: SMLD containing all emitters

# Returns
- `Tuple{Vector{Int}, Vector{Float64}}`: Frame numbers and dimer fractions

# Example
```julia
# Calculate dimer fraction over time
frames, fractions = analyze_dimer_fraction(smld)
# plot frames against fractions with a plotting package of your choice
```
"""
function analyze_dimer_fraction(smld::BasicSMLD)
    histories = _histories(smld.emitters)
    # The fraction of its records in which each molecule is bound, for every frame
    by_frame = Dict{Int,Vector{Float64}}()
    # Fix the summation order as well, so shuffled records give identical fractions.
    for molecule in sort!(collect(keys(histories)))
        idx, start = histories[molecule], 1
        while start <= length(idx)
            frame, stop = smld.emitters[idx[start]].frame, start
            while stop < length(idx) && smld.emitters[idx[stop+1]].frame == frame; stop += 1; end
            push!(get!(by_frame, frame, Float64[]), count(i -> smld.emitters[i].state == :dimer, @view idx[start:stop]) / (stop - start + 1))
            start = stop + 1
        end
    end
    frames = sort!(collect(keys(by_frame)))
    return frames, [mean(by_frame[frame]) for frame in frames]
end

# Which molecule a record belongs to: joined runs, one a dataset, number their molecules alike. A record without a dataset is of the first
_molecule(e) = (hasproperty(e, :dataset) ? Int(e.dataset) : 1, Int(e.track_id))

# Frame-only records remain supported; equal temporal keys keep their input order.
_record_time_key(e) = hasproperty(e, :timestamp) ? (e.frame, e.timestamp) : (e.frame,)

# The indices of the records of each molecule, by (dataset, track_id), sorted stably by time. A molecule is at one place at a time,
# and its time runs on with the frames: if not, the records are of joined runs that number their molecules alike. Internal.
function _histories(emitters)
    histories = Dict{Tuple{Int,Int},Vector{Int}}()
    for (i, e) in enumerate(emitters)
        push!(get!(histories, _molecule(e), Int[]), i)
    end
    for ((dataset, id), idx) in histories
        sort!(idx, by=i -> _record_time_key(emitters[i]), alg=MergeSort)
        for k in 2:length(idx)
            a, b = emitters[idx[k-1]], emitters[idx[k]]
            hasproperty(a, :timestamp) && hasproperty(b, :timestamp) || continue
            twice = _record_time_key(a) == _record_time_key(b) && (a.x, a.y) != (b.x, b.y)
            (twice || b.timestamp < a.timestamp) &&
                throw(ArgumentError(string("molecule $id of dataset $dataset ", twice ? "is at two places at the time $(a.timestamp) s" :
                                           "goes back in time from $(a.timestamp) to $(b.timestamp) s at frame $(b.frame)",
                                           ", as when runs are joined that number their molecules alike; analyze each run on its own, or join them ",
                                           "with merge_smld(...; adjust_datasets=true)")))
        end
    end
    return histories
end

"""
    track_state_changes(smld::BasicSMLD)

Track state changes of molecules over time.
For simulation output, the result does not depend on record order: each track is sorted
stably by `(frame, timestamp)`. Records without timestamps are sorted by frame only;
equal sort keys retain their input order. Through 0.7.3 sub-step records within a frame
kept their input order, so reversing or shuffling simulation output could change the history.
Throws an `ArgumentError` when two datasets have a molecule of the same number, or when the records
of a molecule are of joined runs (two places at one time, or time going back): take one dataset or run at a time.

# Arguments
- `smld::BasicSMLD`: SMLD containing all emitters

# Returns
- `Dict{Int, Vector{Tuple{Int, Symbol}}}`: Dictionary mapping molecule IDs to
  vectors of (frame, state) pairs

# Example
```julia
# Track state changes of molecules
state_history = SMLMSim.InteractionDiffusion.track_state_changes(smld)

# Plot state history for molecule 1
history = state_history[1]
frames = [h[1] for h in history]
states = [h[2] for h in history]
```
"""
function track_state_changes(smld::BasicSMLD)
    histories = _histories(smld.emitters)
    
    # Initialize state history
    state_history = Dict{Int, Vector{Tuple{Int, Symbol}}}()
    
    # For each molecule, track state changes. Fix insertion order too, so callers aggregate histories in the same order.
    for (dataset, id) in sort!(collect(keys(histories)); by=reverse)
        haskey(state_history, id) &&
            throw(ArgumentError("more than one dataset has a molecule $id; take one dataset at a time, for example with SMLMData's @filter(smld, dataset == $dataset)"))

        # Extract frame and state, ordered by frame and sub-step time
        history = [(smld.emitters[i].frame, smld.emitters[i].state) for i in histories[(dataset, id)]]
        
        # Remove consecutive duplicates
        unique_history = Vector{Tuple{Int, Symbol}}()
        last_state = nothing
        
        for (frame, state) in history
            if state != last_state
                push!(unique_history, (frame, state))
                last_state = state
            end
        end
        
        state_history[id] = unique_history
    end
    
    return state_history
end

"""
    analyze_dimer_lifetime(smld::BasicSMLD)

Estimate the mean dimer lifetime in seconds by censored maximum likelihood:
`τ̂ = total bound time (unfinished intervals included) / number of observed breaks`.
The model assumes exponential lifetimes. It is the lifetime of what the records show: partners that break and
meet again before the next record count as one unbroken interval, and a break is seen only at the next record, so the
result is longer than `1/k_off`.

A bound interval starts at its first `:dimer` record. A completed interval ends at the first
following `:monomer` record and counts one break; an unfinished interval ends at the track's
last record and counts no break. Durations are timestamp differences when available,
otherwise frame differences divided by `camera_framerate` from the simulation metadata.
The intervals of every molecule of every dataset count; runs joined without a dataset number of their own,
seen by a molecule at two places at one time or by time going back, throw an `ArgumentError`. Return `0.0` when there is no bound time, and `Inf` when there is positive bound time but no
observed break: the estimate diverges. When camera exposure is shorter than the frame period,
a break during the gap appears at the next frame's first record.

Through 0.7.3 a dimer still bound at the end counted as lifetime 0; the first 0.7.4 work
averaged only completed intervals, which is still biased low.
For simulation output, the result does not depend on record order: tracks are sorted
stably by `(frame, timestamp)`, or by frame alone for records without timestamps. Equal
sort keys retain their input order. Through 0.7.3 sub-step records within a frame kept their
input order, so reversing or shuffling simulation output could change the lifetime.

# Arguments
- `smld::BasicSMLD`: SMLD containing all emitters

# Returns
- `Float64`: Censored maximum-likelihood mean lifetime in seconds, `0.0`, or `Inf`

"""
function analyze_dimer_lifetime(smld::BasicSMLD)
    histories = _histories(smld.emitters)

    interval_duration(start, stop) = if hasproperty(start, :timestamp) && hasproperty(stop, :timestamp)
        Float64(stop.timestamp - start.timestamp)
    else
        params = smld.metadata["simulation_parameters"]
        (stop.frame - start.frame) / params.camera_framerate
    end

    total_bound_time = 0.0
    breaks = 0
    # Fix the aggregation order as well as the chronology within each track.
    for molecule in sort!(collect(keys(histories)))
        idx = histories[molecule]
        dimer_start = nothing
        for i in idx
            e = smld.emitters[i]
            if e.state == :dimer
                dimer_start === nothing && (dimer_start = e)
            elseif e.state == :monomer && dimer_start !== nothing
                total_bound_time += interval_duration(dimer_start, e)
                breaks += 1
                dimer_start = nothing
            end
        end
        if dimer_start !== nothing
            total_bound_time += interval_duration(dimer_start, smld.emitters[last(idx)])
        end
    end

    return total_bound_time == 0.0 ? 0.0 : breaks == 0 ? Inf : total_bound_time / breaks
end

"""
    frame_dimer_truth(smld::BasicSMLD)

Per-frame dimer ground truth for every molecule in a diffusion simulation.

Returns a `Vector` of `NamedTuple{(:frame, :track_id, :partner_id, :bound_fraction, :t_form, :t_break, :mixed, :dataset)}`,
one row per (frame, dataset, track_id) present, in that order. Runs joined without a dataset number of their own,
seen by a molecule at two places at one time or by time going back, throw an `ArgumentError`.

- `bound_fraction`: fraction of the track's records in that frame with `state == :dimer`
- `partner_id::Int`: partner of the last bound record in the frame, or `0` if none was bound
- `t_form::Float64`: timestamp of the first record in the frame that is `:dimer` while the
  track's previous record (in time, across frames) was `:monomer`; `NaN` if none
- `t_break::Float64`: the same for `:monomer` after `:dimer`
- `mixed::Bool`: `true` when the row's `partner_id` is nonzero and exactly one of the track and its
  partner is immobile (monomer D == 0), read from `smld.metadata["monomer_D"]`, or for an SMLD without
  a track there from its `"monomer_class"` and the `monomer_mobility` of `"simulation_parameters"`, else
  that config's `diff_monomer` (the D a track without a saved D moves with); `false` when unbound or
  when a D is not known. Two mobile partners with different D, or two
  immobile ones, are not mixed. The metadata hold the D of one run's molecules, by `track_id`: for joined runs
  it warns that `mixed` can be wrong; call this for each run
- `dataset::Int`: dataset of the molecule

This is sub-step resolution. With exposure shorter than the frame period, a change that
happens during the gap between exposures shows at the next frame's first record.
The result does not depend on simulation record order: tracks are sorted stably by
`(frame, timestamp)`, with equal sort keys retaining their input order.
"""
function frame_dimer_truth(smld::BasicSMLD)
    histories = _histories(smld.emitters)

    Dsaved = get(smld.metadata, "monomer_D", nothing)
    class = get(smld.metadata, "monomer_class", nothing)
    cfg = get(smld.metadata, "simulation_parameters", nothing)
    mix = cfg isa DiffusionSMLMConfig ? cfg.monomer_mobility : Tuple{Float64,Float64}[]
    Dsaved === nothing || isempty(Dsaved) || !any(k -> haskey(smld.metadata, k), ("merged_from", "concatenated_from")) ||
        @warn "frame_dimer_truth: joined runs keep the diffusion coefficients of the first run only, so the field `mixed` can be wrong for the others; call it for each run on its own"
    # The D each track moved with: its saved D, else its class's D in the saved mixture, else the run's diff_monomer
    D_of(id) = Dsaved !== nothing && haskey(Dsaved, id) ? Float64(Dsaved[id]) :
               class !== nothing && haskey(class, id) && 1 <= class[id] <= length(mix) ? mix[class[id]][2] :
               cfg isa DiffusionSMLMConfig ? cfg.diff_monomer : nothing
    function is_mixed(id, partner)
        partner == 0 && return false
        D1, D2 = D_of(id), D_of(partner)
        return D1 !== nothing && D2 !== nothing && ((D1 == 0) ⊻ (D2 == 0))
    end

    rows = NamedTuple{(:frame, :track_id, :partner_id, :bound_fraction, :t_form, :t_break, :mixed, :dataset),
                      Tuple{Int,Int,Int,Float64,Float64,Float64,Bool,Int}}[]
    for ((dataset, id), idx) in histories
        recs = smld.emitters[idx]
        # Records are frame/time sorted, so each frame is one contiguous run.
        n = 0
        n_bound = 0
        partner = 0
        t_form = NaN
        t_break = NaN
        for (k, e) in enumerate(recs)
            if k > 1 && e.frame != recs[k-1].frame
                push!(rows, (frame=recs[k-1].frame, track_id=id, partner_id=partner,
                             bound_fraction=n_bound / n, t_form=t_form, t_break=t_break,
                             mixed=is_mixed(id, partner), dataset=dataset))
                n = 0
                n_bound = 0
                partner = 0
                t_form = NaN
                t_break = NaN
            end
            n += 1
            if e.state == :dimer
                n_bound += 1
                partner = something(e.partner_id, 0)
            end
            if k > 1
                prev = recs[k-1].state
                if isnan(t_form) && e.state == :dimer && prev == :monomer
                    t_form = Float64(e.timestamp)
                elseif isnan(t_break) && e.state == :monomer && prev == :dimer
                    t_break = Float64(e.timestamp)
                end
            end
        end
        push!(rows, (frame=recs[end].frame, track_id=id, partner_id=partner,
                     bound_fraction=n_bound / n, t_form=t_form, t_break=t_break,
                     mixed=is_mixed(id, partner), dataset=dataset))
    end
    sort!(rows, by = r -> (r.frame, r.dataset, r.track_id))
    return rows
end
