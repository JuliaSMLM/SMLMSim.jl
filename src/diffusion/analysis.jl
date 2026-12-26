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
For each (frame, dataset, track_id), count the fraction of records with `state == :dimer`, then
average those fractions over the molecules in each frame, those of every dataset. Record order does not affect the
result; only `frame`, `track_id`, and `state` are needed from each emitter, and `dataset` counts when it is there. Join runs
with `merge_smld(...; adjust_datasets=true)`, and the parts of one continued run with `adjust_frames=true` as well, which gives
the result of the run in one piece. Throws an `ArgumentError` when a molecule is at two places at one time, as in runs joined
without either.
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
    _histories(smld.emitters; times=false)      # refuses runs joined without telling their molecules apart
    # Count bound and total records independently for every molecule in every frame.
    by_frame = Dict{Int,Dict{Tuple{Int,Int},Tuple{Int,Int}}}()
    for e in smld.emitters
        tracks = get!(by_frame, e.frame) do
            Dict{Tuple{Int,Int},Tuple{Int,Int}}()
        end
        n_bound, n_records = get(tracks, _molecule(e), (0, 0))
        tracks[_molecule(e)] = (n_bound + (e.state == :dimer), n_records + 1)
    end

    frames = sort!(collect(keys(by_frame)))
    fractions = Float64[]
    for frame in frames
        tracks = by_frame[frame]
        # Fix the summation order as well, so shuffled records give identical fractions.
        ids = sort!(collect(keys(tracks)))
        push!(fractions, mean(tracks[id][1] / tracks[id][2] for id in ids))
    end
    return frames, fractions
end

# Which molecule a record belongs to: joined runs, one a dataset, number their molecules alike. A record without a dataset is of the first
_molecule(e) = (hasproperty(e, :dataset) ? Int(e.dataset) : 1, Int(e.track_id))

_place(e) = hasproperty(e, :z) ? (e.x, e.y, e.z) : (e.x, e.y)

# Frame-only records remain supported; equal temporal keys keep their input order.
_record_time_key(e) = hasproperty(e, :timestamp) ? (e.frame, e.timestamp) : (e.frame,)

# The indices of the records of each molecule, by (dataset, track_id), sorted stably by frame and time. Refuses what cannot be one
# molecule: two places at one time and, where the caller subtracts or returns times, a time that does not go on from one frame to
# the next. `advice` ends the first message. Internal.
function _histories(emitters; times::Bool,
                    advice="analyze each run on its own, or join them with merge_smld(...; adjust_datasets=true)")
    histories = Dict{Tuple{Int,Int},Vector{Int}}()
    for (i, e) in enumerate(emitters)
        push!(get!(histories, _molecule(e), Int[]), i)
    end
    for ((dataset, id), idx) in histories
        sort!(idx, by=i -> _record_time_key(emitters[i]), alg=MergeSort)
        for k in 2:length(idx)
            a, b = emitters[idx[k-1]], emitters[idx[k]]
            hasproperty(a, :timestamp) && hasproperty(b, :timestamp) || continue
            _record_time_key(a) == _record_time_key(b) && _place(a) != _place(b) &&
                throw(ArgumentError(string("molecule $id of dataset $dataset is at two places at the time $(a.timestamp) s, as when ",
                    "joined runs number their molecules alike; ", advice)))
            times && b.frame != a.frame && b.timestamp <= a.timestamp &&
                throw(ArgumentError(string("the time of molecule $id of dataset $dataset does not go on from frame $(a.frame) ($(a.timestamp) s) to ",
                    "frame $(b.frame) ($(b.timestamp) s), as in runs, or parts of a continued run, joined with merge_smld(...; adjust_frames=true) ",
                    "alone; join them with adjust_datasets=true as well, which keeps the times of each apart")))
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
The parts of one continued run joined with `merge_smld(...; adjust_frames=true, adjust_datasets=true)` give the history of the
run in one piece: a molecule number in datasets that follow one another in frames is read as one molecule. Take independent
runs one at a time, since they number their molecules alike. Throws an `ArgumentError` when two datasets that overlap in
frames have a molecule of the same number, or when a molecule is at two places at one time.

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
    histories = _histories(smld.emitters; times=false, advice=string("analyze each run on its own; the parts of one continued run ",
        "can be joined with merge_smld(...; adjust_frames=true, adjust_datasets=true)"))

    # First and last frame of each dataset: the parts of one run follow one another, independent runs side by side overlap
    spans = Dict{Int, Tuple{Int, Int}}()
    for e in smld.emitters
        dataset = first(_molecule(e))
        lo, hi = get(spans, dataset, (e.frame, e.frame))
        spans[dataset] = (min(lo, e.frame), max(hi, e.frame))
    end

    # By molecule, then its datasets in the order of their frames. The fixed insertion order lets callers aggregate histories in the same order.
    state_history = Dict{Int, Vector{Tuple{Int, Symbol}}}()
    before = 0      # the dataset read just before
    for (dataset, id) in sort!(collect(keys(histories)); by=((dataset, id),) -> (id, spans[dataset], dataset))
        haskey(state_history, id) && spans[dataset][1] <= spans[before][2] &&
            throw(ArgumentError(string("datasets $before and $dataset overlap in frames and both have a molecule $id; take one dataset at a time, ",
                "for example with SMLMData's @filter(smld, dataset == $dataset), or join the parts of one continued run with ",
                "merge_smld(...; adjust_frames=true, adjust_datasets=true)")))
        history = get!(state_history, id, Tuple{Int, Symbol}[])
        # Keep a record only where the state differs from the one before
        for i in histories[(dataset, id)]
            e = smld.emitters[i]
            (isempty(history) || last(history)[2] != e.state) && push!(history, (e.frame, e.state))
        end
        before = dataset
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
The intervals of every molecule of every dataset count. Join runs with `merge_smld(...; adjust_datasets=true)`, and the parts of
one continued run with `adjust_frames=true` as well. An interval cut between two parts counts as unfinished in the first and goes
on in the second; the time between the two parts, and a break in it, are not counted, so each part needs at least two records of
a molecule. Throws an `ArgumentError` when a molecule is at two places at one time or its time does not go on from one frame to
the next, as in runs joined without `adjust_datasets=true`. Return `0.0` when there is no bound time, and `Inf` when there is
positive bound time but no observed break: the estimate diverges. When camera exposure is shorter than the frame period,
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
    histories = _histories(smld.emitters; times=true)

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
one row per (frame, dataset, track_id) present, in that order. Join runs with `merge_smld(...; adjust_datasets=true)`, and the
parts of one continued run with `adjust_frames=true` as well; `t_form` and `t_break` are then times in their own run or part, and a
change between two parts is not seen. Throws an `ArgumentError` when a molecule is at two places at one time or its time does
not go on from one frame to the next, as in runs joined without `adjust_datasets=true`.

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
  immobile ones, are not mixed. The metadata hold the settings and D of one run's molecules, by `track_id`: for joined runs
  it warns that `mixed` can be wrong (it is right for the parts of one continued run); call this for each run
- `dataset::Int`: dataset of the molecule

This is sub-step resolution. With exposure shorter than the frame period, a change that
happens during the gap between exposures shows at the next frame's first record.
The result does not depend on simulation record order: tracks are sorted stably by
`(frame, timestamp)`, with equal sort keys retaining their input order.
"""
function frame_dimer_truth(smld::BasicSMLD)
    histories = _histories(smld.emitters; times=true)

    Dsaved = get(smld.metadata, "monomer_D", nothing)
    class = get(smld.metadata, "monomer_class", nothing)
    cfg = get(smld.metadata, "simulation_parameters", nothing)
    mix = cfg isa DiffusionSMLMConfig ? cfg.monomer_mobility : Tuple{Float64,Float64}[]
    any(k -> haskey(smld.metadata, k), ("merged_from", "concatenated_from")) &&
        @warn "frame_dimer_truth: joined runs keep the diffusion coefficients of the first run only, so the field `mixed` can be wrong for the others, unless they continue it; call it for each run on its own"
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
