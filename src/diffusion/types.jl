# The types of the diffusion simulation: the emitters (2D and 3D, under `AbstractDiffusingEmitter`,
# an `SMLMData.AbstractEmitter`), with `restamp`, and `DiffusionState`, where a run ended.

"""
    AbstractDiffusingEmitter <: AbstractEmitter

Abstract type for all diffusing emitters to enable dispatch-based operations.
This provides a common parent for 2D and 3D diffusing emitters.
"""
abstract type AbstractDiffusingEmitter <: AbstractEmitter end

"""
    DiffusingEmitter2D{T<:AbstractFloat} <: AbstractDiffusingEmitter

A 2D emitter type for diffusion simulations that contains both spatial
and temporal information, plus molecular state information.

# Fields
- `x::T`: x-coordinate in microns
- `y::T`: y-coordinate in microns
- `photons::T`: photons in this record (γ·dt for diffusion records)
- `timestamp::T`: actual simulation time in seconds
- `frame::Int`: camera frame number based on framerate and exposure
- `dataset::Int`: dataset identifier
- `track_id::Int`: unique molecule identifier 
- `state::Symbol`: molecular state (:monomer, :dimer, or :bound to the lines of a [`Landscape`](@ref))
- `partner_id::Union{Int,Nothing}`: ID of linked molecule (for dimers), or nothing for monomers
"""
struct DiffusingEmitter2D{T<:AbstractFloat} <: AbstractDiffusingEmitter
    # Core spatial and intensity properties required by integrate_pixels
    x::T
    y::T
    photons::T
    
    # Temporal properties
    timestamp::T  # Actual simulation time in seconds
    frame::Int    # Frame number based on camera integration
    
    # Bookkeeping properties
    dataset::Int
    track_id::Int  # Changed from id to track_id to be consistent with other emitters
    
    # Diffusion-specific properties
    state::Symbol              # :monomer or :dimer
    partner_id::Union{Int,Nothing}   # ID of linked molecule (for dimers)
end

"""
    DiffusingEmitter3D{T<:AbstractFloat} <: AbstractDiffusingEmitter

A 3D emitter type for diffusion simulations that contains both spatial
and temporal information, plus molecular state information.

# Fields
- `x::T`: x-coordinate in microns
- `y::T`: y-coordinate in microns
- `z::T`: z-coordinate in microns
- `photons::T`: photons in this record (γ·dt for diffusion records)
- `timestamp::T`: actual simulation time in seconds
- `frame::Int`: camera frame number based on framerate and exposure
- `dataset::Int`: dataset identifier
- `track_id::Int`: unique molecule identifier
- `state::Symbol`: molecular state (:monomer or :dimer)
- `partner_id::Union{Int,Nothing}`: ID of linked molecule (for dimers), or nothing for monomers
"""
struct DiffusingEmitter3D{T<:AbstractFloat} <: AbstractDiffusingEmitter
    # Core spatial and intensity properties
    x::T
    y::T
    z::T
    photons::T
    
    # Same temporal and diffusion properties
    timestamp::T
    frame::Int
    dataset::Int
    track_id::Int  # Changed from id to track_id to be consistent with other emitters
    state::Symbol
    partner_id::Union{Int,Nothing}
end

# Display methods
function Base.show(io::IO, e::DiffusingEmitter2D{T}) where T
    print(io, "DiffusingEmitter2D{$T}($(e.x), $(e.y) μm, t=$(e.timestamp)s, frame=$(e.frame), $(e.state))")
end

function Base.show(io::IO, ::MIME"text/plain", e::DiffusingEmitter2D{T}) where T
    link_str = isnothing(e.partner_id) ? "unlinked" : "linked to $(e.partner_id)"
    
    println(io, "DiffusingEmitter2D{$T}:")
    println(io, "  Position: ($(e.x), $(e.y)) μm")
    println(io, "  Photons: $(e.photons)")
    println(io, "  Time: $(e.timestamp) s, frame: $(e.frame)")
    println(io, "  State: $(e.state)")
    println(io, "  ID: $(e.track_id)")
    print(io, "  Link: $link_str")
end

function Base.show(io::IO, e::DiffusingEmitter3D{T}) where T
    print(io, "DiffusingEmitter3D{$T}($(e.x), $(e.y), $(e.z) μm, t=$(e.timestamp)s, frame=$(e.frame), $(e.state))")
end

function Base.show(io::IO, ::MIME"text/plain", e::DiffusingEmitter3D{T}) where T
    link_str = isnothing(e.partner_id) ? "unlinked" : "linked to $(e.partner_id)"
    
    println(io, "DiffusingEmitter3D{$T}:")
    println(io, "  Position: ($(e.x), $(e.y), $(e.z)) μm")
    println(io, "  Photons: $(e.photons)")
    println(io, "  Time: $(e.timestamp) s, frame: $(e.frame)")
    println(io, "  State: $(e.state)")
    println(io, "  ID: $(e.track_id)")
    print(io, "  Link: $link_str")
end

# Add copy and deepcopy methods for diffusing emitter types
"""
    Base.copy(e::DiffusingEmitter2D)

Create a copy of a 2D diffusing emitter.
"""
function Base.copy(e::DiffusingEmitter2D{T}) where T <: AbstractFloat
    DiffusingEmitter2D{T}(
        e.x, e.y,           # Position
        e.photons,          # Photons
        e.timestamp,        # Timestamp
        e.frame,            # Frame
        e.dataset,          # Dataset
        e.track_id,         # ID (now track_id)
        e.state,            # State
        e.partner_id        # Partner ID
    )
end

"""
    Base.copy(e::DiffusingEmitter3D)

Create a copy of a 3D diffusing emitter.
"""
function Base.copy(e::DiffusingEmitter3D{T}) where T <: AbstractFloat
    DiffusingEmitter3D{T}(
        e.x, e.y, e.z,      # Position
        e.photons,          # Photons
        e.timestamp,        # Timestamp
        e.frame,            # Frame
        e.dataset,          # Dataset
        e.track_id,         # ID (now track_id)
        e.state,            # State
        e.partner_id        # Partner ID
    )
end

# Add deepcopy methods (for immutable structs, copy and deepcopy can be the same)
Base.deepcopy(e::DiffusingEmitter2D) = copy(e)
Base.deepcopy(e::DiffusingEmitter3D) = copy(e)

"""
    DiffusionState{E<:AbstractDiffusingEmitter}

Where a diffusion run ended: what `simulate` needs to continue it exactly. A diffusion
`simulate` returns it as `info.end_state`; pass it back as `starting_conditions`:

```julia
smld, info = simulate(params)
smld2, info2 = simulate(params; starting_conditions=info.end_state)
```

The continued run is the same process as one run that never stopped: with the same random
stream, a run of 2n frames gives the same records as n frames continued for n more, except
that each returned run numbers its frames from 1 and its times from 0. Frame f and time t of
the continuation are frame n + f and time t_end + t of the uninterrupted run, where n and
t_end are the frame number and timestamp every emitter of the state carries. The output
records `smld` can be filtered, edited or joined without changing the state.

# Fields
- `emitters::Vector{E}`: one emitter per molecule where the run ended, at time `t_end` (the
  start of the frame after the last), each with `timestamp = t_end` and the last frame's
  number; bound partners point at each other
- `monomer_D::Dict{Int,Float64}`: each molecule's own monomer diffusion coefficient (μm²/s),
  drawn once from `monomer_mobility`. A run without a mixture saves none: its molecules move
  at `diff_monomer`, and a continuation gives them what it gives a new molecule (its
  `diff_monomer`, or a draw from its `monomer_mobility`)
- `monomer_class::Dict{Int,Int}`: the population each of those D was drawn from, an index
  into the `monomer_mobility` of the run that drew it
- `dt::Float64`: the step (s) at which each emitter's `photons` per record was set; a
  continuation at another `dt` scales photons per record by the ratio of the steps, so each
  molecule keeps its emission rate

The constructor throws `ArgumentError` unless `dt` is finite and positive, each molecule
appears once, every D is finite and non-negative, and every class has a D. `simulate` builds
the state from fresh copies at the end of a run and shares them with nothing. A run with no
molecules returns an empty state, which continues as a run with no molecules. Two states are
`==` when their fields are.
"""
struct DiffusionState{E<:AbstractDiffusingEmitter}
    emitters::Vector{E}
    monomer_D::Dict{Int,Float64}
    monomer_class::Dict{Int,Int}
    dt::Float64
    function DiffusionState{E}(emitters::Vector{E}, monomer_D::Dict{Int,Float64},
                               monomer_class::Dict{Int,Int},
                               dt::Float64) where {E<:AbstractDiffusingEmitter}
        _check_state(emitters, monomer_D, monomer_class, dt)
        return new{E}(emitters, monomer_D, monomer_class, dt)
    end
end

DiffusionState(emitters::Vector{E}, monomer_D::AbstractDict, monomer_class::AbstractDict,
               dt::Real) where {E<:AbstractDiffusingEmitter} =
    DiffusionState{E}(emitters, convert(Dict{Int,Float64}, monomer_D),
                      convert(Dict{Int,Int}, monomer_class), Float64(dt))

# The invariants of a DiffusionState, checked when one is built and again when a run starts
# from one (its vectors and dictionaries can be edited after). Internal.
function _check_state(emitters, monomer_D, monomer_class, dt)
    isfinite(dt) && dt > 0 ||
        throw(ArgumentError("DiffusionState: dt must be finite and > 0 (s), got $dt"))
    allunique(e.track_id for e in emitters) ||
        throw(ArgumentError("DiffusionState: one emitter per molecule; a track_id repeats"))
    all(D -> isfinite(D) && D >= 0, values(monomer_D)) ||
        throw(ArgumentError("DiffusionState: each monomer_D must be finite, >= 0 (μm²/s)"))
    issubset(keys(monomer_class), keys(monomer_D)) ||
        throw(ArgumentError("DiffusionState: a monomer_class entry has no monomer_D entry"))
    return nothing
end

Base.:(==)(a::DiffusionState, b::DiffusionState) =
    a.emitters == b.emitters && a.monomer_D == b.monomer_D &&
    a.monomer_class == b.monomer_class && a.dt == b.dt
Base.hash(s::DiffusionState, h::UInt) =
    hash(s.dt, hash(s.monomer_class,
                    hash(s.monomer_D, hash(s.emitters, hash(:DiffusionState, h)))))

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
