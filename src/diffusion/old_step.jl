# Functions the simulation used through 0.7.3 and no longer calls. They appeared on the API page of earlier releases, so they
# stay through 0.7 and are removed in 0.8.0.

"""
    can_dimerize(e1::AbstractDiffusingEmitter, e2::AbstractDiffusingEmitter, r_react::Float64, period=nothing)

No longer used by `simulate`; removed in 0.8.0.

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

No longer used by `simulate`; removed in 0.8.0.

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

No longer used by `simulate`; removed in 0.8.0.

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

No longer used by `simulate`; removed in 0.8.0.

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

"""
    diffuse(e::DiffusingEmitter2D, diff_coef::Float64, dt::Float64)

No longer used by `simulate`; removed in 0.8.0.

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

No longer used by `simulate`; removed in 0.8.0.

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

"""
    apply_boundary(e::AbstractDiffusingEmitter, box_size::Float64, boundary::String)

No longer used by `simulate`; removed in 0.8.0.

Throws an error: an emitter type without its own method has no boundary rule. Define
`apply_boundary` for a new emitter type.
"""
function apply_boundary(e::AbstractDiffusingEmitter, box_size::Float64, boundary::String)
    error("No boundary method implemented for $(typeof(e))")
end

"""
    apply_boundary(e::DiffusingEmitter2D, box_size::Float64, boundary::String)

No longer used by `simulate`; removed in 0.8.0.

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

No longer used by `simulate`; removed in 0.8.0.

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
