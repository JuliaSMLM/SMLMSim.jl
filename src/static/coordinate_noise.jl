"""
    Coordinate Noise Module

This module provides functions for modeling the localization coordinate noise
in SMLM, including detection uncertainty calculations based on photon statistics.
"""

"""
    add_coordinate_noise(emitter, σ)

Helper function to add position noise to an emitter with appropriate uncertainty.
Returns new coordinate values and uncertainty values.

For 2D emitters, σ is a scalar.
For 3D emitters, σ is a 3-element vector.
"""
function add_coordinate_noise(emitter::Emitter2DFit{T}, σ::AbstractFloat) where {T}
    # Calculate uncertainties based on photon count
    σ_scaled = σ / sqrt(emitter.photons)
    
    # Add noise to coordinates
    x_noisy = emitter.x + randn() * σ_scaled
    y_noisy = emitter.y + randn() * σ_scaled
    
    # in the emitter's number type
    return convert.(T, (x_noisy, y_noisy)), convert.(T, (σ_scaled, σ_scaled))
end

function add_coordinate_noise(emitter::Emitter3DFit{T}, σ::Vector{<:AbstractFloat}) where {T}
    # Calculate uncertainties based on photon count
    σ_scaled = σ ./ sqrt(emitter.photons)
    
    # Add noise to coordinates
    x_noisy = emitter.x + randn() * σ_scaled[1]
    y_noisy = emitter.y + randn() * σ_scaled[2]
    z_noisy = emitter.z + randn() * σ_scaled[3]
    
    # in the emitter's number type
    return convert.(T, (x_noisy, y_noisy, z_noisy)), convert.(T, (σ_scaled[1], σ_scaled[2], σ_scaled[3]))
end

"""
    apply_noise(smld::BasicSMLD, σ_psf::AbstractFloat; minphotons::Real=0)

Add localization uncertainty to 2D emitter positions based on photon counts.

# Arguments
- `smld::BasicSMLD`: Input SMLD containing 2D emitters
- `σ_psf::AbstractFloat`: PSF width in microns

# Keyword arguments
- `minphotons::Real=0`: photons a record needs to be localized (to within a relative 1e-9); dimmer records are left out.
  `info.smld_model` of static `simulate` holds frames of any brightness, so give the threshold with it: a frame
  of a few photons otherwise becomes a localization with an error of a micron

# Returns
- `BasicSMLD`: New SMLD with noisy positions and updated uncertainties

# Note
For symmetric (axis-aligned) PSFs, σ_xy covariance is set to 0.0. This is the
physically correct value, not a placeholder. Rotated/tilted PSFs would require
additional parameters to compute non-zero covariance.

# Example
```julia
# Then add localization noise with specific PSF width
smld_noisy = apply_noise(smld_model, 0.13; minphotons=50)  # 130nm PSF width
```
"""
function apply_noise(smld::BasicSMLD, σ_psf::AbstractFloat; minphotons::Real=0)
    # Check if this is a 2D SMLD
    emitter_type = eltype(smld.emitters)
    if !(emitter_type <: Emitter2DFit)
        error("Cannot apply scalar σ_psf to non-2D emitter type: $(emitter_type)")
    end

    emitters = filter(e -> _reaches(e.photons, minphotons), smld.emitters)
    new_emitters = similar(emitters)

    for (i, emitter) in enumerate(emitters)
        if emitter.photons <= 0
            error("Emitter photon count must be positive")
        end

        # Add noise to coordinates and get uncertainty values
        coords, uncertainty = add_coordinate_noise(emitter, σ_psf)

        # Create new emitter with noisy positions
        # σ_xy=0.0 is correct for symmetric/axis-aligned PSFs
        new_emitters[i] = typeof(emitter)(
            coords...,                     # Noisy positions
            emitter.photons,               # Photons
            emitter.bg,                    # Background
            uncertainty...,                # Uncertainty estimates (σ_x, σ_y)
            emitter.σ_photons, emitter.σ_bg;  # Original uncertainties
            σ_xy=zero(eltype(coords)),     # No x-y covariance for symmetric PSF
            frame=emitter.frame,
            dataset=emitter.dataset,
            track_id=emitter.track_id,
            id=emitter.id
        )
    end

    metadata = copy(smld.metadata)
    metadata["simulation_type"] = "noisy_model"
    metadata["psf_width"] = σ_psf

    return BasicSMLD(
        new_emitters,
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        metadata
    )
end

"""
    apply_noise(smld::BasicSMLD, σ_psf::Vector{<:AbstractFloat}; minphotons::Real=0)

Add localization uncertainty to 3D emitter positions based on photon counts.

# Arguments
- `smld::BasicSMLD`: Input SMLD containing 3D emitters
- `σ_psf::Vector{<:AbstractFloat}`: PSF widths [σx, σy, σz] in microns

# Keyword arguments
- `minphotons::Real=0`: photons a record needs to be localized (to within a relative 1e-9); dimmer records are left out.
  `info.smld_model` of static `simulate` holds frames of any brightness, so give the threshold with it: a frame
  of a few photons otherwise becomes a localization with an error of a micron

# Returns
- `BasicSMLD`: New SMLD with noisy positions and updated uncertainties

# Note
For symmetric (axis-aligned) PSFs, σ_xy covariance is set to 0.0. This is the
physically correct value, not a placeholder. Rotated/tilted PSFs would require
additional parameters to compute non-zero covariance.

# Example
```julia
# smld_model: a 3D SMLD, e.g. info.smld_model from simulate(StaticSMLMConfig(ndims=3))
# Add localization noise with specific PSF widths
σ_psf = [0.13, 0.13, 0.39]  # 130nm lateral, 390nm axial
smld_noisy = apply_noise(smld_model, σ_psf; minphotons=50)
```
"""
function apply_noise(smld::BasicSMLD, σ_psf::Vector{<:AbstractFloat}; minphotons::Real=0)
    # Check if this is a 3D SMLD
    emitter_type = eltype(smld.emitters)
    if !(emitter_type <: Emitter3DFit)
        error("Cannot apply vector σ_psf to non-3D emitter type: $(emitter_type)")
    end

    if length(σ_psf) != 3
        error("3D emitter type requires vector of 3 σ_psf values [σx, σy, σz]")
    end

    emitters = filter(e -> _reaches(e.photons, minphotons), smld.emitters)
    new_emitters = similar(emitters)

    for (i, emitter) in enumerate(emitters)
        if emitter.photons <= 0
            error("Emitter photon count must be positive")
        end

        # Add noise to coordinates and get uncertainty values
        coords, uncertainty = add_coordinate_noise(emitter, σ_psf)

        # Create new emitter with noisy positions
        # σ_xy=0.0 is correct for symmetric/axis-aligned PSFs
        new_emitters[i] = typeof(emitter)(
            coords...,                     # Noisy positions
            emitter.photons,               # Photons
            emitter.bg,                    # Background
            uncertainty...,                # Uncertainty estimates (σ_x, σ_y, σ_z)
            emitter.σ_photons, emitter.σ_bg;  # Original uncertainties
            σ_xy=zero(eltype(coords)),     # No x-y covariance for symmetric PSF
            frame=emitter.frame,
            dataset=emitter.dataset,
            track_id=emitter.track_id,
            id=emitter.id
        )
    end

    metadata = copy(smld.metadata)
    metadata["simulation_type"] = "noisy_model"
    metadata["psf_width"] = σ_psf

    return BasicSMLD(
        new_emitters,
        smld.camera,
        smld.n_frames,
        smld.n_datasets,
        metadata
    )
end
