"""
    Coordinate Noise Module

This module provides functions for modeling the localization coordinate noise
in SMLM, including detection uncertainty calculations based on photon statistics.
"""

# Of the photons of a molecule at (x, y), those the camera detects, in photoelectrons and in the number type of `photons`: all
# of them, or for an sCMOS camera its quantum efficiency times them. `σx` and `σy` are the widths of the molecule's image
_detected(photons, x, y, σx, σy, camera::AbstractCamera) = photons
_detected(photons, x, y, σx, σy, camera::SCMOSCamera) =
    convert(typeof(photons), photons * _image_qe(camera.qe, x, y, σx, σy, camera))

# The quantum efficiency for the image of a molecule, a Gaussian. For a map, the mean over the pixels the image falls on; a pixel
# of NaN, as maps mark dead ones, detects nothing, as in an image
_image_qe(qe::Real, x, y, σx, σy, camera) = qe
function _image_qe(qe::AbstractMatrix, x, y, σx, σy, camera)
    rows, wy = _pixel_weights(camera.pixel_edges_y, y, σy)
    cols, wx = _pixel_weights(camera.pixel_edges_x, x, σx)
    detected = light = 0.0
    for (j, col) in enumerate(cols), (i, row) in enumerate(rows)
        light += wy[i] * wx[j]
        detected += wy[i] * wx[j] * (isnan(qe[row, col]) ? 0.0 : qe[row, col])
    end
    return detected / light
end

# The pixels within 4σ of `x` on one axis, and the share of a Gaussian of width `σ` around `x` that falls on each. A molecule
# beyond the camera's edge counts as on the edge. The width is at least 1 pm, so that σ = 0 is the pixel under `x`
function _pixel_weights(edges, x, σ)
    spot = Normal(clamp(Float64(x), first(edges), last(edges)), max(Float64(σ), 1e-6))
    pixel(u) = clamp(searchsortedlast(edges, u), 1, length(edges) - 1)
    pixels = pixel(mean(spot) - 4std(spot)):pixel(mean(spot) + 4std(spot))
    return pixels, [cdf(spot, edges[k + 1]) - cdf(spot, edges[k]) for k in pixels]
end

"""
    add_coordinate_noise(emitter, σ, detected)

Helper function to add position noise to an emitter with appropriate uncertainty.
Returns new coordinate values and uncertainty values.

For 2D emitters, σ is a scalar.
For 3D emitters, σ is a 3-element vector.
`detected` is the number of photoelectrons the position is estimated from.
"""
function add_coordinate_noise(emitter::Emitter2DFit{T}, σ::AbstractFloat, detected::Real) where {T}
    # Calculate uncertainties based on photon count
    σ_scaled = σ / sqrt(detected)
    
    # Add noise to coordinates
    x_noisy = emitter.x + randn() * σ_scaled
    y_noisy = emitter.y + randn() * σ_scaled
    
    # in the emitter's number type
    return convert.(T, (x_noisy, y_noisy)), convert.(T, (σ_scaled, σ_scaled))
end

function add_coordinate_noise(emitter::Emitter3DFit{T}, σ::Vector{<:AbstractFloat}, detected::Real) where {T}
    # Calculate uncertainties based on photon count
    σ_scaled = σ ./ sqrt(detected)
    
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

The error on each axis is `σ_psf / sqrt(N)`, with `N` the photoelectrons detected: the record's photons times the quantum
efficiency of an `SCMOSCamera` (for a map of it, its mean over the molecule's image). Other cameras detect every photon.
A pixel of NaN in the map detects nothing. A map that does not have the camera's size throws `DimensionMismatch`; photons, a
threshold or a quantum efficiency of NaN throw `ArgumentError`.
Through 0.7.3 `N` was the photons before the camera, so the error was too small by the square root of the quantum efficiency.

# Arguments
- `smld::BasicSMLD`: Input SMLD containing 2D emitters
- `σ_psf::AbstractFloat`: PSF width in microns

# Keyword arguments
- `minphotons::Real=0`: photons a record needs to be localized (to within a relative 1e-9); dimmer records are left out.
  Photons are counted before the camera, as in `emitter.photons`. A record of which nothing is detected is left out too.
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

    return _localize(smld, σ_psf, minphotons, smld.camera)
end

"""
    apply_noise(smld::BasicSMLD, σ_psf::Vector{<:AbstractFloat}; minphotons::Real=0)

Add localization uncertainty to 3D emitter positions based on photon counts.

The error on each axis is its PSF width over `sqrt(N)`, with `N` the photoelectrons detected, as in 2D.

# Arguments
- `smld::BasicSMLD`: Input SMLD containing 3D emitters
- `σ_psf::Vector{<:AbstractFloat}`: PSF widths [σx, σy, σz] in microns

# Keyword arguments
- `minphotons::Real=0`: photons a record needs to be localized (to within a relative 1e-9); dimmer records are left out.
  Photons are counted before the camera, as in `emitter.photons`. A record of which nothing is detected is left out too.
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

    return _localize(smld, σ_psf, minphotons, smld.camera)
end

# The records of at least `minphotons` photons as localizations, in 2D or 3D by the emitters' type. The camera is an argument
# of its own so that its type is known in the loop; the field of an SMLD has an abstract type
function _localize(smld::BasicSMLD, σ_psf, minphotons, camera)
    new_emitters = similar(smld.emitters, 0)
    isnan(minphotons) && throw(ArgumentError("minphotons is NaN"))
    camera isa SCMOSCamera && _check_map_size(camera.qe, :qe, (length(camera.pixel_edges_y) - 1, length(camera.pixel_edges_x) - 1), "the camera")

    for emitter in smld.emitters
        isnan(emitter.photons) && throw(ArgumentError("the photons of an emitter are NaN (track_id $(emitter.track_id), frame $(emitter.frame))"))
        _reaches(emitter.photons, minphotons) || continue
        if emitter.photons <= 0
            error("Emitter photon count must be positive")
        end

        # Without a photoelectron there is no localization
        detected = _detected(emitter.photons, emitter.x, emitter.y, σ_psf[1], σ_psf[min(2, end)], camera)
        isnan(detected) && throw(ArgumentError("the photons detected are NaN: check the camera's qe and the emitter's position (track_id $(emitter.track_id), frame $(emitter.frame))"))
        detected > 0 || continue

        # Add noise to coordinates and get uncertainty values
        coords, uncertainty = add_coordinate_noise(emitter, σ_psf, detected)

        # Create new emitter with noisy positions
        # σ_xy=0.0 is correct for symmetric/axis-aligned PSFs
        push!(new_emitters, typeof(emitter)(
            coords...,                     # Noisy positions
            emitter.photons,               # Photons
            emitter.bg,                    # Background
            uncertainty...,                # Uncertainty estimates (σ_x, σ_y, and σ_z in 3D)
            emitter.σ_photons, emitter.σ_bg;  # Original uncertainties
            σ_xy=zero(eltype(coords)),     # No x-y covariance for symmetric PSF
            frame=emitter.frame,
            dataset=emitter.dataset,
            track_id=emitter.track_id,
            id=emitter.id
        ))
    end

    metadata = copy(smld.metadata)
    metadata["simulation_type"] = "noisy_model"
    metadata["psf_width"] = σ_psf

    return BasicSMLD(
        new_emitters,
        camera,
        smld.n_frames,
        smld.n_datasets,
        metadata
    )
end
