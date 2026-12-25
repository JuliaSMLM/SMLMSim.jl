```@meta
CurrentModule = SMLMSim
```

# Localization Uncertainty

This page explains how localization uncertainty is implemented in SMLMSim and how to customize it for realistic SMLM simulations.

## Overview

In SMLM, localization uncertainty arises from:

1. **Photon statistics**: Finite photon counts lead to statistical errors in position estimation
2. **Background noise**: Reduces precision in determining the true position
3. **Pixelation**: Camera pixel size impacts the precision of measurements
4. **PSF model mismatch**: Differences between actual and fitted PSF models

SMLMSim primarily models the photon statistics component, which is typically the dominant source of uncertainty in SMLM.

## Theoretical Basis

The fundamental limit of localization precision is given by the Cramér-Rao Lower Bound (CRLB). For a Gaussian PSF without background, the uncertainty in each dimension can be approximated as:

$$\sigma_{\text{loc}} \approx \frac{\sigma_{\text{PSF}}}{\sqrt{N}}$$

Where:
- $\sigma_{\text{PSF}}$ is the width of the point spread function
- $N$ is the number of photons detected from the emitter, in photoelectrons

An `IdealCamera` detects every photon. An `SCMOSCamera` detects the share that its quantum efficiency `qe` gives, so $N$ is
`qe` times the emitter's photons: with `qe = 0.72` the error is 18% larger than with every photon detected. For a map of `qe`, one
value for each pixel, SMLMSim takes the mean over the molecule's image. An emitter's `photons` are always counted before the camera.

This formula captures the key insight that localization precision improves with:
- More photons (higher signal)
- Smaller PSF width

Background light, read noise and pixels of finite size make the real precision worse than this. With a Gaussian PSF
0.13 μm wide, 0.1 μm pixels, 200 photons and 5 background photons per pixel the formula is too good by a factor of
about 1.65. The formula also takes a molecule's whole image to be on the camera, and a quantum efficiency that is nearly the
same across it: a molecule at the edge loses light, and its real error is larger. To include all of this, make images and
fit them.

## Implementing Uncertainty in SMLMSim

SMLMSim applies localization uncertainty using the `apply_noise()` function, which adds position errors based on photon counts:

```julia
# Apply localization uncertainty to model with kinetic blinking
smld_noisy = apply_noise(smld_model, 0.13; minphotons=50)  # 0.13μm = 130nm PSF width
```

For 3D simulations, you specify the PSF width in each dimension:

```julia
# Apply 3D localization uncertainty
smld_noisy_3d = apply_noise(smld_model_3d, [0.13, 0.13, 0.39]; minphotons=50)  # [σx, σy, σz] in μm
```

`minphotons` leaves out the records too dim to localize, by their photons before the camera. Give it with `info.smld_model` of a static run, which holds frames
of any brightness.

Note that the axial (z) uncertainty is typically 2-3× larger than the lateral (x,y) uncertainty.

## Uncertainty in Static Simulations

The `StaticSMLMConfig` includes a parameter `σ_psf` that controls the PSF width used for uncertainty calculations:

```julia
# Create simulation parameters with specific PSF width
params = StaticSMLMConfig(
    σ_psf=0.15,  # 150nm PSF width
    density=1.0, # 1 pattern per μm²
    nframes=1000
)

# Run simulation
smld_noisy, info = simulate(params)
```

The first returned object (`smld_noisy`) contains emitters with:
- Position noise added according to the PSF width and photon counts
- Uncertainty fields (`σ_x`, `σ_y`, and for 3D `σ_z`) populated with the theoretical uncertainty values

## Accessing Uncertainty Values

You can access the uncertainty values for each emitter:

```julia
# Get position uncertainties for all emitters
σ_x_values = [e.σ_x for e in smld_noisy.emitters]
σ_y_values = [e.σ_y for e in smld_noisy.emitters]

# For 3D data (a simulation with ndims=3; 2D emitters have no σ_z)
if hasfield(eltype(smld_noisy.emitters), :σ_z)
    σ_z_values = [e.σ_z for e in smld_noisy.emitters]
end

# Plot relationship between photons and uncertainty
using CairoMakie
photons = [e.photons for e in smld_noisy.emitters]
fig = Figure(size=(600, 400))
ax = Axis(fig[1, 1], 
    xlabel="Photons", ylabel="σx (μm)",
    xscale=log10, yscale=log10,
    title="Localization Uncertainty")
scatter!(ax, photons, σ_x_values)
fig
```

## Customizing Uncertainty Models

### PSF Width

The PSF width is the most important parameter affecting localization uncertainty:

```julia
# Simulation with wider PSF (150nm)
smld_wide_psf, info_wide = simulate(StaticSMLMConfig(σ_psf=0.15))

# Simulation with narrower PSF (100nm)
smld_narrow_psf, info_narrow = simulate(StaticSMLMConfig(σ_psf=0.10))
```

Realistic PSF widths depend on:
- Wavelength (λ)
- Numerical aperture (NA)
- Optical aberrations

For visible light microscopy, typical values range from 100-250nm.

### Photon Counts

The number of photons is controlled by:

1. **Fluorophore emission rate**: Set in the molecule model
2. **Exposure time**: Determined by the framerate
3. **Detection threshold**: Set with minphotons; it decides which frames give a localization, not which light
   reaches an image

```julia
using SMLMSim

# Define bright and dim fluorophores
# Note: q matrices already had correct diagonal elements, just removed γ=
bright_fluor = GenericFluor(5e4, [-5.0 5.0; 1.0 -1.0])
dim_fluor = GenericFluor(5e3, [-5.0 5.0; 1.0 -1.0])

# Bright emitters with lower uncertainty
smld_bright, info_bright = simulate(StaticSMLMConfig(); molecule=bright_fluor)

# Dim emitters with higher uncertainty
smld_dim, info_dim = simulate(StaticSMLMConfig(); molecule=dim_fluor)
```

