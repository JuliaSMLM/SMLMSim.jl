```@meta
CurrentModule = SMLMSim
```

# Microscope Image Generation

This page explains how to generate realistic microscope images from simulated SMLM data and the available noise options.

## Overview

SMLMSim can convert SMLD objects containing emitter coordinates into realistic microscope image stacks using point spread function (PSF) models. This functionality enables:

- Creating synthetic microscope data for algorithm testing
- Visualizing simulated molecules
- Generating training data for deep learning models
- Testing localization algorithms with realistic inputs

## Basic Image Generation

The primary functions for creating images are:

- `gen_images`: Generate multiple frames (3D stack)
- `gen_image`: Generate a single frame (2D image)

### Creating a Full Image Stack

To generate a complete image stack from an SMLD object:

```julia
using SMLMSim
using MicroscopePSFs

# Create or load an SMLD object
# (This could be from either static or diffusion simulation)
params = StaticSMLMConfig(density=1.0, σ_psf=0.13, nframes=1000, ndatasets=1)  # images show one dataset; the default is 10
camera = IdealCamera(128, 128, 0.1)  # 128×128 pixels, 100nm pixels
pattern = Nmer2D(n=6, d=0.2)  # Hexamer with 200nm diameter
molecule = GenericFluor(1e4, [-50.0 50.0; 1e-2 -1e-2])  # Blinking model

# Run simulation
smld_noisy, info = simulate(params, pattern=pattern, molecule=molecule, camera=camera)

# Create a PSF model (Gaussian with 150nm width)
psf = GaussianPSF(0.15)  # 150nm PSF width

# Generate image stack from emitter data
images, img_info = gen_images(info.smld_model, psf;
    bg=5.0,             # background photons per pixel
    poisson_noise=true  # add realistic photon counting noise
)
```

The resulting `images` is a 3D array with dimensions `[height, width, frames]` that can be used for visualization or algorithm development.

`dataset=1` selects the first dataset; pass another dataset number to render it separately.
`img_info.n_photons_total` counts only emitters in that dataset and the requested frames.
Through 0.7.3 the dataset keyword was ignored and all datasets were rendered together.

Make images from `info.smld_model`, not from the first output, `smld_noisy`. `smld_noisy` holds localizations: their
positions carry a new error in every frame, so a molecule that stands still would jump about in the images, and a fit
of them would look less precise than it is. `gen_images` warns when it is given such data. `info.smld_model` also holds
the frames in which a molecule gives less than `minphotons` photons. They are too dim to be localized, and a camera
still sees their light. Through 0.7.3 they were missing from it. The true position of each localization is in the record of
the same molecule in the same frame:

```julia
key(e) = (e.dataset, e.frame, e.track_id)
true_record = Dict(key(e) => e for e in info.smld_model.emitters)
truth = [true_record[key(e)] for e in smld_noisy.emitters]
```

### Light from beyond the Camera

A static run from a pattern keeps only the molecules on its own camera. In an image on that camera the molecules inside lose light
over the edge, and none comes in from outside, so the outermost pixels are too dark: with 0.1 μm pixels and a Gaussian
PSF 0.13 μm wide, the outermost row has 0.65 of the brightness in the middle, the next one 0.87. To avoid this,
simulate on a larger camera and render onto the one you want with the keyword `camera`:

```julia
camera = IdealCamera(64, 64, 0.1)           # the image: 0 to 6.4 μm
edges = collect(-1.0:0.1:7.4)               # the sample: 1 μm more on every side, the reach of this PSF
_, info = simulate(params; pattern=pattern, molecule=molecule, camera=IdealCamera(edges, edges))
images, img_info = gen_images(info.smld_model, psf; camera=camera)
```

`img_info.n_photons_total` counts the light of every molecule in the frames, that which misses the camera included.

The localizations have the error of the run's camera, not of the image's: for an image on an sCMOS camera, simulate on a larger
`SCMOSCamera` of the same `qe` (a map of it has to cover the larger camera). They and `info.smld_model` then hold molecules that are not in the image. Drop them before counting what an
analysis of the image missed:

```julia
on_image(e) = 0 <= e.x <= 6.4 && 0 <= e.y <= 6.4
truth = filter(e -> e.dataset == 1 && on_image(e), info.smld_model.emitters)   # the dataset in the images, here the only one
```

In a diffusion run the box is the sample, and a camera inside it is already lit from outside.

### Creating a Single Frame

To generate an image for a specific frame:

```julia
# Generate image for frame 10
frame_image, frame_info = gen_image(info.smld_model, psf, 10;
    bg=5.0,
    poisson_noise=true
)
```

## Function Parameters

The `gen_images` function has the following signature:

```text
gen_images(smld::SMLD, psf::AbstractPSF; kwargs...) -> (Array{T, 3}, info) where T<:Real
```

### Required Parameters

- `smld::SMLD`: the molecules, at the positions their light comes from: `info.smld_model` of a static run, or the
  output of a diffusion run
- `psf::AbstractPSF`: Point spread function model from MicroscopePSFs.jl

### Optional Keyword Arguments

```julia
# Complete example with all available options
images, img_info = gen_images(info.smld_model, psf;
    dataset=1,                     # Dataset number to use from SMLD
    frames=nothing,                # Specific frames to generate (default: all frames)
    camera=nothing,                # Camera to render onto (default: the SMLD's own)
    support=Inf,                   # PSF support region in μm (Inf, scalar, or tuple)
    sampling=nothing,              # Points per pixel axis for PSF integration (default: MicroscopePSFs' own)
    threaded=true,                 # Enable multithreading for faster computation
    bg=0.0,                        # Background signal level (photons per pixel)
    poisson_noise=false,           # Apply Poisson noise only (simple shot noise)
    camera_noise=false,            # Apply full camera noise model (requires SCMOSCamera)
    line_noise=nothing             # Noise shared by each camera line, a LineNoise (requires camera_noise=true)
)
```

## Noise Options

Realistic microscope images include various noise sources. SMLMSim supports the following options:

### Photon Shot Noise

Photon shot noise follows a Poisson distribution and is the most fundamental noise source in fluorescence microscopy:

```julia
# Enable Poisson noise (default: false)
images, img_info = gen_images(info.smld_model, psf, poisson_noise=true)
```

When enabled, each pixel's intensity is drawn from a Poisson distribution with λ equal to the expected photon count.

### Background Signal

Background noise can be added as a constant offset to all pixels:

```julia
# Add background signal (photons per pixel)
images, img_info = gen_images(info.smld_model, psf, bg=10.0)
```

When combined with Poisson noise, the background is included in the Poisson sampling process for a realistic noise model.

### sCMOS Camera Noise

For realistic camera noise modeling, SMLMSim supports sCMOS cameras with per-pixel calibration parameters. This applies the full detection chain from photons to ADU (analog-to-digital units):

```julia
using SMLMSim
using MicroscopePSFs

# Create an sCMOS camera with realistic parameters
# Parameters: width, height, pixel_size (μm), readnoise (e⁻ RMS)
camera_scmos = SCMOSCamera(128, 128, 0.1, 1.6)  # 1.6 e⁻ RMS read noise

# Run simulation with sCMOS camera
params = StaticSMLMConfig(density=1.0, σ_psf=0.13)
smld_noisy, info = simulate(
    params,
    pattern=Nmer2D(n=8, d=0.1),
    camera=camera_scmos
)

# Generate images with full sCMOS noise model
psf = GaussianPSF(0.15)
images, img_info = gen_images(info.smld_model, psf, bg=10.0, camera_noise=true)
```

The sCMOS noise model applies these transformations in order:

1. **Quantum Efficiency (QE)**: Converts photons to photoelectrons (typically 70-95%)
2. **Poisson Noise**: Shot noise on the photoelectron count
3. **Read Noise**: Gaussian noise per pixel (amplifier/ADC noise)
4. **Gain**: Converts electrons to ADU (e.g., 0.5 e⁻/ADU)
5. **Offset**: Adds dark level baseline (e.g., 100 ADU)

When `camera_noise=true` on an `SCMOSCamera`, `poisson_noise=true` is skipped because the
camera model already draws shot noise. Through 0.7.3 setting both flags applied shot noise
twice. For an `IdealCamera`, `poisson_noise` still controls shot noise.

#### Advanced sCMOS Configuration

You can specify all calibration parameters explicitly:

```julia
camera_scmos = SCMOSCamera(
    128, 128, 0.1, 1.6;   # 1.6 e⁻ RMS read noise (positional)
    offset=100.0,      # 100 ADU dark level
    gain=0.5,          # 0.5 e⁻/ADU conversion
    qe=0.95            # 95% quantum efficiency
)
```

Each parameter can be either:
- A scalar value (uniform across all pixels)
- A matrix (spatially varying, per-pixel calibration)

The parameters may be of different number types, for example a Float64 pixel size with a
Float32 read-noise map loaded from a calibration file: the camera holds them in the type
they promote to. SMLMData 0.7.2 is the first release that does this, and the lowest that
SMLMSim supports.

#### IdealCamera vs SCMOSCamera

```julia
# IdealCamera: Use with poisson_noise for simple shot noise
camera_ideal = IdealCamera(128, 128, 0.1)
images_ideal, img_info_ideal = gen_images(info.smld_model, psf; camera=camera_ideal, bg=10.0, poisson_noise=true)

# SCMOSCamera: Use with camera_noise for realistic noise
camera_scmos = SCMOSCamera(128, 128, 0.1, 1.6)
images_scmos, img_info_scmos = gen_images(info.smld_model, psf; camera=camera_scmos, bg=10.0, camera_noise=true)
```

!!! warning "Camera Type Compatibility"
    The `camera_noise=true` parameter only works with `SCMOSCamera`. Using it with `IdealCamera` will show a warning and be ignored. For `IdealCamera`, use `poisson_noise=true` instead.

#### Spatially-Varying Calibration Maps

Real sCMOS sensors have per-pixel variation in offset, gain, and readnoise. You can model this with calibration maps:

```julia
using SMLMSim
using MicroscopePSFs

# Create per-pixel calibration maps (128×128 sensor)
n_pixels = 128

# Readnoise: mean 1.6 e⁻ with ±0.3 e⁻ variation
readnoise_map = 1.6 .+ 0.3 .* randn(n_pixels, n_pixels)
readnoise_map = max.(readnoise_map, 0.5)  # Ensure positive values

# Offset: mean 100 ADU with ±5 ADU variation plus gradient
offset_map = zeros(n_pixels, n_pixels)
for i in 1:n_pixels, j in 1:n_pixels
    gradient = 10.0 * (i / n_pixels)  # Vertical gradient
    noise = 5.0 * randn()
    offset_map[i, j] = 100.0 + gradient + noise
end

# Gain: mostly uniform with slight pattern
gain_map = 0.5 .+ 0.05 .* sin.(2π .* (1:n_pixels) ./ 20) * cos.(2π .* (1:n_pixels)' ./ 20)

# Create sCMOS camera with spatially-varying calibration
pixel_size = 0.1  # 100 nm
camera_scmos = SCMOSCamera(
    collect(0:pixel_size:(n_pixels*pixel_size)),
    collect(0:pixel_size:(n_pixels*pixel_size)),
    offset_map,
    gain_map,
    readnoise_map,
    0.95  # Uniform quantum efficiency (could also be a matrix)
)

# Simulate on this camera, whose quantum efficiency sets the error of the localizations
params = StaticSMLMConfig(density=1.0, σ_psf=0.13, nframes=100, ndatasets=1)
smld_noisy, info = simulate(params; camera=camera_scmos)

# Generate images with realistic spatial artifacts (offset gradient, readnoise stripes, etc.)
images, img_info = gen_images(info.smld_model, psf; bg=10.0, camera_noise=true)
```

This creates realistic spatial artifacts visible in the images, including:
- **Offset gradients**: Fixed pattern across sensor
- **Readnoise variation**: Some pixels noisier than others
- **Gain non-uniformity**: Affects signal scaling

`scmos_noise` on an image of your own needs one of the size of the maps. For a part of the sensor, give a camera with that part of
its maps; an image of another size is an error.

A dead pixel is marked in a map by a `qe` or a `gain` of 0 or `NaN`, or by an `offset` or a `readnoise` that is not finite. With that
`qe` it detects nothing and still has read noise; with that `gain` it reads its offset alone; with that `offset` or `readnoise` it
reads 0.

For demonstration of extreme artifacts, see `dev/scmos_quick_demo.jl` in the repository.

#### Noise Shared by a Line of Pixels

Some cameras add to each line of pixels an offset that all its pixels share and that is new in every frame. It is
hard to see in single pixels, but it does not average out over the image of a molecule the way independent noise
does. `LineNoise` adds it to the sCMOS model. It is off unless you give it:

```julia
noise = LineNoise(
    sd=0.5,              # standard deviation of the offset at one pixel, in electrons
    corr_length=100.0,   # pixels along the line over which its covariance falls to 1/e (default Inf: constant)
    neighbor=0.2,        # correlation between lines next to each other (default 0)
    dims=2               # lines run along x, the rows of the image (default); 1: along y
)
images, img_info = gen_images(info.smld_model, psf; bg=10.0, camera_noise=true, line_noise=noise)
```

The offset is Gaussian. Two pixels ``d`` apart on one line have the covariance ``\mathrm{sd}^2 e^{-d/L}``, with ``L`` the
`corr_length`; on lines next to each other it is `neighbor` times that, and on lines further apart zero. The numbers
above are only an example: measure your camera's in dark frames, as the help of [`LineNoise`](@ref) describes.

How much it matters: take a molecule whose image is a Gaussian of width ``\sigma`` pixels, in the dark, where a pixel has read
noise ``r`` of its own, and fit its photon count alone, with the position known and no background. With a long `corr_length`
and `neighbor=0`, the variance of the count is ``1 + 2\sqrt{\pi}\,\sigma\,\mathrm{sd}^2 / r^2`` times what the read noise alone gives.
For ``\sigma = 1.5`` pixels, ``r = 1`` and ``\mathrm{sd} = 0.5`` electrons that is 2.3, though the variance of a single pixel grows by
only 25%. A fit that also finds the background takes up part of the offset, so there the factor is smaller.

### PSF Support Region

The PSF support region controls how much of the PSF is calculated for each emitter, affecting both accuracy and performance. This parameter is specified in microns (μm):

```julia
# Define a small support region (faster but may truncate PSF wings)
images, img_info = gen_images(info.smld_model, psf, support=3.0)  # 3.0 μm to each side of each emitter

# Compute only one region of the image, the same for all emitters; no light of theirs falls outside it
images, img_info = gen_images(info.smld_model, psf, support=(2.0, 6.0, 1.0, 4.0))  # (xmin, xmax, ymin, ymax) in μm

# Use infinite support (most accurate but slowest)
images, img_info = gen_images(info.smld_model, psf, support=Inf)
```

A smaller region is faster and drops the light beyond it. How much depends on the PSF, because the light of a real
objective falls off much more slowly than a Gaussian. The share of the light kept:

| `support` | 0.5 μm | 1 μm | 2 μm | 3 μm |
|:--|--:|--:|--:|--:|
| `GaussianPSF(0.13)` | 100% | 100% | 100% | 100% |
| `AiryPSF(1.4, 0.67)` | 91% | 96% | 98% | 99% |

## Images over Wavelength

`gen_spectral_images` renders a sample of several fluorophore species into a cube of expected
photons over camera pixels and wavelength bins, `cube[y, x, bin, frame]`. Each data set is paired
with its fluorophore, whose emission spectrum divides the photons over wavelength. See [Emission Spectra](@ref).

```julia
cube, info = gen_spectral_images(psf, smld_green => green_dye, smld_red => red_dye;
                                 wavelength_edges=range(0.48, 0.75; length=28))
```

## Working with Image Stacks

The generated images can be visualized using various Julia plotting libraries:

```julia
using CairoMakie  # or GLMakie, etc.

# Display a single frame
fig = Figure()
ax = Axis(fig[1, 1], yreversed=true)
heatmap!(ax, images[:, :, 10]', colormap = :inferno)
display(fig)

# Create and save a movie from all frames
fig = Figure()
ax = Axis(fig[1, 1], yreversed=true)

# record will clear and redraw each frame for you
record(fig, "smlm_simulation.mp4", 1:size(images, 3); framerate = 10) do i
    heatmap!(ax, images[:, :, i]', colormap = :inferno)
end
```

