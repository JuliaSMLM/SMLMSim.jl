"""
    CameraImages

Module for generating simulated camera images from SMLM data.

This module provides functions to:
1. Generate ideal camera images by integrating emitter photons over a PSF (`gen_images`, `gen_image`).
2. Add camera noise: Poisson shot noise, and the sCMOS model of quantum efficiency, shot noise, gain,
   offset and read noise per pixel, with an optional offset shared by each line of pixels (`poisson_noise`,
   `scmos_noise`, `LineNoise`).
3. Generate spectral image cubes, one image per wavelength band per frame, from samples with emission
   spectra (`gen_spectral_images`).

# Usage
```julia
using SMLMSim.CameraImages
```
"""
module CameraImages

# All module imports should be at the top
using SMLMData
using SMLMData: AbstractCamera, IdealCamera, SCMOSCamera, SMLD, AbstractEmitter
using MicroscopePSFs
using Distributions  # Required for Poisson noise functions

# Import ImageInfo from parent module
import ..ImageInfo
import ..SpectralImageInfo
import ..Core: SpectralSample, _sample_spectrum, _wavelength_edges, _bin_fractions, _check_map_size

# Include all source files
include("noise.jl")
include("gen_images.jl")
include("spectral_images.jl")

# Export the image generation functions
export gen_images, gen_image, gen_spectral_images

# Export noise functions
export poisson_noise, poisson_noise!, scmos_noise, scmos_noise!, LineNoise

# Export ImageInfo (re-export from parent)
export ImageInfo, SpectralImageInfo

end # module