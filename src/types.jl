"""
    Info types for simulation and image generation results.

These structs provide metadata and intermediate results alongside primary outputs,
following the tuple-pattern convention: (primary_output, info).
"""

"""
    SimInfo

Metadata and intermediate results from simulation functions.

# Fields
- `elapsed_s::Float64`: Wall-clock time for simulation in seconds
- `backend::Symbol`: Computation backend (`:cpu`)
- `device_id::Int`: Device identifier (-1 for CPU)
- `seed::Union{UInt64, Nothing}`: RNG seed for reproducibility (if applicable)
- `smld_true::Union{BasicSMLD, Nothing}`: Ground truth positions (static simulation only)
- `smld_model::Union{BasicSMLD, Nothing}`: After kinetic model: every molecule in every frame it gives light in, at its
  true position, frames too dim to localize included; make images from it (static simulation only)
- `n_patterns::Int`: Number of spatial patterns: for the static simulation, those with a binding
  site on the camera, counted before labeling
- `n_emitters::Int`: Number of molecules simulated. Through 0.7.3 a static run from `starting_conditions` counted
  every record of a molecule
- `n_localizations::Int`: Number of records in the first output. For a static run these are the localizations; for a
  diffusion run, every molecule in every recorded step of every frame, `smld.metadata["n_substeps"]` in a frame,
  whether it gives light or not
- `n_frames::Int`: Number of frames in simulation
- `end_state`: Where a diffusion run ended, a `DiffusionState` to pass back as
  `starting_conditions` to continue it exactly (diffusion simulation only; `nothing`
  otherwise)

# Example
```julia
smld_noisy, info = simulate(params)
println("Simulation took \$(info.elapsed_s) seconds")
println("Generated \$(info.n_localizations) localizations from \$(info.n_emitters) emitters")

# Access intermediate results for analysis
if info.smld_true !== nothing
    # Compare true vs noisy positions
end
```
"""
struct SimInfo <: AbstractSMLMInfo
    # Common fields (ecosystem convention)
    elapsed_s::Float64
    backend::Symbol
    device_id::Int

    # Simulation-specific
    seed::Union{UInt64, Nothing}

    # Static simulation outputs (use Any to avoid type complexity)
    smld_true::Any  # Union{BasicSMLD, Nothing}
    smld_model::Any  # Union{BasicSMLD, Nothing}

    # Counts
    n_patterns::Int
    n_emitters::Int
    n_localizations::Int
    n_frames::Int

    # Diffusion output: where the run ended (a DiffusionState), for continuation
    end_state::Any
end

# Convenience constructor with defaults
function SimInfo(;
    elapsed_s::Float64=0.0,
    backend::Symbol=:cpu,
    device_id::Int=-1,
    seed::Union{UInt64, Nothing}=nothing,
    smld_true=nothing,
    smld_model=nothing,
    n_patterns::Int=0,
    n_emitters::Int=0,
    n_localizations::Int=0,
    n_frames::Int=0,
    end_state=nothing
)
    SimInfo(elapsed_s, backend, device_id, seed, smld_true, smld_model,
            n_patterns, n_emitters, n_localizations, n_frames, end_state)
end

# The positional form of 0.7.3, before end_state, kept through 0.7.x
SimInfo(elapsed_s, backend, device_id, seed, smld_true, smld_model, n_patterns, n_emitters,
        n_localizations, n_frames) =
    SimInfo(elapsed_s, backend, device_id, seed, smld_true, smld_model, n_patterns,
            n_emitters, n_localizations, n_frames, nothing)

"""
    ImageInfo

Metadata from image generation functions.

# Fields
- `elapsed_s::Float64`: Wall-clock time for image generation in seconds
- `backend::Symbol`: Computation backend (`:cpu`)
- `device_id::Int`: Device identifier (-1 for CPU)
- `frames_generated::Int`: Number of frames generated
- `n_photons_total::Float64`: Photons of all the molecules in the frames, the light that misses the camera included
- `output_size::Tuple{Int,Int,Int}`: Image dimensions (height, width, n_frames)

# Example
```julia
images, info = gen_images(smld, psf)
println("Generated \$(info.frames_generated) frames in \$(info.elapsed_s) seconds")
println("Total photons: \$(info.n_photons_total)")
```
"""
struct ImageInfo <: AbstractSMLMInfo
    # Common fields
    elapsed_s::Float64
    backend::Symbol
    device_id::Int

    # Image generation specific
    frames_generated::Int
    n_photons_total::Float64
    output_size::Tuple{Int,Int,Int}
end

# Convenience constructor with defaults
function ImageInfo(;
    elapsed_s::Float64=0.0,
    backend::Symbol=:cpu,
    device_id::Int=-1,
    frames_generated::Int=0,
    n_photons_total::Float64=0.0,
    output_size::Tuple{Int,Int,Int}=(0,0,0)
)
    ImageInfo(elapsed_s, backend, device_id, frames_generated, n_photons_total, output_size)
end

"""
    SpectralImageInfo

Metadata from `gen_spectral_images`.

# Fields
- `elapsed_s::Float64`: Wall-clock time in seconds
- `backend::Symbol`: Computation backend (`:cpu`)
- `device_id::Int`: Device identifier (-1 for CPU)
- `frames_generated::Int`: Number of frames generated
- `n_photons_total::Float64`: Photons of the emitter records selected by dataset and frames,
  at all wavelengths, whether or not their light reaches the cube. The cube holds less when
  light falls outside the wavelength bins, the pixel grid or the PSF support (up to the accuracy
  of the pixel integration, which `sampling` sets).
- `output_size::NTuple{4,Int}`: Cube dimensions (height, width, n_bins, n_frames)
- `n_psfs::Int`: Number of distinct PSFs over the wavelength bins (1 for a single PSF). Each
  species is rendered once per frame for each PSF its spectrum reaches.
"""
struct SpectralImageInfo <: AbstractSMLMInfo
    # Common fields
    elapsed_s::Float64
    backend::Symbol
    device_id::Int

    # Spectral image generation specific
    frames_generated::Int
    n_photons_total::Float64
    output_size::NTuple{4,Int}
    n_psfs::Int
end

function SpectralImageInfo(;
    elapsed_s::Float64=0.0,
    backend::Symbol=:cpu,
    device_id::Int=-1,
    frames_generated::Int=0,
    n_photons_total::Float64=0.0,
    output_size::NTuple{4,Int}=(0,0,0,0),
    n_psfs::Int=0
)
    SpectralImageInfo(elapsed_s, backend, device_id, frames_generated, n_photons_total, output_size, n_psfs)
end
