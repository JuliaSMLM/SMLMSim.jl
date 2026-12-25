# SMLMSim.jl API Overview

SMLMSim is a Julia package for simulating Single Molecule Localization Microscopy (SMLM) data with realistic physical properties. It provides tools for generating static SMLM simulations, diffusion-interaction simulations, and microscope image generation.

## Key Concepts

### Physical Units
All simulations use consistent physical units:
- Spatial dimensions: microns (μm)
- Time: seconds (s)
- Diffusion coefficients: μm²/s
- Rate constants: s⁻¹
- Wavelengths: microns (μm), as in MicroscopePSFs

### Core Components
- **Patterns**: Spatial arrangements of molecules (e.g., oligomers, lines)
- **Molecules**: Photophysical models of fluorophores with state transitions
- **Simulation**: Parameters and functions for different simulation types
- **Noise**: Realistic localization uncertainty based on photon statistics
- **Camera Images**: Generation of microscope images from simulation data

## Type Hierarchy

- `AbstractSMLMConfig`: Base type for all config types (from SMLMData)
  - `SMLMSimParams`: Base type for simulation parameters
    - `StaticSMLMConfig`: Parameters for static SMLM simulation
    - `DiffusionSMLMConfig`: Parameters for diffusion simulation

- `AbstractSMLMInfo`: Base type for info structs (from SMLMData)
  - `SimInfo`: Metadata and intermediate results from simulation functions
  - `ImageInfo`: Metadata from image generation functions
  - `SpectralImageInfo`: Metadata from `gen_spectral_images`

- `Pattern`: Base type for all molecular patterns
  - `Pattern2D`: Base type for 2D patterns
    - `Nmer2D`: N molecules arranged in a circle
    - `Line2D`: Molecules arranged along a line
    - `Nanoruler2D`: N collinear, uniformly-spaced marks (DNA-PAINT nanoruler)
  - `Pattern3D`: Base type for 3D patterns
    - `Nmer3D`: N molecules arranged in a circle in 3D
    - `Line3D`: Molecules arranged along a 3D line
    - `Nanoruler3D`: N collinear, uniformly-spaced marks in 3D (DNA-PAINT nanoruler)

- `AbstractLabeling`: Base type for labeling strategies
  - `FixedLabeling`: Deterministic number of fluorophores per site
  - `PoissonLabeling`: Poisson-distributed number of fluorophores per site
  - `BinomialLabeling`: Binomial-distributed number of fluorophores per site

- `Molecule`: Base type for all photophysical models
  - `GenericFluor`: General fluorophore with kinetic state model

- `AbstractEmissionSpectrum`: Base type for emission spectra (one required method: `emission_fraction`)
  - `GaussianSpectrum`: Gaussian in wavelength (center, full width at half maximum)
  - `TabulatedSpectrum`: A sampled curve, such as a measured spectrum

- `AbstractDiffusingEmitter`: Base type for diffusing emitters
  - `DiffusingEmitter2D`: 2D emitter with diffusion state
  - `DiffusingEmitter3D`: 3D emitter with diffusion state
- `DiffusionState`: Where a diffusion run ended (`info.end_state`), to continue it exactly
- `Landscape`: What diffusing molecules feel where they are (2D), from up to four parts
  - `LineBarriers`: Line segments with a permeability
  - `MobilityMap`: A diffusion coefficient that depends on the place
  - `DensityMap`: A relative density that molecules keep to at equilibrium
  - `LineBinding`: Binding near line segments, with a rate on and a rate off

## Essential Types

### StaticSMLMConfig

Parameters for static SMLM simulation with fixed molecular patterns.

```julia
Base.@kwdef mutable struct StaticSMLMConfig <: SMLMSimParams
    density::Float64 = 1.0          # density in particles per square micron
    σ_psf::Float64 = 0.13           # PSF width in microns
    minphotons::Int = 50            # photons needed to localize, before the camera
    ndatasets::Int = 10             # number of datasets to simulate
    nframes::Int = 1000             # number of frames per dataset
    framerate::Float64 = 50.0       # frames per second
    ndims::Int = 2                  # dimensionality (2 or 3)
    zrange::Vector{Float64} = [-1.0, 1.0]  # axial range for 3D simulations [min_z, max_z]
end
```

### DiffusionSMLMConfig

Parameters for diffusion-based SMLM simulation using Smoluchowski dynamics.

```julia
Base.@kwdef mutable struct DiffusionSMLMConfig <: SMLMSimParams
    density::Float64 = 1.0          # molecules per um² in 2D, per um³ in 3D
    box_size::Float64 = 10.0        # simulation box size (μm)
    diff_monomer::Float64 = 0.1     # monomer diffusion coefficient (μm²/s)
    diff_dimer::Float64 = 0.05      # dimer diffusion coefficient (μm²/s)
    diff_dimer_rot::Float64 = 0.5   # dimer rotational diffusion coefficient (rad²/s)
    k_off::Float64 = 0.2            # dimer dissociation rate (s⁻¹)
    r_react::Float64 = 0.01         # reaction radius (μm); 0: molecules never pair
    d_dimer::Float64 = 0.05         # monomer separation in dimer (μm)
    dt::Float64 = 0.01              # physics step (s); sets the sub-steps per frame (motion blur)
    t_max::Float64 = 10.0           # total simulation time (s)
    ndims::Int = 2                  # number of dimensions (2 or 3)
    boundary::String = "periodic"   # boundary condition type ("periodic" or "reflecting")
    camera_framerate::Float64 = 10.0 # camera frames per second (Hz)
    camera_exposure::Float64 = 0.1   # camera exposure time per frame (s)
    monomer_mobility::Vector{Tuple{Float64,Float64}} = Tuple{Float64,Float64}[]  # optional (fraction, D) mixture
    pair_mobility::Symbol = :fixed  # bound pair diffusion: :fixed (diff_dimer for every pair) or :min
                                    # (min(D1, D2) × diff_dimer/diff_monomer; needs diff_monomer > 0)
    k_bind::Float64 = Inf           # rate at which two monomers within r_react pair (s⁻¹); Inf: at the first touch
end
```

Two monomers pair when their paths come within `r_react`, at any time within a step, so `dt` does not decide how often they pair (through 0.7.3 it did: at the defaults molecules met at 0.08 of the rate of diffusion theory). `simulate` warns when `d_dimer <= r_react` with `k_bind = Inf`, where pairs hardly ever come apart. It also warns when `r_react` is above 0 and below 0.001 μm: molecules still pair, and only `r_react = 0` means never.

With a finite `k_bind`, two monomers within `r_react` pair at that rate and the partners of a broken pair start along the bond, at a random distance within `r_react` (detailed balance). The fraction bound then follows from `K = k_bind * A / k_off`, `A` the area or volume within `r_react`: `K/(K + S)` for two molecules in a box of area `S`, whatever the diffusion coefficients, `d_dimer` and `dt`.

camera_exposure and 1/camera_framerate should be integer multiples of dt (otherwise `simulate` rounds to the nearest step count and warns). The `γ` passed to `simulate` is the emission rate in photons/s; each of the n_sub = camera_exposure/dt records in a frame carries γ·dt. The deprecated `photons` keyword (removed in 0.8.0) is photons per record, equal to `γ = photons/dt`; without either, records carry 1000 photons.

### Molecular Patterns

#### Nmer2D

N molecules symmetrically organized around a circle with diameter d.

```julia
mutable struct Nmer2D <: Pattern2D
    n::Int               # Number of molecules in the pattern
    d::Float64           # Diameter of the circle in microns
    x::Vector{Float64}   # X positions of molecules in microns
    y::Vector{Float64}   # Y positions of molecules in microns
end
```

#### Line2D

Points with uniform random distribution between two endpoints.

Each copy placed by `uniform2D` or `simulate` draws an independent Poisson(λ × length)
site count and uniform site positions from its endpoints. `Line3D` follows the same rule in
3D. The stored coordinates are one sample for inspection. Through 0.7.3 copies reused that
sample, rotated.

```julia
mutable struct Line2D <: Pattern2D
    n::Int                # Number of molecules in the pattern
    x::Vector{Float64}    # X positions of molecules in microns
    y::Vector{Float64}    # Y positions of molecules in microns
    λ::Float64            # Linear molecule density (molecules per micron)
    endpoints::Vector{Tuple{Float64,Float64}}  # Vector of endpoint coordinates
end
```

#### Nanoruler2D

`n` collinear marks with uniform spacing, modeling DNA-PAINT calibration
nanorulers (e.g. GATTAquant). `Nanoruler3D` is the 3D analog (adds a `z` field).

```julia
mutable struct Nanoruler2D <: Pattern2D
    n::Int               # Number of marks in the pattern (default 3)
    spacing::Float64     # Distance between adjacent marks in microns
    x::Vector{Float64}   # X positions of marks in microns
    y::Vector{Float64}   # Y positions of marks in microns
end
```

### Info Types

#### SimInfo

Metadata and intermediate results from simulation functions. Returned as the second element of the tuple from `simulate()`.

```julia
struct SimInfo <: AbstractSMLMInfo
    elapsed_s::Float64              # Wall-clock time in seconds
    backend::Symbol                 # Computation backend (:cpu)
    device_id::Int                  # Device identifier (-1 for CPU)
    seed::Union{UInt64, Nothing}    # RNG seed for reproducibility
    smld_true::Any                  # Ground truth positions (static only)
    smld_model::Any                 # After kinetic model (static only)
    n_patterns::Int                 # Number of spatial patterns
    n_emitters::Int                 # Total emitters simulated
    n_localizations::Int            # Total localizations generated
    n_frames::Int                   # Number of frames
    end_state::Any                  # Diffusion only: the DiffusionState to continue the run
end
```

#### DiffusionState

Where a diffusion run ended, returned as `info.end_state` of a diffusion `simulate`. Pass it back as
`starting_conditions` to continue the run exactly; each molecule keeps its D, class and emission rate.

```julia
struct DiffusionState{E<:AbstractDiffusingEmitter}
    emitters::Vector{E}           # one per molecule where the run ended (timestamp t_end, last frame)
    monomer_D::Dict{Int,Float64}  # each molecule's own monomer D (μm²/s), drawn from a mixture
    monomer_class::Dict{Int,Int}  # the monomer_mobility population each D was drawn from
    dt::Float64                   # the step (s) at which each emitter's photons per record was set
end
```

A continuation numbers its frames from 1 and its times from 0: its frame f and time t are frame
n + f and time t_end + t of one uninterrupted run, with n and t_end the frame and timestamp the
state's emitters carry. A molecule without a saved D (a run without a mixture) gets what a new
molecule gets. The constructor throws `ArgumentError` for a `dt` that is not finite and positive, a
repeated track_id, a negative or non-finite D, or a class without a D; `simulate` also requires the
config's `ndims` and box to hold the state. An empty state continues as a run with no molecules.

#### ImageInfo

Metadata from image generation functions. Returned as the second element of the tuple from `gen_images()` and `gen_image()`.

```julia
struct ImageInfo <: AbstractSMLMInfo
    elapsed_s::Float64              # Wall-clock time in seconds
    backend::Symbol                 # Computation backend (:cpu)
    device_id::Int                  # Device identifier (-1 for CPU)
    frames_generated::Int           # Number of frames generated
    n_photons_total::Float64        # Total photon count
    output_size::Tuple{Int,Int,Int} # Image dimensions (H, W, T)
end
```

#### SpectralImageInfo

Metadata from `gen_spectral_images()`, the second element of its returned tuple.

```julia
struct SpectralImageInfo <: AbstractSMLMInfo
    elapsed_s::Float64              # Wall-clock time in seconds
    backend::Symbol                 # Computation backend (:cpu)
    device_id::Int                  # Device identifier (-1 for CPU)
    frames_generated::Int           # Number of frames generated
    n_photons_total::Float64        # Photons of the selected records, at all wavelengths
    output_size::NTuple{4,Int}      # Cube dimensions (H, W, bins, T)
    n_psfs::Int                     # Number of different PSFs over the wavelength bins
end
```

### Fluorophore Models

#### GenericFluor

Defines a fluorophore with photophysical properties.

The keyword constructor accepts real numbers, including integers, for `photons`, `k_off`,
and `k_on`. Floating point values keep their types and precision; only
non-float reals such as integers and rationals are converted to Float64. Through 0.7.3 these
keywords required `AbstractFloat` values, so `GenericFluor(; photons=10000, k_off=50, k_on=1)`
threw a type error.

Positional construction preserves the supplied floating point types. `intensity_trace`
promotes the rate matrix and simulation time to a common floating point type when building
the chain. Through 0.7.3 a Float32 matrix with a Float64 time failed with a method error.
The Float64 path keeps the same random draws and photon counts.

```julia
struct GenericFluor <: Molecule
    γ::AbstractFloat     # Photon emission rate in Hz
    q::Array{<:AbstractFloat}  # Rate matrix for state transitions
    spectrum::Union{Nothing,AbstractEmissionSpectrum}  # Emission spectrum (default: none)
end
```

The keyword constructor takes the two rates of a two-state model, or any rate matrix as `q`
(giving both throws `ArgumentError`), and an optional emission spectrum. The spectrum does not
change blinking or photon counts.

```julia
GenericFluor(photons=1e4, k_off=50.0, k_on=1e-2)
GenericFluor(photons=1e4, q=[-60.0 50.0 10.0; 5.0 -5.0 0.0; 0.1 0.0 -0.1])   # on, off, dark
GenericFluor(photons=1e4, k_off=1.0, k_on=10.0, spectrum=GaussianSpectrum(center=0.52, fwhm=0.035))
```

### Emission Spectra

How a fluorophore's photons are divided over wavelength (μm). A spectrum is normalized: its
fraction over all wavelengths is 1. Wavelength edges and tabulated samples are used as Float64.

```julia
green = GaussianSpectrum(center=0.520, fwhm=0.035)   # peak and full width at half maximum, μm
measured = TabulatedSpectrum(wavelength=[0.50, 0.52, 0.56, 0.62],
                             intensity=[0.0, 1.0, 0.4, 0.0])   # linear between samples

emission_fraction(green, 0.50, 0.54)   # fraction of photons with wavelength lo <= λ < hi
bin_fractions(green, edges)            # the fraction in each bin; edges increasing, any spacing

dye = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0, spectrum=green)
emission_spectrum(dye)                 # the fluorophore's spectrum, or nothing

# A data set holds one species. It is paired with what its emitters emit, a spectrum or a
# fluorophore that has one (SpectralSample):
_, info = simulate(StaticSMLMConfig(nframes=10); molecule=dye)
smld = info.smld_model                 # the blinking emitters at their true positions
spectral_photons(smld => dye, edges)        # n_emitters by n_bins, expected photons
spectral_photons(smld => measured, edges)   # the same records, another spectrum
```

A spectrum type defined in another package subtypes `AbstractEmissionSpectrum` and adds one
method, `SMLMSim.emission_fraction(spectrum, lo, hi)`; `bin_fractions`, `spectral_photons` and
`gen_spectral_images` then accept it. A `Molecule` type of another package declares its spectrum
with a method of `SMLMSim.emission_spectrum`.

### Labeling Strategies

Labeling is separate from photophysics (Molecule). These types control how many fluorophores
attach to each binding site, while Molecule handles blinking kinetics of each fluorophore.

#### AbstractLabeling

Abstract type for labeling strategies. All implementations support an `efficiency` parameter
controlling the probability that a binding site gets labeled at all.

#### FixedLabeling

Deterministic labeling with exactly `n` fluorophores per site.

```julia
struct FixedLabeling <: AbstractLabeling
    n::Int               # Number of fluorophores per site
    efficiency::Float64  # Probability that a site gets labeled (0 to 1)
end
```

#### PoissonLabeling

Poisson-distributed number of fluorophores per site.

```julia
struct PoissonLabeling <: AbstractLabeling
    mean::Float64        # Mean number of fluorophores per site (λ for Poisson)
    efficiency::Float64  # Probability that a site gets labeled (0 to 1)
end
```

Note: With Poisson statistics, some sites may receive 0 fluorophores even when
efficiency=1.0 (especially for small mean values).

#### BinomialLabeling

Binomial-distributed number of fluorophores per site. Models scenarios where each
binding site has `n` potential attachment points, each occupied with probability `p`.

```julia
struct BinomialLabeling <: AbstractLabeling
    n::Int               # Number of potential attachment points per site
    p::Float64           # Probability each attachment point is occupied (0 to 1)
    efficiency::Float64  # Probability that a site gets labeled (0 to 1)
end
```

## Constructor Examples

### Creating Simulation Parameters

```julia
# Static SMLM with default parameters
params_static = StaticSMLMConfig()

# Custom parameters for static simulation
params_static = StaticSMLMConfig(
    density = 2.0,        # 2 patterns per μm²
    σ_psf = 0.15,         # 150nm PSF width
    nframes = 2000,       # 2000 frames
    framerate = 20.0      # 20 fps
)

# Diffusion simulation with default parameters
params_diff = DiffusionSMLMConfig()

# Custom parameters for diffusion simulation
params_diff = DiffusionSMLMConfig(
    density = 0.5,        # molecules per μm²
    box_size = 15.0,      # 15μm box size
    diff_monomer = 0.2,   # 0.2 μm²/s diffusion coefficient
    k_off = 0.1,          # 0.1 s⁻¹ dissociation rate
    t_max = 5.0           # 5s simulation time
)
```

### Creating Patterns

```julia
# Create an 8-molecule pattern with 100nm diameter (default)
nmer = Nmer2D()

# Create a custom pattern with 6 molecules and 200nm diameter
hexamer = Nmer2D(n=6, d=0.2)  # d is in microns

# Create a 3D pattern
octamer3d = Nmer3D(n=8, d=0.15)

# Create a line pattern
line = Line2D(λ=5.0, endpoints=[(-2.0, 0.0), (2.0, 0.0)])  # 5 molecules/μm

# Create a 3D line pattern
line3d = Line3D(λ=8.0, endpoints=[(-1.0, 0.0, -0.5), (1.0, 0.0, 0.5)])

# Create a DNA-PAINT nanoruler: 3 collinear marks, 20nm spacing (GATTAquant-style)
ruler = Nanoruler2D(spacing=0.02)
ruler3d = Nanoruler3D(n=3, spacing=0.04)
```

### Creating Fluorophore Models

```julia
# Create a fluorophore with default parameters
fluor = GenericFluor()

# Create a fluorophore with custom parameters
# γ=100,000 photons/s, k_off=10 Hz, k_on=0.1 Hz
fluor = GenericFluor(1e5, [-10.0 10.0; 0.1 -0.1])

# Create a fluorophore using the 2-state keyword constructor
fluor = GenericFluor(photons=1e5, k_off=50.0, k_on=1e-2)
```

### Creating Labeling Strategies

```julia
# Perfect labeling - exactly 1 fluorophore per site (default)
labeling = FixedLabeling()

# 2 fluorophores per site, 90% of sites labeled
labeling = FixedLabeling(2; efficiency=0.9)

# Poisson labeling - average 1.5 fluorophores per site
labeling = PoissonLabeling(1.5)

# Poisson with 80% labeling efficiency
labeling = PoissonLabeling(2.0; efficiency=0.8)

# Binomial labeling - antibody with 4 dye attachment points, 80% occupancy
labeling = BinomialLabeling(4, 0.8)

# Same with 90% of sites receiving an antibody
labeling = BinomialLabeling(4, 0.8; efficiency=0.9)
```

### Creating a Camera

```julia
# IdealCamera: Poisson noise only
camera = IdealCamera(128, 128, 0.1)  # 128×128 pixels, 100nm pixels

# Specify field of view with an array of pixel edges
pixel_edges_x = collect(0.0:0.1:12.8)  # 0 to 12.8μm in 0.1μm steps
pixel_edges_y = collect(0.0:0.1:12.8)
camera = IdealCamera(pixel_edges_x, pixel_edges_y)

# SCMOSCamera: Realistic noise model with per-pixel calibration (SMLMData 0.4+)
# Parameters: width, height, pixel_size, readnoise
camera_scmos = SCMOSCamera(128, 128, 0.1, 1.6)  # 1.6 e⁻ RMS read noise

# Advanced: Specify all calibration parameters
# offset (ADU), gain (e⁻/ADU), readnoise (e⁻ RMS), quantum efficiency (0-1)
camera_scmos = SCMOSCamera(
    128, 128, 0.1, 1.6;   # 1.6 e⁻ RMS read noise (positional)
    offset=100.0,      # 100 ADU dark level
    gain=0.5,          # 0.5 e⁻/ADU
    qe=0.95            # 95% quantum efficiency
)
```

## Core Functions

### Simulation

#### simulate

The main simulation function with multiple methods for different simulation types.
All `simulate()` methods return a tuple: `(primary_output, info)`.

Static `starting_conditions` must contain `Emitter2DFit` or `Emitter3DFit`; plain emitters
throw `ArgumentError` on entry (through 0.7.3 they failed later with a field error). A default
`camera=nothing` uses an SMLD's camera, when it has one, otherwise
`IdealCamera(1:128, 1:128, 0.1)`; an explicit camera wins. Through 0.7.3 the default replaced
an SMLD's camera.

Extra keywords to diffusion `simulate` are ignored with a warning naming them. They are
deprecated and will throw in 0.8.0; through 0.7.3 they were ignored silently. The emission
rate keyword is `γ`, not `gamma`.

```julia
# Static SMLM simulation
# First create simulation parameters
params = StaticSMLMConfig()

# Then run simulation - returns (smld_noisy, SimInfo)
smld_noisy, info = simulate(
    params;
    pattern=Nmer2D(),
    labeling=FixedLabeling(),      # Default: 1 fluorophore per site
    molecule=GenericFluor(),
    camera=IdealCamera(128, 128, 0.1)
)

# Access intermediate results from info
smld_true = info.smld_true    # Ground truth positions
smld_model = info.smld_model  # After kinetic model: every frame with light, however dim (make images from it)

# With Poisson labeling (variable fluorophores per site)
smld_noisy, info = simulate(
    params;
    pattern=Nmer2D(n=6, d=0.2),
    labeling=PoissonLabeling(1.5),  # Average 1.5 fluorophores per site
    molecule=GenericFluor()
)

# Molecule-to-molecule brightness: a factor on the molecule's emission rate,
# drawn once per molecule and dataset (default `nothing`: every molecule at γ)
smld_noisy, info = simulate(
    params;
    pattern=Nmer2D(),
    brightness=truncated(Normal(1, 0.3); lower=0.7)
)
info.smld_model.metadata["brightness_factors"]  # (dataset, track_id) => factor

# Diffusion simulation
# First create simulation parameters
params_diff = DiffusionSMLMConfig()

# Then run simulation - returns (smld, SimInfo)
# γ = emission rate, photons/s; each of the n_sub records of a frame carries γ·dt,
# so a frame holds γ·camera_exposure photons (1e4/s * 0.1 s = 1000).
# Without γ each record carries 1000 photons (0.7's default).
smld, info = simulate(
    params_diff;
    γ=1e4
)

# Check timing
println("Simulation took $(info.elapsed_s) seconds")
```

#### kinetic_model

Generate kinetic blinking model from existing localization data.

Each non-zero `track_id` uses its first record, in sorted id order. Repeated records with
different positions warn because later positions are dropped. Each zero id is an
independent molecule, processed afterward in input order and assigned an output id above
the largest non-zero input id. Through 0.7.3 zero ids were collapsed into one molecule and
conflicting linked positions were dropped silently. Static `simulate` uses these same rules.

Abstract container element types and mixed numeric precisions within one dimension are
supported. The output dimension is chosen from the individual input fits and its coordinates
are Float64. Mixed 2D and 3D inputs throw `ArgumentError`.

```julia
# Example of how to call kinetic_model
# First create or obtain the required inputs
_, sim_info = simulate(StaticSMLMConfig(); pattern=Nmer2D(), camera=IdealCamera(128, 128, 0.1))
smld_true = sim_info.smld_true  # Some BasicSMLD with true positions
fluor = GenericFluor(1e5, [-10.0 10.0; 0.5 -0.5])  # Fluorophore model
nframes = 1000    # Number of frames
framerate = 50.0  # Frames per second

# Call the function
smld_model = kinetic_model(
    smld_true,     # BasicSMLD with emitter positions
    fluor,         # Molecule with kinetic rates
    nframes,       # Number of frames
    framerate;     # Frames per second
    ndatasets=1,   # Number of independent datasets
    minphotons=50.0, # A frame with fewer photons gives no record; use 0 to make images from the result
    state1=:equilibrium  # Initial state sampling
)

# Optional: a per-molecule brightness factor on the emission rate (default `nothing`).
# Must not be negative: use truncated(d; lower=floor) or censored(d; lower=floor).
smld_bright = kinetic_model(smld_true, fluor, nframes, framerate;
                            brightness=censored(Normal(1, 0.3); lower=0.7))
```

The `brightness` keyword (also a keyword of static `simulate`) takes any univariate
distribution of a dimensionless factor `b`; a molecule emits at `b * γ` for all its frames,
with one draw per molecule and dataset. With it, the output metadata holds `"brightness"`
and `"brightness_factors"`, a `Dict{Tuple{Int,Int},Float64}` from `(dataset, track_id)` to `b`.
A distribution whose minimum is negative throws `ArgumentError` before any random draw; a drawn
factor that is NaN, infinite or negative throws when it is drawn; and one whose photon counts
overflow throws once the molecule's blinking is simulated.

#### apply_noise

Add localization uncertainty to emitter positions based on photon counts. The error on each axis is the PSF width over
`sqrt(N)`, with `N` the photoelectrons detected: the photons times the quantum efficiency of an `SCMOSCamera` (for a map
of it, its mean over the molecule's image), and all photons with an `IdealCamera`. `minphotons` and `emitter.photons` count photons
before the camera.

```julia
# Example usage of apply_noise

# First, you need smld_model from a previous step
# For example, from the output of kinetic_model()

# For 2D emitters - add noise with 130nm PSF width
smld_noisy = apply_noise(smld_model, 0.13; minphotons=50)  # 0.13 μm = 130nm PSF width

# For 3D emitters - specify PSF width in each dimension
smld_noisy_3d = apply_noise(smld_model_3d, [0.13, 0.13, 0.39]; minphotons=50)  # [x, y, z] widths in μm
```

### Image Generation

#### gen_spectral_images

Render one or more fluorophore species into a cube of expected photons over camera pixels and
wavelength bins. Returns a tuple: `(cube, SpectralImageInfo)` with `cube[y, x, bin, frame]`,
an `Array{Float64,4}`. No noise and no background are added.

```julia
cube, info = gen_spectral_images(
    psf,                           # an AbstractPSF, or a function of wavelength (μm) returning one
    smld_green => green_dye,       # one pair per species: smld => fluorophore with a spectrum,
    smld_red => red_spectrum;      # or smld => spectrum
    wavelength_edges=edges,        # bin edges in μm, increasing, any spacing (required)
    min_fraction=1e-12,            # a species adds nothing to a bin holding less of its photons
    camera=nothing,                # pixel grid to render onto (default: the data sets' own)
    dataset=1,                     # Dataset number to render
    frames=nothing,                # Frames to generate (default: all frames)
    support=Inf,                   # PSF support region, as in gen_images
    sampling=nothing,              # Points per pixel axis for PSF integration (default: MicroscopePSFs' own)
    threaded=true                  # Multithreading over the different PSFs; a PSF type that
                                   # writes to storage shared between calls needs false
)

# A PSF that follows wavelength: called once per bin with the bin's center wavelength.
# Bins that get the same PSF object (===) share one render, so build the PSFs once.
airy = Dict(n => AiryPSF(1.4, 0.02n) for n in 24:38)   # one for every 20 nm
cube, info = gen_spectral_images(smld_green => green_dye; wavelength_edges=edges) do λ
    airy[round(Int, λ / 0.02)]
end
```

A number given as `support` is the half-width of the square region around each emitter over which
its PSF is computed; an emitter outside the pixel grid still contributes the part of that region
that lies on the grid. To render a strip of a simulated field with the light from outside it,
give the strip as `camera`, built from explicit pixel edges.

#### gen_images

Generate camera images from SMLD data using the specified PSF model.
Returns a tuple: `(images, ImageInfo)`.

Give the molecules at their true positions: `info.smld_model` of a static run, the output of a diffusion run.
`gen_images` warns when the positions carry localization error (`smld_noisy`). A static run holds no molecules
outside its camera, so the outermost pixels of its images are too dark: simulate on a camera about 1 μm larger on
every side and pass the smaller one as `camera`.

Only the selected `dataset` and frames contribute to images and `info.n_photons_total`.
Through 0.7.3 the dataset keyword was ignored and all datasets were rendered together.
For an `SCMOSCamera` with `camera_noise=true`, the camera model already draws shot noise, so
`poisson_noise=true` is skipped. Through 0.7.3 setting both flags applied shot noise twice.

```julia
images, info = gen_images(
    smld,
    psf;
    dataset=1,                     # Dataset number to use from SMLD
    frames=nothing,                # Specific frames to generate (default: all frames)
    camera=nothing,                # Camera to render onto (default: the SMLD's own); the light of emitters
                                   # outside it that falls on it is included
    support=Inf,                   # PSF support region size (see details below)
    sampling=nothing,              # Points per pixel axis for PSF integration (default: MicroscopePSFs' own)
    threaded=true,                 # Enable multithreading
    bg=0.0,                        # Background signal level (photons per pixel)
    poisson_noise=false,           # Apply Poisson noise only (simple shot noise)
    camera_noise=false,            # Apply full camera noise model (requires SCMOSCamera)
                                   # - For SCMOSCamera: QE, Poisson, read noise, gain, offset
                                   # - For IdealCamera: ignored (use poisson_noise instead)
    line_noise=nothing             # Noise shared by each camera line, a LineNoise (requires camera_noise=true)
)

# Access image metadata
println("Generated $(info.frames_generated) frames in $(info.elapsed_s) seconds")
println("Total photons: $(info.n_photons_total)")

# The support parameter controls PSF computation region:
# 1. Inf (default): Compute PSF over entire image (most accurate but slowest)
support=Inf

# 2. Real number: Use the square region of this half-width around each emitter
# Faster, and drops the light beyond it: nothing for a Gaussian PSF at 5 times its width. An Airy PSF of
# NA 1.4 at 0.67 μm loses 4% at 1.0 μm
support=1.0  # 1.0 µm to each side of each emitter

# 3. Tuple (xmin, xmax, ymin, ymax): Explicit region in microns
support=(4.0, 6.0, 4.0, 6.0)  # Only compute PSF within this region

# Example: sCMOS camera with realistic noise
camera_scmos = SCMOSCamera(128, 128, 0.1, 1.6)
smld = BasicSMLD(emitters, camera_scmos, n_frames, n_datasets)
images_scmos, info = gen_images(smld, psf, bg=10.0, camera_noise=true)
# Applies: QE → Poisson → read noise → gain → offset

# Example: the same with an offset shared by each line of pixels, new in every frame
noise = LineNoise(sd=0.5,            # e⁻, standard deviation of the offset at one pixel
                  corr_length=100.0, # pixels along the line; covariance sd^2 * exp(-d / corr_length) (default Inf)
                  neighbor=0.2,      # correlation between lines next to each other, -0.5 to 0.5 (default 0)
                  dims=2)            # lines along x, the rows (default); 1: along y
images_lines, info = gen_images(smld, psf, bg=10.0, camera_noise=true, line_noise=noise)
one_image = scmos_noise(fill(10.0, 128, 128), camera_scmos; line_noise=noise)   # photons in, ADU out

# Example: IdealCamera with Poisson noise only
camera_ideal = IdealCamera(128, 128, 0.1)
smld = BasicSMLD(emitters, camera_ideal, n_frames, n_datasets)
images_poisson, info = gen_images(smld, psf, bg=10.0, poisson_noise=true)
```

#### gen_image

Generate a single frame camera image.
Returns a tuple: `(image, ImageInfo)`.

```julia
# Example of generating a single frame image
using MicroscopePSFs

# First, define variables
smld, _ = simulate(DiffusionSMLMConfig(box_size=5.0, t_max=5.0))  # Your SMLD data
psf = GaussianPSF(0.15)  # PSF model with 150nm width
frame_number = 10  # The frame you want to generate

# Generate image for a specific frame
single_frame, info = gen_image(
    smld,          # SMLD data
    psf,           # PSF model
    frame_number;  # Frame to generate
    support=1.0,   # Same keyword arguments as gen_images
    bg=5.0,
    poisson_noise=true
)
```

### Analysis Functions

#### Diffusion in a Landscape

`simulate(params; landscape)` for a 2D run. Every part is optional. With barriers or binding, molecules must not pair (`r_react = 0`).

```julia
segments = [((1.0, 0.0), (1.0, 5.0)), ((3.0, 0.0), (3.0, 5.0))]    # each ((x1, y1), (x2, y2)), μm, in the box 0 to box_size
landscape = Landscape(
    # flow through a barrier = permeability × difference of density across it; 0: a wall, Inf: no barrier; one number or one a segment
    barriers=LineBarriers(segments; permeability=0.5),              # μm/s
    # a factor on each molecule's D: a matrix [y, x] with pixel_size, or a function of (x, y) and the box size
    mobility=MobilityMap((x, y) -> x < 2 ? 0.3 : 1.0, 5.0; pixel_size=0.02),
    # the relative density at equilibrium, given in the same two ways; a new run starts its molecules at places drawn from it
    density=DensityMap((x, y) -> 1 + 4 * exp(-((x - 4)^2 + (y - 2.5)^2) / 0.5), 5.0; pixel_size=0.02),
    binding=LineBinding(segments; distance=0.02, k_on=20.0, k_off=5.0),   # μm, 1/s, 1/s
    resolution=0.005                                                # μm: how finely paths are followed near a structure
)
params = DiffusionSMLMConfig(box_size=5.0, r_react=0.0, dt=0.002, t_max=1.0, camera_framerate=500.0, camera_exposure=0.002)
smld, info = simulate(params; landscape)
bound = filter(e -> e.state == :bound, smld.emitters)               # the others are :monomer
```

- Crossing rates do not depend on `dt`. Barriers a distance `L` apart give the long-time `D / (1 + D / (permeability * L))`.
- `∂c/∂t = ∇·(D ρ ∇(c / ρ))`, `ρ` the density map: at equilibrium free molecules keep to `ρ`, and without a map are spread evenly, in slow
  places too. With pairing, give a finite `k_bind`: pairs then keep to the product of `ρ` at their two molecules, and free ones to `ρ`. With
  `k_bind = Inf`, pairs collect where molecules are fast.
- Share bound at equilibrium: `K / (1 + K)`, `K = (share of the free molecules within distance) * k_on / k_off`.

#### Diffusion Analysis

`analyze_dimer_fraction` is the exposure-averaged fraction of molecules bound in each frame,
in [0, 1]. It counts the fraction of bound records for each molecule and frame, then averages
over molecules. It needs only `frame`, `track_id`, and `state` and is independent of record order.
The dimer analysis tells molecules apart by `dataset` and `track_id`, so runs joined with
`merge_smld(...; adjust_datasets=true)` (SMLMData) are analyzed together. Join the parts of one continued run with
`merge_smld(...; adjust_frames=true, adjust_datasets=true)`: the fraction and `track_state_changes` are then those of the
run in one piece, and the lifetime and `frame_dimer_truth` lack only what happened between two parts. Joins that put a
molecule at two places at one time, or whose times start again where times are used, throw. `track_state_changes` takes
independent runs one at a time.
Through 0.7.3 `analyze_dimer_fraction` counted sub-step records divided by two, so its value depended on the number
of sub-steps and could exceed 1; with one record per molecule it returned half the bound fraction.

`analyze_dimer_lifetime` returns the censored maximum-likelihood mean lifetime in seconds:
`τ̂ = total bound time (unfinished intervals included) / number of observed breaks`.
It is the lifetime of what the records show. Partners that break and meet again before the next record count as one
unbroken interval, so where that happens the result is longer than `1/k_off`: 1.2 times at the default settings with a
record in every step, 3.3 times with `r_react` = 0.04 μm.

Each interval starts at its first `:dimer` record and ends at the first following `:monomer`
record (one break), or at the track's last record if unfinished (no break). Durations use
timestamp differences when available, otherwise frame differences divided by
`camera_framerate`. Return `0.0` for no bound time and `Inf` for positive bound time with no
observed break, where the estimate diverges. If exposure is shorter than the frame period,
a break during the gap appears at the next frame's first record.

Through 0.7.3 a dimer still bound at the end counted as lifetime 0; the first 0.7.4 work
averaged only completed intervals, which is still biased low.

For simulation output, the lifetime does not depend on record order. Tracks are sorted
stably by `(frame, timestamp)`, or by frame alone for records without timestamps; equal keys
retain their input order. Through 0.7.3 sub-step records within a frame kept their input
order, so reversing or shuffling simulation output could change the lifetime.

```julia
# Example usage of diffusion analysis functions

# First, run a diffusion simulation
params = DiffusionSMLMConfig()
smld, info = simulate(params)

# Extract dimers from diffusion simulation
dimer_smld = get_dimers(smld)

# Extract monomers
monomer_smld = get_monomers(smld)

# Analyze dimer formation over time
frames, fractions = analyze_dimer_fraction(smld)

# Analyze average dimer lifetime
lifetime = analyze_dimer_lifetime(smld)

# Per-frame dimer ground truth: rows of (frame, track_id, partner_id, bound_fraction, t_form, t_break, mixed, dataset)
truth = frame_dimer_truth(smld)

# Continue a run from its exact end state (each molecule keeps its D, class and rate)
smld2, info2 = simulate(params; starting_conditions=info.end_state)
# (starting_conditions=smld is deprecated, removed in 0.8.0)

# Track state changes over time
state_history = SMLMSim.InteractionDiffusion.track_state_changes(smld)
```

#### Track Utilities

```julia
# Example usage of track utilities

# First, run a simulation
params = StaticSMLMConfig()
smld_noisy, info = simulate(params)

# Specify a track ID to extract
track_id = 1  # ID of the track to extract

# Get a specific track by ID
track_smld = get_track(smld_noisy, track_id)

# Get number of unique tracks
n_tracks = get_num_tracks(smld_noisy)

# Get all tracks as separate SMLDs
track_smlds = get_tracks(smld_noisy)
```

### Pattern Manipulation

```julia
# Example usage of pattern manipulation

# Create patterns
pattern2d = Nmer2D(n=6, d=0.2)
pattern3d = Nmer3D(n=8, d=0.15)

# Rotate a 2D pattern by 45 degrees
rotate!(pattern2d, π/4)

# Rotate a 3D pattern with Euler angles (ZYZ convention)
rotate!(pattern3d, π/4, π/6, π/3)  # α, β, γ angles

# Rotate a 3D pattern with a rotation matrix
θ = π/2 # 90 degrees
R = [cos(θ) -sin(θ) 0; sin(θ) cos(θ) 0; 0 0 1]  # Z-axis rotation
rotate!(pattern3d, R)
```

### Labeling Functions

#### apply_labeling

Apply labeling strategy to binding site coordinates, expanding each site to the
appropriate number of fluorophore positions while preserving pattern IDs.

```julia
# Generate binding site coordinates with pattern IDs from pattern distribution
x, y, pattern_ids = uniform2D(1.0, Nmer2D(), 10.0, 10.0)

# Apply labeling with pattern ID tracking (returns coords tuple and new IDs)
(x_labeled, y_labeled), new_ids = apply_labeling((x, y), pattern_ids, PoissonLabeling(1.5))

# Backward-compatible: without pattern IDs (returns only coords)
x_labeled, y_labeled = apply_labeling((x, y), FixedLabeling(1; efficiency=0.8))

# Works with 3D coordinates too
x, y, z, pattern_ids = uniform3D(1.0, Nmer3D(), 10.0, 10.0)
(x_labeled, y_labeled, z_labeled), new_ids = apply_labeling((x, y, z), pattern_ids, BinomialLabeling(4, 0.8))
```

#### n_fluorophores

Sample the number of fluorophores to place at a single binding site. Called internally
by `apply_labeling`, but can be used directly for custom workflows.

```julia
labeling = PoissonLabeling(1.5)

# Sample number of fluorophores for one site
n = n_fluorophores(labeling)  # Returns Int (can be 0)
```

### Pattern Distribution

Generate random pattern distributions in a field. Each function returns coordinates
plus pattern instance IDs for tracking which emitters belong to the same pattern.

```julia
# Create patterns
pattern2d = Nmer2D(n=6, d=0.2)
pattern3d = Nmer3D(n=8, d=0.15)

# Generate random pattern distribution in a field
field_x = 10.0 # μm
field_y = 10.0 # μm
density = 1.0  # patterns per μm²

# Get coordinates for 2D distribution (returns pattern IDs)
x, y, pattern_ids = uniform2D(density, pattern2d, field_x, field_y)
# pattern_ids[i] indicates which pattern instance point i belongs to

# Get coordinates for 3D distribution (returns pattern IDs)
x, y, z, pattern_ids = uniform3D(density, pattern3d, field_x, field_y, zrange=[-2.0, 2.0])
```

## Common Workflows

### Static SMLM Simulation Workflow

1. Define simulation parameters
2. Create a pattern (or use default)
3. Choose a labeling strategy (or use default FixedLabeling)
4. Define a fluorophore model (or use default)
5. Run simulation to get noisy localizations and info (with intermediate results)
6. Generate microscope images or analyze the data

```julia
using MicroscopePSFs

# 1. Define parameters
params = StaticSMLMConfig(
    density = 1.0,
    σ_psf = 0.13,
    nframes = 1000
)

# 2. Create a pattern
pattern = Nmer2D(n=6, d=0.2)  # hexamer with 200nm diameter

# 3. Choose labeling strategy
labeling = PoissonLabeling(1.5)  # Average 1.5 fluorophores per binding site

# 4. Define fluorophore model
fluor = GenericFluor(photons=1e5, k_off=50.0, k_on=1e-2)

# 5. Run simulation - returns (smld_noisy, SimInfo)
smld_noisy, info = simulate(
    params;
    pattern=pattern,
    labeling=labeling,
    molecule=fluor
)

# Access intermediate results from info
smld_true = info.smld_true    # Ground truth positions
smld_model = info.smld_model  # After kinetic model: every frame with light, however dim (make images from it)

# 6. Create microscope images with efficient PSF support
psf = GaussianPSF(0.15)  # 150nm PSF width
images, img_info = gen_images(smld_model, psf;
    support=1.0,         # 1.0 μm radius around each emitter
    poisson_noise=true   # Add realistic photon counting noise
)
```

### Diffusion Simulation Workflow

1. Define diffusion parameters
2. Run simulation to get emitter trajectories
3. Analyze the diffusion and interaction dynamics
4. Generate microscope images

```julia
using MicroscopePSFs

# 1. Define parameters
params = DiffusionSMLMConfig(
    density = 0.5,        # molecules per μm²
    box_size = 10.0,      # μm
    diff_monomer = 0.1,   # μm²/s
    diff_dimer = 0.05,    # μm²/s
    k_off = 0.2,          # s⁻¹
    t_max = 10.0          # s
)

# 2. Run simulation - returns (smld, SimInfo)
smld, info = simulate(params)

# 3. Analyze the results
dimer_smld = get_dimers(smld)
frames, fractions = analyze_dimer_fraction(smld)

# 4. Generate microscope images with realistic sCMOS noise
# sCMOS camera on the simulation's pixel grid (smld.camera: the fewest 0.1 μm pixels that cover the box)
camera_scmos = SCMOSCamera(smld.camera.pixel_edges_x, smld.camera.pixel_edges_y; readnoise=1.6)
smld_cam = BasicSMLD(smld.emitters, camera_scmos, smld.n_frames, 1)

psf = GaussianPSF(0.15)  # 150nm PSF width
images, img_info = gen_images(smld_cam, psf;
    support=1.0,         # 1.0 μm PSF support radius (faster)
    bg=5.0,              # Background photons per pixel
    camera_noise=true    # Full sCMOS noise model (QE, Poisson, read noise, gain, offset)
)
```

## Complete Examples

### Static SMLM with Image Generation

```julia
using SMLMSim
using MicroscopePSFs

# Define a camera and simulation parameters
camera = IdealCamera(128, 128, 0.1)  # 128×128 pixels, 100nm pixels
params = StaticSMLMConfig(density=1.0, σ_psf=0.13, nframes=1000)

# Run simulation for an 8-molecule ring pattern
smld_noisy, info = simulate(
    params;
    pattern=Nmer2D(n=8, d=0.1),  # 100nm diameter ring
    molecule=GenericFluor(1e5, [-10.0 10.0; 0.5 -0.5]),  # γ=100,000, k_off=10, k_on=0.5
    camera=camera
)

# Access intermediate results from info
smld_model = info.smld_model

# Create a PSF model
psf = GaussianPSF(0.15)  # 150nm PSF width

# Generate microscope images with finite PSF support
images, img_info = gen_images(smld_model, psf;
    support=1.0,         # 1.0 μm PSF support radius (faster than Inf)
    bg=5.0,              # 5 background photons per pixel
    poisson_noise=true   # Add realistic photon counting noise
)

println("Generated $(length(smld_noisy.emitters)) localizations and $(img_info.frames_generated) images.")
println("Simulation took $(info.elapsed_s) seconds")
```

### Diffusion with Dimer Analysis

```julia
using SMLMSim
using MicroscopePSFs
using Statistics

# Set diffusion simulation parameters
params = DiffusionSMLMConfig(
    density = 0.5,        # molecules per μm²
    box_size = 10.0,      # μm
    diff_monomer = 0.1,   # μm²/s
    diff_dimer = 0.05,    # μm²/s
    k_off = 0.2,          # s⁻¹
    t_max = 10.0,         # s
    boundary = "reflecting"  # Use reflecting boundaries
)

# Run diffusion simulation
smld, info = simulate(params)

# Analyze dimer formation
frames, dimer_fraction = analyze_dimer_fraction(smld)
avg_lifetime = analyze_dimer_lifetime(smld)

# Generate microscope images with finite PSF support
psf = GaussianPSF(0.15)  # 150nm PSF width
images, img_info = gen_images(smld, psf;
    support=1.0,         # 1.0 μm PSF support radius (faster)
    bg=2.0,              # Background photons per pixel
    poisson_noise=true   # Add realistic photon counting noise
)

println("Simulation complete with $(length(smld.emitters)) emitters")
println("Average dimer fraction: $(mean(dimer_fraction))")
println("Average dimer lifetime: $(avg_lifetime) seconds")
```

### Custom Pattern with 3D Simulation

```julia
using SMLMSim
using MicroscopePSFs

# Define a custom 3D pattern: two rings at different z-positions
mutable struct DoubleRing3D <: Pattern3D
    n::Int
    d1::Float64
    d2::Float64
    z1::Float64
    z2::Float64
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
end

function DoubleRing3D(; n=8, d1=0.1, d2=0.2, z1=-0.2, z2=0.2)
    total_n = 2*n
    x = zeros(total_n)
    y = zeros(total_n)
    z = zeros(total_n)

    # First ring (bottom)
    for i = 1:n
        θ = 2π * (i-1) / n
        x[i] = d1/2 * cos(θ)
        y[i] = d1/2 * sin(θ)
        z[i] = z1
    end

    # Second ring (top)
    for i = 1:n
        θ = 2π * (i-1) / n + π/n  # Offset angle for second ring
        x[n+i] = d2/2 * cos(θ)
        y[n+i] = d2/2 * sin(θ)
        z[n+i] = z2
    end

    return DoubleRing3D(total_n, d1, d2, z1, z2, x, y, z)  # n counts the sites of both rings
end

# Create camera and parameters
camera = IdealCamera(128, 128, 0.1)
params = StaticSMLMConfig(
    density = 0.5,
    σ_psf = 0.13,
    nframes = 2000,
    ndims = 3,
    zrange = [-1.0, 1.0]
)

# Create custom pattern
double_ring = DoubleRing3D(n=6, d1=0.15, d2=0.3, z1=-0.3, z2=0.3)

# Run simulation
smld_noisy, info = simulate(
    params;
    pattern=double_ring,
    camera=camera
)

# Access intermediate results
smld_model = info.smld_model

# Generate images with a 3D astigmatic PSF and finite support
# Create a PSF with astigmatism using Zernike coefficients
using MicroscopePSFs
zc = ZernikeCoefficients(15)
zc.phase[6] = 0.5  # Add vertical astigmatism
psf_scalar = ScalarPSF(1.4, 0.532, 1.52; zernike_coeffs=zc)

# Create SplinePSF for speed
xy_sampling, z_sampling = 0.05, 0.1
x_range = y_range = -1.0:xy_sampling:1.0
z_range = -1.0:z_sampling:1.0
psf_spline = SplinePSF(psf_scalar, x_range, y_range, z_range)

# Generate images using the spline PSF with finite support
images, img_info = gen_images(smld_model, psf_spline;
    support=0.5,         # 0.5 μm PSF support radius for performance
    bg=5.0,              # Background photons per pixel
    poisson_noise=true   # Add realistic photon counting noise
)

println("Generated $(length(smld_noisy.emitters)) localizations in 3D")
```