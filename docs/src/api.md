```@meta
CurrentModule = SMLMSim
```

# API

The public types and functions of SMLMSim, grouped by task. `using SMLMSim` makes them available by name; the
few written here with their module, such as `SMLMSim.InteractionDiffusion.get_frame`, are used in that form.

SMLMSim also exports the camera, emitter and SMLD types it takes from SMLMData (`AbstractCamera`, `IdealCamera`,
`SCMOSCamera`, `AbstractEmitter`, `Emitter2D`, `Emitter3D`, `Emitter2DFit`, `Emitter3DFit`, `BasicSMLD`,
`AbstractSMLMConfig`, `AbstractSMLMInfo`); SMLMData documents them.

## Main entry points

```@docs
SMLMSim
simulate
gen_images
SimInfo
api
```

## Simulation settings

```@docs
SMLMSimParams
StaticSMLMConfig
DiffusionSMLMConfig
```

## Patterns

```@docs
Pattern
Pattern2D
Pattern3D
Nmer2D
Nmer3D
Line2D
Line3D
Nanoruler2D
Nanoruler3D
uniform2D
uniform3D
rotate!
```

## Labeling

```@docs
AbstractLabeling
FixedLabeling
PoissonLabeling
BinomialLabeling
n_fluorophores
apply_labeling
```

## Fluorophores and blinking

```@docs
Molecule
GenericFluor
GenericFluor()
CTMC
CTMC(::AbstractMatrix{<:Real}, ::Real, ::Integer)
get_state
get_next
intensity_trace
kinetic_model
SMLMSim.Core.compute_equilibrium_distribution
SMLMSim.Core.sample_discrete
```

## Emission spectra

```@docs
AbstractEmissionSpectrum
GaussianSpectrum
TabulatedSpectrum
SpectralSample
emission_spectrum
emission_fraction
bin_fractions
spectral_photons
```

## Localization noise

```@docs
apply_noise
```

## Diffusing molecules

```@docs
SMLMSim.InteractionDiffusion.AbstractDiffusingEmitter
DiffusingEmitter2D
DiffusingEmitter3D
Base.copy(::DiffusingEmitter2D)
Base.copy(::DiffusingEmitter3D)
DiffusionState
SMLMSim.InteractionDiffusion.create_smld
SMLMSim.InteractionDiffusion.get_frame
extract_end_state
extract_final_state
```

## Dimer analysis

```@docs
get_dimers
get_monomers
frame_dimer_truth
analyze_dimer_fraction
analyze_dimer_lifetime
SMLMSim.InteractionDiffusion.track_state_changes
SMLMSim.InteractionDiffusion.filter_by_state
```

## Tracks

```@docs
get_track
get_num_tracks
get_tracks
```

## Camera images and noise

```@docs
gen_image
gen_spectral_images
ImageInfo
SpectralImageInfo
poisson_noise
poisson_noise!
scmos_noise
scmos_noise!
```

## Modules

```@docs
SMLMSim.Core
SMLMSim.StaticSMLM
SMLMSim.InteractionDiffusion
SMLMSim.CameraImages
```
