```@meta
CurrentModule = SMLMSim
```

# Emission Spectra

This page covers the emission spectrum of a fluorophore: how to give a fluorophore a spectrum,
how to get the photons of each emitter in each wavelength bin, and how to render a sample of
several species into a cube over camera pixels and wavelength. The cube is the input a simulated
spectral instrument (a spectrometer behind a slit, a filter set, a spectral unmixing test)
applies its own optics to.

Wavelengths are in μm, as in MicroscopePSFs: 520 nm is `0.520`.

## Spectrum Types

An emission spectrum says how a fluorophore's emitted photons are divided over wavelength. It is
normalized: over all wavelengths the fraction is 1.

```julia
using SMLMSim

# Gaussian in wavelength: peak position and full width at half maximum
green = GaussianSpectrum(center=0.520, fwhm=0.035)

# A sampled curve, such as a measured spectrum: linear between samples, zero outside them,
# normalized on construction (the intensity units do not matter)
measured = TabulatedSpectrum(wavelength=[0.50, 0.52, 0.56, 0.62], intensity=[0.0, 1.0, 0.4, 0.0])

emission_fraction(green, 0.50, 0.54)      # fraction of photons between 500 and 540 nm, about 0.82
emission_fraction(measured, 0.50, 0.52)   # 0.2
```

`bin_fractions` gives the fraction in each bin of a wavelength grid. The edges must increase and
need not be evenly spaced, so a grid from a spectrometer's pixel-to-wavelength calibration can
be used as it is:

```julia
pixel = 0:541
edges = @. 0.50 + 6.2e-4 * pixel + 6.0e-8 * pixel^2 - 4.0e-11 * pixel^3   # 542 edges, 541 bins
f = bin_fractions(green, edges)
sum(f)   # below 1: part of this spectrum lies under 500 nm, outside the grid
```

## A Fluorophore with a Spectrum

`GenericFluor` takes the spectrum as a keyword. The spectrum does not change blinking or photon
counts: a simulation with it gives the same emitters as one without. The static `simulate` and
`kinetic_model` record it in the data set, under `metadata["emission_spectrum"]`, and
`emission_spectrum` reads it back.

```julia
dye = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0, spectrum=green)   # on about 90% of the time
emission_spectrum(dye)    # the spectrum

smld_noisy, info = simulate(StaticSMLMConfig(nframes=10); molecule=dye)
smld = info.smld_model    # the blinking emitters at their true positions
emission_spectrum(smld)   # the same spectrum, recorded in the data set
```

The spectrum is recorded in all three data sets of a run (`info.smld_true`, `info.smld_model`
and the returned one, which has localization noise added). For images, render `info.smld_model`.
A fluorophore without a spectrum (the default) adds no metadata key. A fluorophore with any rate
matrix takes the spectrum by keyword as well: `GenericFluor(γ, q; spectrum=green)`.

## Photons per Wavelength Bin

`spectral_photons` gives the expected photons of every emitter record in every bin: the record's
photons times the bin fractions. No noise is drawn.

```julia
coarse = range(0.48, 0.75; length=28)                   # 27 bins of 10 nm
p = spectral_photons(smld, coarse)                      # n_emitters by 27
p = spectral_photons(smld, coarse; spectrum=measured)   # with a spectrum given instead
```

## Several Species in One Sample

An emitter record has no species. A sample with several species is one data set per species, each
simulated with its own fluorophore on the same camera:

```julia
red = GaussianSpectrum(center=0.670, fwhm=0.040)
camera = IdealCamera(64, 64, 0.1)
params = StaticSMLMConfig(nframes=10)

green_dye = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0, spectrum=green)
red_dye   = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0, spectrum=red)
_, info_green = simulate(params; molecule=green_dye, camera=camera)
_, info_red   = simulate(params; molecule=red_dye, camera=camera)
smld_green, smld_red = info_green.smld_model, info_red.smld_model
```

Keep the species apart. SMLMData's `cat_smld` and `merge_smld` keep the first data set's
metadata, so a data set joined from two species can record only the first one's spectrum.
`spectral_photons` and `gen_spectral_images` take the spectrum of a joined data set only when it
is given (`spectral_photons(smld, edges; spectrum=s)`, `gen_spectral_images(psf, smld => s; ...)`).

## The Cube: Pixels by Wavelength

`gen_spectral_images` renders any number of species into a cube of expected photons,
`cube[y, x, bin, frame]`. Each record's photons are divided over the bins by its species'
spectrum, and each bin is imaged through the PSF.

```julia
using MicroscopePSFs

edges = range(0.48, 0.75; length=28)
cube, info = gen_spectral_images(GaussianPSF(0.13), smld_green, smld_red; wavelength_edges=edges)

size(cube)               # (64, 64, 27, 10)
sum(cube; dims=3)        # summed over wavelength: the ordinary image, less the light outside
                         # the bins and in bins cut by min_fraction (see below)
info.n_photons_total     # photons of the selected records, at all wavelengths
```

A data set that records no spectrum, or one to be rendered with another spectrum, is given as a
pair: `gen_spectral_images(psf, smld => spectrum, ...)`. This is how a diffusion simulation or a
hand-built data set is rendered.

The cube holds expected photons, with no noise and no background: an instrument's optics act on
the expected light, and noise belongs on the image the camera finally records. After applying
your optics, use `poisson_noise` or `scmos_noise` (see [Microscope Image Generation](../images.md)).

The keywords `dataset`, `frames`, `support`, `sampling` and `threaded` are those of `gen_images`.
A species adds nothing to a bin that holds less than `min_fraction` of its photons (default
`1e-12`): the far tails of a Gaussian are tiny but never zero, and this keeps them from costing
renders. `min_fraction=0` renders every bin that holds any light.

### A PSF That Follows Wavelength

The first argument can be a function of wavelength (μm) that returns the PSF of a bin. It is
called once per bin with the bin's center wavelength:

```julia
cube, info = gen_spectral_images(smld_green, smld_red; wavelength_edges=edges) do λ
    GaussianPSF(round(0.21 * λ / 1.4; digits=2))   # width in steps of 10 nm
end
info.n_psfs   # 5: the number of different PSFs over the 27 bins
```

Rendering costs one image per frame for each species and each different PSF its spectrum
reaches, not one per bin: bins for which the function returns the same PSF object (`===`) share
the image. A function that changes the PSF in steps coarser than the bins, as above, therefore
costs a few renders, while one that returns a new PSF for every bin costs as many renders as
there are bins. PSFs
that hold arrays (a spline PSF, a pupil-based PSF) are the same object only if the function
returns the one it built before, so build those once and look them up.

### Light from Outside the Pixel Grid

A number given as `support` is the half-width of the square region around each emitter over which
its PSF is computed, as in `gen_images`. An emitter outside the pixel grid still contributes the
part of that region that lies on the grid. For a narrow strip of pixels (a slit, a line scan)
much of the light at the strip's edge comes from emitters just outside it, so pass all the
emitters near the strip, not only those on it. Emitters whose region misses the grid contribute
nothing and cost nothing.

To render a strip of a simulated field, simulate on the whole field and give the strip as the
`camera` to render onto. Build it from explicit pixel edges, which place it in the field:

```julia
field = IdealCamera(512, 512, 0.1)                 # 51.2 μm square
_, info_f = simulate(StaticSMLMConfig(density=2.0, nframes=1); molecule=green_dye, camera=field)

# 8 rows by 512 columns, starting 20 μm up the field
strip = IdealCamera(collect(field.pixel_edges_x), collect(20.0:0.1:20.8))
cube, info = gen_spectral_images(GaussianPSF(0.13), info_f.smld_model;
                                 wavelength_edges=edges, camera=strip, support=1.0)
size(cube)   # (8, 512, 27, 1)
```

Simulating on the strip itself would not do: `simulate` keeps only the molecules on its camera,
so the strip's edge rows would lack the light from outside and come out dimmer. (`IdealCamera`
given pixel-center ranges, as in `IdealCamera(1:512, 201:208, 0.1)`, starts its edges at 0
whatever the ranges; only explicit edges place a camera.)

### Speed

For a strip of 8 by 512 pixels with 541 wavelength bins, 4 species, 10,000 emitters in the field
of which a few hundred are within `support=1.0` of the strip, and 13 different PSFs, one call
takes about 0.06 s on one thread and 0.04 s on 8 threads of a 32-thread workstation. Time grows
with the number of emitters in reach, the number of different PSFs and the number of pixels.

With `threaded=true` and several different PSFs, the PSFs are rendered at the same time, each
PSF object by one thread. This asks more of a PSF type than `gen_images` does, which never runs
two pixel integrations at once: a PSF type of your own whose evaluation or pixel integration
writes to storage shared between calls (its own, shared by several PSF objects, or kept by the
type) needs `threaded=false`. The PSFs of MicroscopePSFs need nothing.

## Writing Your Own Spectrum

A spectrum type needs one method, `emission_fraction(spectrum, lo, hi)`: the fraction of emitted
photons with wavelength `λ` in `lo <= λ < hi`. Everything on this page is built on it, so a
type defined in your own package works wherever the stock ones do.

```julia
using SMLMSim

# A single emission line, as from a calibration lamp
struct LineSpectrum <: AbstractEmissionSpectrum
    wavelength::Float64
end
SMLMSim.emission_fraction(s::LineSpectrum, lo::Real, hi::Real) = Float64(lo <= s.wavelength < hi)

bin_fractions(LineSpectrum(0.6328), [0.60, 0.63, 0.64, 0.70])   # [0.0, 1.0, 0.0]
cube, info = gen_spectral_images(GaussianPSF(0.13), smld_red => LineSpectrum(0.6328); wavelength_edges=edges)
```

The fraction must be between 0 and 1 and add over neighboring bands: the fractions of a set of
bins that tile a range sum to the fraction of the range. That is why the band is half-open: a
line that sits exactly on a bin edge belongs to the bin above the edge and is counted once.
`bin_fractions` refuses a spectrum whose bin fractions are negative or sum to more than 1.

A fluorophore type of your own (a subtype of `Molecule`) declares its spectrum by adding a method
`SMLMSim.emission_spectrum(::MyDye)`; without one it has no spectrum.

## What Is Not Modeled

- Excitation spectra. The excitation efficiency of a species at a laser line is one number,
  which scales its photons.
- A spectrum that changes with a fluorophore's state or in time.
- A species on each emitter record: species are separate data sets.
