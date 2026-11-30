# A species of a sample, and its photons per wavelength bin

"""
    SpectralSample

One species of a sample: a data set paired with what its emitters emit, `smld => spectrum`
or `smld => molecule` (a fluorophore model that has a spectrum, see
[`emission_spectrum`](@ref)). A data set holds one species; a sample with several species
is several pairs, which can be kept in a vector and splatted.
"""
const SpectralSample = Pair{<:SMLD}

# The spectrum of a sample, from the value paired with the data set (a vector of pairs of
# different kinds holds them as Pair{..., Any}, so the value decides, not the pair's type)
_sample_spectrum(sample::SpectralSample) = _emitted(last(sample))
_emitted(spectrum::AbstractEmissionSpectrum) = spectrum
function _emitted(molecule::Molecule)
    spectrum = emission_spectrum(molecule)
    spectrum === nothing &&
        throw(ArgumentError("the $(typeof(molecule)) paired with the data set has no " *
                            "emission spectrum: give it one, or pair the data set with a " *
                            "spectrum"))
    return spectrum
end
_emitted(other) =
    throw(ArgumentError("a data set is paired with an emission spectrum or a molecule, " *
                        "got a $(typeof(other))"))

"""
    spectral_photons(sample, edges) -> Matrix{Float64}

Return the expected photons of each emitter record in each wavelength bin.

`sample` is `smld => spectrum` or `smld => molecule` ([`SpectralSample`](@ref)). Entry
`[i, k]` is `smld.emitters[i].photons` times the fraction of the spectrum in bin `k` (see
[`bin_fractions`](@ref) for `edges`). No noise is drawn.

# Example
```julia
dye = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0,
                   spectrum=GaussianSpectrum(center=0.67, fwhm=0.04))
_, info = simulate(StaticSMLMConfig(nframes=10); molecule=dye)
edges = range(0.60, 0.75; length=31)
p = spectral_photons(info.smld_model => dye, edges)   # n_emitters by 30
```
"""
function spectral_photons(sample::SpectralSample, edges::AbstractVector{<:Real})
    smld = first(sample)
    f = bin_fractions(_sample_spectrum(sample), edges)
    out = Matrix{Float64}(undef, length(smld.emitters), length(f))
    for (i, e) in enumerate(smld.emitters)
        p = Float64(e.photons)
        for k in eachindex(f)
            out[i, k] = p * f[k]
        end
    end
    return out
end
