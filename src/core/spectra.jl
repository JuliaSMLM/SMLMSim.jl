# Emission spectra: how a fluorophore's emitted photons are divided over wavelength.
#
# The package reads a spectrum through one function, `emission_fraction`, so a spectrum type
# defined in another package works wherever the stock ones do.

"""
    AbstractEmissionSpectrum

The emission spectrum of a fluorophore: how its emitted photons are divided over wavelength.
Wavelengths are in μm, as in MicroscopePSFs. A spectrum is normalized: over all wavelengths its
fraction is 1.

# Interface

One method is required:

    emission_fraction(spectrum, lo, hi) -> Float64

the fraction of emitted photons with wavelength in `[lo, hi]` (μm, `lo <= hi`).
[`bin_fractions`](@ref), [`spectral_photons`](@ref) and `gen_spectral_images` are built on it, so
they accept a spectrum type defined outside SMLMSim:

```julia
struct LineSpectrum <: AbstractEmissionSpectrum
    wavelength::Float64
end
SMLMSim.emission_fraction(s::LineSpectrum, lo::Real, hi::Real) = Float64(lo <= s.wavelength < hi)
```

Stock spectra: [`GaussianSpectrum`](@ref), [`TabulatedSpectrum`](@ref).
"""
abstract type AbstractEmissionSpectrum end

"""
    emission_fraction(spectrum, lo, hi) -> Float64

The fraction of the photons `spectrum` emits whose wavelength is in `[lo, hi]` (μm). Between 0
and 1; 1 over all wavelengths. The one method a spectrum type must define, see
[`AbstractEmissionSpectrum`](@ref).
"""
function emission_fraction end

function _check_band(lo::Real, hi::Real)
    lo <= hi || throw(ArgumentError("a wavelength band needs lo <= hi (μm), got lo = $lo, hi = $hi"))
    return nothing
end

"""
    GaussianSpectrum(; center, fwhm)

An emission spectrum that is Gaussian in wavelength, with its peak at `center` and full width at
half maximum `fwhm`, both in μm.

# Example
```julia
green = GaussianSpectrum(center=0.520, fwhm=0.035)
emission_fraction(green, 0.50, 0.54)   # about 0.82
```
"""
struct GaussianSpectrum <: AbstractEmissionSpectrum
    center::Float64
    fwhm::Float64
    function GaussianSpectrum(center::Real, fwhm::Real)
        isfinite(center) && center > 0 ||
            throw(ArgumentError("center must be finite and positive (μm), got $center"))
        isfinite(fwhm) && fwhm > 0 ||
            throw(ArgumentError("fwhm must be finite and positive (μm), got $fwhm"))
        return new(Float64(center), Float64(fwhm))
    end
end
GaussianSpectrum(; center::Real, fwhm::Real) = GaussianSpectrum(center, fwhm)

# The standard deviation of a Gaussian with full width at half maximum 1
const _FWHM_TO_SIGMA = 1 / (2 * sqrt(2 * log(2)))

function emission_fraction(s::GaussianSpectrum, lo::Real, hi::Real)
    _check_band(lo, hi)
    d = Normal(s.center, s.fwhm * _FWHM_TO_SIGMA)
    return cdf(d, hi) - cdf(d, lo)
end

function Base.show(io::IO, s::GaussianSpectrum)
    print(io, "GaussianSpectrum(center=$(s.center) μm, fwhm=$(s.fwhm) μm)")
end

"""
    TabulatedSpectrum(; wavelength, intensity)

An emission spectrum from a sampled curve, such as a measured spectrum: `intensity` (any units,
photons per unit wavelength) at the increasing `wavelength` values (μm). The curve is linear
between samples and zero outside the sampled range, and is normalized on construction, so
`spectrum.intensity` integrates to 1 over wavelength. The inputs are copied.

# Example
```julia
s = TabulatedSpectrum(wavelength=[0.50, 0.52, 0.56, 0.62], intensity=[0.0, 1.0, 0.4, 0.0])
emission_fraction(s, 0.50, 0.52)   # the share of the rising edge
```
"""
struct TabulatedSpectrum <: AbstractEmissionSpectrum
    wavelength::Vector{Float64}
    intensity::Vector{Float64}   # normalized: integrates to 1 over wavelength
    cumulative::Vector{Float64}  # the integral of intensity from wavelength[1] to each sample
    function TabulatedSpectrum(wavelength::AbstractVector{<:Real}, intensity::AbstractVector{<:Real})
        n = length(wavelength)
        n == length(intensity) ||
            throw(ArgumentError("wavelength and intensity must have the same length, got $n and $(length(intensity))"))
        n >= 2 || throw(ArgumentError("a tabulated spectrum needs at least 2 samples, got $n"))
        w = collect(Float64, wavelength)
        v = collect(Float64, intensity)
        all(isfinite, w) && w[1] > 0 ||
            throw(ArgumentError("wavelengths must be finite and positive (μm)"))
        all(i -> w[i] < w[i+1], 1:n-1) ||
            throw(ArgumentError("wavelengths must be strictly increasing"))
        all(x -> isfinite(x) && x >= 0, v) ||
            throw(ArgumentError("intensities must be finite and not negative"))
        c = zeros(Float64, n)
        for i in 1:n-1
            c[i+1] = c[i] + (w[i+1] - w[i]) * (v[i] + v[i+1]) / 2
        end
        total = c[n]
        isfinite(total) && total > 0 ||
            throw(ArgumentError("the spectrum must have a positive, finite area, got $total"))
        v ./= total
        c ./= total
        c[n] = 1.0
        return new(w, v, c)
    end
end
TabulatedSpectrum(; wavelength::AbstractVector{<:Real}, intensity::AbstractVector{<:Real}) =
    TabulatedSpectrum(wavelength, intensity)

# Two spectra built from the same samples are the same spectrum
Base.:(==)(a::TabulatedSpectrum, b::TabulatedSpectrum) =
    a.wavelength == b.wavelength && a.intensity == b.intensity
Base.hash(s::TabulatedSpectrum, h::UInt) = hash(s.intensity, hash(s.wavelength, hash(:TabulatedSpectrum, h)))

# The fraction emitted below wavelength x: the exact integral of the piecewise-linear curve
function _cumulative(s::TabulatedSpectrum, x::Real)
    w = s.wavelength
    x <= w[1] && return 0.0
    x >= w[end] && return 1.0
    i = searchsortedlast(w, x)
    t = x - w[i]
    vx = s.intensity[i] + (s.intensity[i+1] - s.intensity[i]) * (t / (w[i+1] - w[i]))
    return min(s.cumulative[i] + t * (s.intensity[i] + vx) / 2, s.cumulative[i+1])
end

function emission_fraction(s::TabulatedSpectrum, lo::Real, hi::Real)
    _check_band(lo, hi)
    return max(_cumulative(s, hi) - _cumulative(s, lo), 0.0)
end

function Base.show(io::IO, s::TabulatedSpectrum)
    print(io, "TabulatedSpectrum($(length(s.wavelength)) samples, $(s.wavelength[1]) to $(s.wavelength[end]) μm)")
end

"""
    bin_fractions(spectrum, edges) -> Vector{Float64}

The fraction of the photons `spectrum` emits that falls in each wavelength bin. `edges` are the
bin edges in μm, strictly increasing; they need not be evenly spaced. Bin `k` is
`[edges[k], edges[k+1]]`, so the result has `length(edges) - 1` entries. It sums to 1 when the
bins cover the spectrum and to less when part of the spectrum lies outside them.

# Example
```julia
edges = range(0.50, 0.85; length=542)
f = bin_fractions(GaussianSpectrum(center=0.60, fwhm=0.04), edges)
sum(f)   # close to 1: the grid covers the spectrum
```
"""
function bin_fractions(spectrum::AbstractEmissionSpectrum, edges::AbstractVector{<:Real})
    n = length(edges)
    n >= 2 || throw(ArgumentError("wavelength edges need at least 2 values, got $n"))
    all(isfinite, edges) && first(edges) > 0 ||
        throw(ArgumentError("wavelength edges must be finite and positive (μm)"))
    all(k -> edges[k] < edges[k+1], firstindex(edges):lastindex(edges)-1) ||
        throw(ArgumentError("wavelength edges must be strictly increasing"))
    i0 = firstindex(edges)
    f = Float64[emission_fraction(spectrum, edges[i0+k-1], edges[i0+k]) for k in 1:n-1]
    all(x -> isfinite(x) && x >= 0, f) ||
        throw(ArgumentError("emission_fraction of $(typeof(spectrum)) returned a value that is negative or not finite"))
    total = sum(f)
    total <= 1 + 1e-8 ||
        throw(ArgumentError("the bin fractions of $(typeof(spectrum)) sum to $total: a spectrum's fraction over all wavelengths is 1"))
    return f
end

"""
    emission_spectrum(molecule::Molecule) -> Union{Nothing, AbstractEmissionSpectrum}
    emission_spectrum(smld::SMLD) -> Union{Nothing, AbstractEmissionSpectrum}

The emission spectrum of a fluorophore model, or the one recorded in a simulated data set's
`metadata["emission_spectrum"]`; `nothing` when there is none. A `Molecule` type defined outside
SMLMSim declares its spectrum by adding a method.
"""
function emission_spectrum end

function emission_spectrum(smld::SMLD)
    s = get(smld.metadata, "emission_spectrum", nothing)
    s === nothing || s isa AbstractEmissionSpectrum ||
        throw(ArgumentError("metadata[\"emission_spectrum\"] holds a $(typeof(s)), not an emission spectrum"))
    return s
end

# The spectrum to use for a data set: the one given, else the one recorded in it
function _spectrum_of(smld::SMLD, spectrum)
    spectrum === nothing || return spectrum
    s = emission_spectrum(smld)
    s === nothing &&
        throw(ArgumentError("the data set records no emission spectrum: simulate it with a molecule that has one, or give the spectrum"))
    return s
end

"""
    spectral_photons(smld, edges; spectrum=nothing) -> Matrix{Float64}

The expected photons of each emitter record in each wavelength bin: entry `[i, k]` is
`smld.emitters[i].photons` times the fraction of the spectrum in bin `k` (see
[`bin_fractions`](@ref) for `edges`). No noise is drawn.

`spectrum` defaults to the one recorded in the data set (`emission_spectrum(smld)`), which the
static `simulate` and `kinetic_model` record when the molecule has a spectrum.

# Example
```julia
dye = GenericFluor(photons=1e4, spectrum=GaussianSpectrum(center=0.67, fwhm=0.04))
smld, _ = simulate(StaticSMLMConfig(); molecule=dye)
p = spectral_photons(smld, range(0.60, 0.75; length=31))   # n_emitters by 30
```
"""
function spectral_photons(smld::SMLD, edges::AbstractVector{<:Real};
                          spectrum::Union{Nothing,AbstractEmissionSpectrum}=nothing)
    f = bin_fractions(_spectrum_of(smld, spectrum), edges)
    out = Matrix{Float64}(undef, length(smld.emitters), length(f))
    for (i, e) in enumerate(smld.emitters)
        p = Float64(e.photons)
        for k in eachindex(f)
            out[i, k] = p * f[k]
        end
    end
    return out
end
