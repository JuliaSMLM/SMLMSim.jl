# Emission spectra: how a fluorophore's emitted photons are divided over wavelength.
#
# The package reads a spectrum through one function, `emission_fraction`, so a spectrum type
# defined in another package works wherever the stock ones do.

"""
    AbstractEmissionSpectrum

Supertype of emission spectra: how a fluorophore's emitted photons are divided over
wavelength. Wavelengths are in μm, as in MicroscopePSFs. A spectrum is normalized: over all
wavelengths its fraction is 1.

# Interface

One method is required:

    emission_fraction(spectrum, lo, hi) -> Float64

the fraction of emitted photons with wavelength `λ` in `lo <= λ < hi` (μm, `lo <= hi`). The
band is half-open so that bands which tile a range add to the fraction of the range: a
spectrum with all its photons at one wavelength (a line) that sits exactly on a bin edge
belongs to the bin above the edge, and is not counted twice. For a continuous spectrum the
ends make no difference.

[`bin_fractions`](@ref), [`spectral_photons`](@ref) and `gen_spectral_images` are built on
this method, so they accept a spectrum type defined outside SMLMSim:

```julia
struct LineSpectrum <: AbstractEmissionSpectrum
    wavelength::Float64
end
SMLMSim.emission_fraction(s::LineSpectrum, lo::Real, hi::Real) =
    Float64(lo <= s.wavelength < hi)
```

Stock spectra: [`GaussianSpectrum`](@ref), [`TabulatedSpectrum`](@ref).
"""
abstract type AbstractEmissionSpectrum end

"""
    emission_fraction(spectrum, lo, hi) -> Float64

Return the fraction of the photons `spectrum` emits whose wavelength `λ` is in
`lo <= λ < hi` (μm).

The fraction is between 0 and 1, and 1 over all wavelengths; the fractions of bands that
tile a range add to the fraction of the range. This is the one method a spectrum type must
define, see [`AbstractEmissionSpectrum`](@ref).

# Example
```jldoctest
julia> green = GaussianSpectrum(center=0.520, fwhm=0.035);

julia> round(emission_fraction(green, 0.50, 0.54); digits=4)
0.8216

julia> emission_fraction(green, -Inf, Inf)
1.0
```
"""
function emission_fraction end

# A vector of Float64 with indices from 1, whatever the number type and indexing of `values`
function _float_vector(values::AbstractVector{<:Real})
    out = Vector{Float64}(undef, length(values))
    for (i, x) in enumerate(values)
        out[i] = x
    end
    return out
end

function _check_band(lo::Real, hi::Real)
    lo <= hi ||
        throw(ArgumentError("a wavelength band needs lo <= hi (μm), got lo = $lo, " *
                            "hi = $hi"))
    return nothing
end

# The standard deviation of a Gaussian with full width at half maximum 1
const _FWHM_TO_SIGMA = 1 / (2 * sqrt(2 * log(2)))

"""
    GaussianSpectrum(; center, fwhm)

Emission spectrum that is Gaussian in wavelength.

The Gaussian is normalized over the whole wavelength axis, so one as wide as its center
wavelength would put photons below zero wavelength; emission spectra are much narrower.

# Fields
- `center::Float64`: wavelength of the peak, μm
- `fwhm::Float64`: full width at half maximum, μm

# Example
```jldoctest
julia> green = GaussianSpectrum(center=0.520, fwhm=0.035)
GaussianSpectrum(center=0.52 μm, fwhm=0.035 μm)

julia> emission_fraction(green, 0.520, Inf)
0.5
```
"""
struct GaussianSpectrum <: AbstractEmissionSpectrum
    center::Float64
    fwhm::Float64
    function GaussianSpectrum(center::Real, fwhm::Real)
        # Checked as stored: a value finite in its own type can overflow or vanish as
        # Float64
        c, w = Float64(center), Float64(fwhm)
        isfinite(c) && c > 0 ||
            throw(ArgumentError("center must be finite and positive as Float64 (μm), " *
                                "got $center"))
        isfinite(w) && w * _FWHM_TO_SIGMA > 0 ||
            throw(ArgumentError("fwhm must be finite and positive as Float64 (μm), " *
                                "got $fwhm"))
        return new(c, w)
    end
end
GaussianSpectrum(; center::Real, fwhm::Real) = GaussianSpectrum(center, fwhm)

function emission_fraction(s::GaussianSpectrum, lo::Real, hi::Real)
    _check_band(lo, hi)
    d = Normal(s.center, s.fwhm * _FWHM_TO_SIGMA)
    # Above the peak the difference is taken between the upper tails, which keeps a weak
    # band far out in the red tail from rounding to zero
    fraction = lo >= s.center ? ccdf(d, lo) - ccdf(d, hi) : cdf(d, hi) - cdf(d, lo)
    return Float64(fraction)
end

function Base.show(io::IO, s::GaussianSpectrum)
    print(io, "GaussianSpectrum(center=$(s.center) μm, fwhm=$(s.fwhm) μm)")
end

"""
    TabulatedSpectrum(; wavelength, intensity)

Emission spectrum from a sampled curve, such as a measured spectrum.

The curve is linear between samples and zero outside the sampled range. It is normalized on
construction, so the units of `intensity` do not matter. Wavelengths and intensities are
used as `Float64`; the inputs are copied. Two spectra with the same samples are `==`.

# Fields
- `wavelength::Vector{Float64}`: sample wavelengths, μm, strictly increasing
- `intensity::Vector{Float64}`: photons per unit wavelength at the samples, normalized so
  that the curve integrates to 1 over wavelength

The fields are for reading; build a new spectrum for other values.

# Example
```jldoctest
julia> s = TabulatedSpectrum(wavelength=[0.5, 0.6, 0.7], intensity=[0.0, 40.0, 0.0])
TabulatedSpectrum(3 samples, 0.5 to 0.7 μm)

julia> emission_fraction(s, 0.5, 0.6)
0.5
```
"""
struct TabulatedSpectrum <: AbstractEmissionSpectrum
    wavelength::Vector{Float64}
    intensity::Vector{Float64}
    function TabulatedSpectrum(wavelength::AbstractVector{<:Real},
                               intensity::AbstractVector{<:Real})
        n = length(wavelength)
        n == length(intensity) ||
            throw(ArgumentError("wavelength and intensity must have the same length, got " *
                                "$n and $(length(intensity))"))
        n >= 2 ||
            throw(ArgumentError("a tabulated spectrum needs at least 2 samples, got $n"))
        w = _float_vector(wavelength)
        v = _float_vector(intensity)
        all(isfinite, w) && w[1] > 0 ||
            throw(ArgumentError("wavelengths must be finite and positive as Float64 (μm)"))
        all(i -> w[i] < w[i+1], 1:n-1) ||
            throw(ArgumentError("wavelengths must be strictly increasing as Float64"))
        all(x -> isfinite(x) && x >= 0, v) ||
            throw(ArgumentError("intensities must be finite and not negative as Float64"))
        peak = maximum(v)
        peak > 0 ||
            throw(ArgumentError("the spectrum needs a positive area: every intensity is " *
                                "0 as Float64"))
        v ./= peak   # to the peak first: the area of a curve of very large values is finite
        area = sum((w[i+1] - w[i]) * (v[i] + v[i+1]) / 2 for i in 1:n-1)
        isfinite(area) && area > 0 ||
            throw(ArgumentError("the spectrum must have a positive, finite area"))
        v ./= area
        all(isfinite, v) ||
            throw(ArgumentError("the normalized spectrum is not finite as Float64: its " *
                                "wavelength range is too narrow"))
        v .+= 0.0   # -0.0 becomes 0.0, so that spectra that are == also hash alike
        return new(w, v)
    end
end
TabulatedSpectrum(; wavelength::AbstractVector{<:Real}, intensity::AbstractVector{<:Real}) =
    TabulatedSpectrum(wavelength, intensity)

Base.:(==)(a::TabulatedSpectrum, b::TabulatedSpectrum) =
    a.wavelength == b.wavelength && a.intensity == b.intensity
Base.hash(s::TabulatedSpectrum, h::UInt) =
    hash(s.intensity, hash(s.wavelength, hash(:TabulatedSpectrum, h)))

# The curve at x within segment i (between samples i and i+1)
function _segment_value(s::TabulatedSpectrum, i::Int, x::Float64)
    w, v = s.wavelength, s.intensity
    return v[i] + (v[i+1] - v[i]) * ((x - w[i]) / (w[i+1] - w[i]))
end

# The band is integrated piece by piece (the exact integral of the piecewise-linear curve),
# not as a difference of cumulative integrals, so a weak band keeps its relative accuracy
function emission_fraction(s::TabulatedSpectrum, lo::Real, hi::Real)
    _check_band(lo, hi)
    w = s.wavelength
    a = max(Float64(lo), w[1])
    b = min(Float64(hi), w[end])
    a < b || return 0.0
    a == w[1] && b == w[end] && return 1.0
    i = min(searchsortedlast(w, a), length(w) - 1)
    total = 0.0
    x = a
    while x < b
        stop = min(w[i+1], b)
        total += (stop - x) * (_segment_value(s, i, x) + _segment_value(s, i, stop)) / 2
        x = stop
        i += 1
    end
    return min(total, 1.0)
end

function Base.show(io::IO, s::TabulatedSpectrum)
    n, lo, hi = length(s.wavelength), s.wavelength[1], s.wavelength[end]
    print(io, "TabulatedSpectrum($n samples, $lo to $hi μm)")
end

# Wavelength bin edges as the Float64 values every function works in, checked
function _wavelength_edges(edges::AbstractVector{<:Real})
    e = _float_vector(edges)
    length(e) >= 2 ||
        throw(ArgumentError("wavelength edges need at least 2 values, got $(length(e))"))
    all(isfinite, e) && first(e) > 0 ||
        throw(ArgumentError("wavelength edges must be finite and positive as Float64 (μm)"))
    all(k -> e[k] < e[k+1], 1:length(e)-1) ||
        throw(ArgumentError("wavelength edges must be strictly increasing as Float64"))
    return e
end

"""
    bin_fractions(spectrum, edges) -> Vector{Float64}

Return the fraction of the photons `spectrum` emits that falls in each wavelength bin.

`edges` are the bin edges in μm, strictly increasing and not necessarily evenly spaced; they
are used as `Float64`. Bin `k` holds the wavelengths from `edges[k]` up to `edges[k+1]`, so
the result has `length(edges) - 1` entries. It sums to 1 when the bins cover the spectrum
and to less when part of the spectrum lies outside them.

# Example
```jldoctest
julia> s = TabulatedSpectrum(wavelength=[0.5, 0.75, 1.0], intensity=[0.0, 1.0, 0.0]);

julia> bin_fractions(s, [0.25, 0.75, 0.875, 1.25])
3-element Vector{Float64}:
 0.5
 0.375
 0.125
```
"""
bin_fractions(spectrum::AbstractEmissionSpectrum, edges::AbstractVector{<:Real}) =
    _bin_fractions(spectrum, _wavelength_edges(edges))

# The fractions for edges already converted and checked by _wavelength_edges
function _bin_fractions(spectrum::AbstractEmissionSpectrum, e::Vector{Float64})
    f = Float64[emission_fraction(spectrum, e[k], e[k+1]) for k in 1:length(e)-1]
    all(x -> isfinite(x) && x >= 0, f) ||
        throw(ArgumentError("emission_fraction of $(typeof(spectrum)) returned a value " *
                            "that is negative or not finite"))
    total = sum(f)
    total <= 1 + 1e-8 ||
        throw(ArgumentError("the bin fractions of $(typeof(spectrum)) sum to $total: a " *
                            "spectrum's fraction over all wavelengths is 1"))
    return f
end

"""
    emission_spectrum(molecule::Molecule) -> Union{Nothing, AbstractEmissionSpectrum}

Return the emission spectrum of a fluorophore model, or `nothing` when it has none.

A `Molecule` type defined outside SMLMSim declares its spectrum by adding a method.
"""
function emission_spectrum end
