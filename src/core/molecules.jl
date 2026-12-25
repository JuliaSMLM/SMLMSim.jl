"""
    Molecule

Abstract type for representing photophysical properties of a molecule.

This is the most general type of luminescent or scattering single molecule.
Inherited types will define the properties of specific classes of molecules.
"""
abstract type Molecule end

"""
    GenericFluor <: Molecule

Defines a fluorophore with photophysical properties.

Positional construction preserves the floating point types. `intensity_trace` promotes the
rate matrix and simulation time to a common floating point type when building the chain.
Through 0.7.3 a Float32 rate matrix with a Float64 time failed with a method error.
A negative or NaN rate between two states throws `ArgumentError`; through 0.7.4 it was taken as 0.

# Fields
- `γ::AbstractFloat`: Photon emission rate in Hz. Default: 1e5
- `q::Array{<:AbstractFloat}`: Rate matrix where q[i,j] for i≠j is the transition rate from state i to j,
  and q[i,i] is the negative exit rate from state i. Default: standard 2-state model with
  on->off rate of 50Hz and off->on rate of 1e-2Hz
- `spectrum::Union{Nothing, AbstractEmissionSpectrum}`: Emission spectrum, or `nothing`
  (default) for a fluorophore without one. It does not change blinking or photon counts;
  `spectral_photons` and `gen_spectral_images` use it to divide photons over wavelength.

# Examples
```julia
# Create a fluorophore with default parameters (using the 2-state keyword constructor)
fluor = GenericFluor()

# Create a fluorophore with custom parameters using the positional constructor
fluor = GenericFluor(1e5, [-50.0 50.0; 1e-2 -1e-2])

# Create a fluorophore using the 2-state keyword constructor
fluor = GenericFluor(; photons=1e5, k_off=10.0, k_on=1e-1)

# Give it an emission spectrum
fluor = GenericFluor(; photons=1e5, spectrum=GaussianSpectrum(center=0.67, fwhm=0.04))

# Any rate matrix by keyword: on, a short off state and a long-lived dark state
Q = [-60.0 50.0 10.0; 5.0 -5.0 0.0; 0.1 0.0 -0.1]
fluor = GenericFluor(; photons=1e5, q=Q, spectrum=GaussianSpectrum(center=0.67, fwhm=0.04))
```
"""
struct GenericFluor <: Molecule
    γ::AbstractFloat
    q::Array{<:AbstractFloat}
    spectrum::Union{Nothing,AbstractEmissionSpectrum}

    function GenericFluor(γ, q, spectrum)
        q isa AbstractMatrix && _check_rates(q)
        return new(γ, q, spectrum)
    end
end

# The two-argument form, as before the spectrum field: no spectrum. Its arguments are
# converted as the default constructor converts them, so an integer rate is accepted.
GenericFluor(γ, q) = GenericFluor(γ, q, nothing)

emission_spectrum(::Molecule) = nothing
emission_spectrum(fluor::GenericFluor) = fluor.spectrum

# The default of the keywords k_off and k_on, so that the constructor can tell a rate that
# was given from one that was not
struct _RateNotGiven end

# The floating point type that rates, and any other numbers given (a time), promote to: the
# one rule for the fluorophore and the blinking chain. An ArgumentError when it is not a
# concrete floating point type (a number type whose `float` is itself, say).
function _rate_float_type(q::AbstractArray{<:Real}, others::Real...)
    S = isconcretetype(eltype(q)) ? eltype(q) :
        mapreduce(typeof, promote_type, q; init=Union{})
    T = float(promote_type(S, map(typeof, others)...))
    T <: AbstractFloat && isconcretetype(T) ||
        throw(ArgumentError("rates of type $S with $(join(map(typeof, others), ", ")) " *
                            "have no common floating point type to simulate in (got $T)"))
    return T
end

# `x` in the floating point type `T`; an ArgumentError when a finite `x` does not fit
function _in_float_type(::Type{T}, x::Real, what::AbstractString) where {T<:AbstractFloat}
    y = T(x)
    isfinite(x) && !isfinite(y) && throw(ArgumentError("$what $x does not fit in $T"))
    return y
end

# A rate matrix as the dense matrix of one floating point type that the kinetic model needs,
# from any square matrix of reals (mixed number types, any indexing)
function _rate_matrix(q::AbstractMatrix{<:Real}, ::Type{T}=_rate_float_type(q)) where {T}
    n = size(q, 1)
    n == size(q, 2) && n >= 1 ||
        throw(ArgumentError("the rate matrix q must be square, got size $(size(q))"))
    out = Matrix{T}(undef, n, n)
    for (k, rate) in enumerate(q)   # in iteration order, so any indexing works
        out[k] = _in_float_type(T, rate, "the rate")
    end
    return out
end


"""
    GenericFluor(; photons=1e5, k_off=50.0, k_on=1e-2, spectrum=nothing)
    GenericFluor(; photons=1e5, q, spectrum=nothing)

Create a fluorophore: a two-state (on/off) one from its two rates, or one with any number of
states from its rate matrix `q`.

# Arguments
- `photons::Real`: Photon emission rate in photons/s
- `k_off::Real`: Off-switching rate (on→off) in s⁻¹ (default 50.0)
- `k_on::Real`: On-switching rate (off→on) in s⁻¹ (default 1e-2)
- `q::AbstractMatrix{<:Real}`: Rate matrix in s⁻¹, square: `q[i, j]` for i≠j is the rate
  from state i to state j, and `q[i, i]` the negative exit rate of state i. State 1 emits.
  Given instead of `k_off` and `k_on`; giving both throws `ArgumentError`.
- `spectrum::Union{Nothing, AbstractEmissionSpectrum}`: Emission spectrum (default: none)

# Details
With `k_off` and `k_on` the fluorophore has a 2-state model: state 1 is the on (bright)
state, state 2 the off (dark) state, and the rate matrix is `q = [-k_off k_off; k_on -k_on]`.
`AbstractFloat` keyword values retain their types and precision. Only
non-float reals (such as integers and rationals) are converted to Float64; the rate matrix
uses normal numeric promotion. Through 0.7.3 these keywords required `AbstractFloat`
values, so valid integer values such as `photons=10000` threw a type error.

Note: k_on and k_off are transition rates (1/s), not duty cycle fractions.
The duty cycle (fraction of time in ON state) is k_on/(k_on + k_off).
For typical dSTORM, k_on << k_off gives low duty cycle (mostly dark, brief blinks).
"""
function GenericFluor(;
    photons::Real=1e5,
    k_off::Union{_RateNotGiven,Real}=_RateNotGiven(),
    k_on::Union{_RateNotGiven,Real}=_RateNotGiven(),
    q::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
    spectrum::Union{Nothing,AbstractEmissionSpectrum}=nothing
)
    photons = photons isa AbstractFloat ? photons : Float64(photons)
    if q !== nothing
        k_off isa _RateNotGiven && k_on isa _RateNotGiven ||
            throw(ArgumentError("give the rate matrix q, or k_off and k_on, not both"))
        return GenericFluor(photons, _rate_matrix(q), spectrum)
    end
    k_off = k_off isa _RateNotGiven ? 50.0 : k_off isa AbstractFloat ? k_off : Float64(k_off)
    k_on = k_on isa _RateNotGiven ? 1e-2 : k_on isa AbstractFloat ? k_on : Float64(k_on)
    # Create rate matrix for 2-state system
    q2 = [-k_off k_off; k_on -k_on]

    return GenericFluor(photons, q2, spectrum)
end

function Base.show(io::IO, fluor::GenericFluor)
    n_states = size(fluor.q, 1)
    print(io, "GenericFluor($(n_states) states, γ=$(fluor.γ) Hz)")
end

function Base.show(io::IO, ::MIME"text/plain", fluor::GenericFluor)
    n_states = size(fluor.q, 1)
    println(io, "GenericFluor with $n_states states:")
    println(io, "  Photon emission rate (γ) = $(fluor.γ) Hz")
    println(io, "  Rate matrix (q):")
    
    # Format the rate matrix with aligned columns
    for i in 1:n_states
        print(io, "    ")
        for j in 1:n_states
            val = fluor.q[i, j]
            # Format the rate value with appropriate precision
            val_str = abs(val) < 0.01 ? @sprintf("%.2e", val) : @sprintf("%.3f", val)
            print(io, lpad(val_str, 10))
        end
        if i < n_states
            println(io)
        end
    end
    if fluor.spectrum !== nothing
        print(io, "\n  Emission spectrum = ", fluor.spectrum)
    end
end