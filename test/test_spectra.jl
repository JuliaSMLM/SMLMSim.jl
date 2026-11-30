# Emission spectra: the spectrum types, the spectrum on a fluorophore, photons per
# wavelength bin and the (x, y, wavelength) cube.

using SMLMSim, Test, Distributions, MicroscopePSFs, Random

# A spectrum, molecules and a data set type defined as another package would define them:
# subtypes of SMLMSim's abstract types with methods added to SMLMSim's functions.
module OutsideSpectra
using SMLMSim
struct LineSpectrum <: AbstractEmissionSpectrum
    wavelength::Float64
end
SMLMSim.emission_fraction(s::LineSpectrum, lo::Real, hi::Real) =
    Float64(lo <= s.wavelength < hi)

# Not normalized: it claims every band holds all the photons
struct Greedy <: AbstractEmissionSpectrum end
SMLMSim.emission_fraction(::Greedy, lo::Real, hi::Real) = 1.0

struct Negative <: AbstractEmissionSpectrum end
SMLMSim.emission_fraction(::Negative, lo::Real, hi::Real) = -0.1

# A data set type without a metadata field
struct BareSMLD{E} <: SMLMSim.SMLMData.SMLD
    emitters::Vector{E}
    camera::SMLMSim.SMLMData.AbstractCamera
    n_frames::Int
    n_datasets::Int
end

# An array indexed from 0, as an offset array of another package is
struct ZeroBased{T,N} <: AbstractArray{T,N}
    values::Array{T,N}
end
Base.size(z::ZeroBased) = size(z.values)
Base.axes(z::ZeroBased) = map(n -> 0:(n-1), size(z.values))
Base.getindex(z::ZeroBased{T,N}, i::Vararg{Int,N}) where {T,N} = z.values[(i .+ 1)...]

struct PlainDye <: Molecule end
struct LampDye <: Molecule end
SMLMSim.emission_spectrum(::LampDye) = LineSpectrum(0.605)
end
using .OutsideSpectra:
    LineSpectrum, Greedy, Negative, PlainDye, LampDye, BareSMLD, ZeroBased

# PSFs that watch how they are used. Each takes over the pixel integration that
# gen_spectral_images calls.
module WatchedPSFs
using SMLMSim, MicroscopePSFs
import MicroscopePSFs: integrate_pixels
using SMLMSim.SMLMData: AbstractCamera, AbstractEmitter

# Counts its renders
struct Counting <: MicroscopePSFs.AbstractPSF
    inner::GaussianPSF{Float64}
    renders::Base.RefValue{Int}
end
Counting(σ) = Counting(GaussianPSF(σ), Ref(0))
function integrate_pixels(p::Counting, camera::AbstractCamera,
    emitters::Vector{<:AbstractEmitter}; kwargs...)
    p.renders[] += 1
    return integrate_pixels(p.inner, camera, emitters; kwargs...)
end

# Returns an image of the wrong shape
struct WrongShape <: MicroscopePSFs.AbstractPSF end
integrate_pixels(::WrongShape, camera::AbstractCamera, emitters::Vector{<:AbstractEmitter};
    kwargs...) =
    zeros(length(camera.pixel_edges_x) - 1, length(camera.pixel_edges_y) - 1)
end
using .WatchedPSFs: Counting, WrongShape

sp_emitter(x, y, photons; frame = 1, dataset = 1, id = 1) =
    Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0;
        frame = frame, dataset = dataset, track_id = id, id = id)
sp_smld(emitters, camera; n_frames = 1, n_datasets = 1) =
    BasicSMLD(emitters, camera, n_frames, n_datasets, Dict{String,Any}())
sp_message(f) =
    try
        f()
        ""
    catch e
        e isa ArgumentError ? e.msg : rethrow()
    end
sp_cube(args...; kwargs...) = first(gen_spectral_images(args...; kwargs...))
# A dye that is always on (run with state1=1)
sp_on(spectrum) =
    GenericFluor(photons = 1e4, q = [-1e-12 1e-12; 1.0 -1.0], spectrum = spectrum)

# The threaded render, as a program for a Julia process with several threads. The test
# process often has one thread (Pkg.test's default), where the threaded path is never taken.
const SP_THREADED_PROGRAM = raw"""
using SMLMSim, MicroscopePSFs, Random
import MicroscopePSFs: integrate_pixels
using SMLMSim.SMLMData: AbstractCamera, AbstractEmitter
Threads.nthreads() >= 2 || error("this process has one thread")

struct Watched <: MicroscopePSFs.AbstractPSF
    inner::GaussianPSF{Float64}
    renders::Threads.Atomic{Int}
    busy::Threads.Atomic{Int}
    overlaps::Threads.Atomic{Int}
end
Watched(σ) = Watched(GaussianPSF(σ), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0),
                     Threads.Atomic{Int}(0))
# Renders running at this moment over all the watched PSFs, and the most there were at once
const RUNNING = Threads.Atomic{Int}(0)
const MOST = Threads.Atomic{Int}(0)
function integrate_pixels(p::Watched, camera::AbstractCamera,
                          emitters::Vector{<:AbstractEmitter}; kwargs...)
    Threads.atomic_add!(p.busy, 1) == 0 || Threads.atomic_add!(p.overlaps, 1)
    Threads.atomic_add!(p.renders, 1)
    Threads.atomic_max!(MOST, Threads.atomic_add!(RUNNING, 1) + 1)
    sleep(0.001)
    image = integrate_pixels(p.inner, camera, emitters; kwargs...)
    Threads.atomic_sub!(RUNNING, 1)
    Threads.atomic_sub!(p.busy, 1)
    return image
end
struct Failing <: MicroscopePSFs.AbstractPSF end
integrate_pixels(::Failing, camera::AbstractCamera, emitters::Vector{<:AbstractEmitter};
                 kwargs...) = throw(DomainError(0.0, "this PSF fails"))
struct ThrowsNothing <: MicroscopePSFs.AbstractPSF end
integrate_pixels(::ThrowsNothing, camera::AbstractCamera,
                 emitters::Vector{<:AbstractEmitter}; kwargs...) = throw(nothing)

rng = Xoshiro(5)
cam = IdealCamera(64, 16, 0.1)
records(n, frames) =
    [Emitter2DFit{Float64}(6.4 * rand(rng), 3.0 * rand(rng) - 0.7, 1000.0, 0.0, 0.0, 0.0,
                           0.0, 0.0; frame=rand(rng, 1:frames), dataset=1, track_id=i, id=i)
     for i in 1:n]
species = [BasicSMLD(records(120, 6), cam, 6, 1, Dict{String,Any}()) =>
           GaussianSpectrum(center=c, fwhm=0.05) for c in (0.55, 0.62, 0.70)]
edges = collect(range(0.50, 0.80; length=61))
widths = [round(0.2 * (edges[k] + edges[k+1]) / 2; digits=2) for k in 1:60]
n_widths = length(unique(widths))
n_widths >= 4 || error("the check needs several PSFs")
render(psf; kwargs...) = first(gen_spectral_images(psf, species...; wavelength_edges=edges,
                                                   support=0.8, kwargs...))

# Many PSFs, several frames, three species: threaded equals unthreaded, repeatedly
plain = λ -> GaussianPSF(round(0.2 * λ; digits=2))
reference = render(plain; threaded=false)
for _ in 1:3
    render(plain; threaded=true) == reference ||
        error("the threaded cube differs from the unthreaded one")
end

# A PSF of another kind that follows wavelength, an Airy pattern in steps of 20 nm
airy_psfs = Dict(n => AiryPSF(1.4, 0.02n) for n in 25:40)
airy = λ -> airy_psfs[round(Int, λ / 0.02)]
render(airy; threaded=true) == render(airy; threaded=false) ||
    error("the threaded cube through Airy PSFs differs from the unthreaded one")

# No PSF object is used by two renders at once; different PSFs do render at the same time;
# each renders once per frame and species
watched = Dict(w => Watched(w) for w in unique(widths))
cube = render(λ -> watched[round(0.2 * λ; digits=2)]; threaded=true, min_fraction=0)
cube == render(plain; threaded=false, min_fraction=0) ||
    error("the cube through the watched PSFs differs")
all(p -> p.overlaps[] == 0, values(watched)) ||
    error("a PSF object was used by two renders at once")
MOST[] >= 2 || error("the different PSFs were never rendered at the same time: the " *
                     "threaded path was not taken")
all(p -> p.renders[] == 18, values(watched)) ||
    error("renders per PSF: $(sort([p.renders[] for p in values(watched)])), expected 18")

# One PSF over many frames: also never two renders at once
single = Watched(0.13)
render(single; threaded=true)
single.overlaps[] == 0 && single.renders[] == 18 ||
    error("one PSF: $(single.overlaps[]) overlaps, $(single.renders[]) renders")

# A failure inside a threaded render makes the call throw and carries the original error
failing = Failing()
some_fail(bad) = λ -> λ < 0.6 ? GaussianPSF(0.12) : λ < 0.7 ? bad : GaussianPSF(0.14)
err = try render(some_fail(failing); threaded=true); nothing catch e; e end
err === nothing && error("a render whose PSF failed returned a cube")
(err isa CompositeException && first(err.exceptions) isa TaskFailedException &&
 first(err.exceptions).task.result isa DomainError) ||
    error("the failure does not carry the PSF's own error: $(typeof(err))")
# With one PSF a failure is an error too, and the PSF's own error can be reached
alone = try render(failing; threaded=true); nothing catch e; e end
alone === nothing && error("a render whose one PSF failed returned a cube")
occursin("this PSF fails", sprint(showerror, alone)) ||
    error("one failing PSF: its error is not shown: $(typeof(alone))")
# Whatever is thrown, a failed render does not return a cube
returned = try render(some_fail(ThrowsNothing()); threaded=true); true catch; false end
returned && error("a render that failed returned a cube")
println("threaded render checked on ", Threads.nthreads(), " threads")
"""

@testset "Emission spectra" begin

    @testset "GaussianSpectrum" begin
        g = GaussianSpectrum(center = 0.60, fwhm = 0.04)
        @test g isa AbstractEmissionSpectrum
        @test g == GaussianSpectrum(center = 0.60, fwhm = 0.04)
        @test emission_fraction(g, -Inf, Inf) == 1.0
        @test emission_fraction(g, 0.60, Inf) ≈ 0.5
        @test emission_fraction(g, 0.0, 0.60) ≈ 0.5
        # fwhm is the full width at half maximum: the share within it is erf(sqrt(log(2)))
        @test emission_fraction(g, 0.58, 0.62) ≈ 0.7609681085504878 rtol = 1e-12
        @test emission_fraction(g, 0.55, 0.55) == 0.0
        # The density at center ± fwhm/2, by a narrow band, is half the peak's
        h = 1e-6
        peak = emission_fraction(g, 0.60 - h, 0.60 + h)
        @test emission_fraction(g, 0.62 - h, 0.62 + h) / peak ≈ 0.5 rtol = 1e-6
        # A weak band far in a tail is small, not zero, on either side
        @test emission_fraction(g, 0.75, 0.76) ≈ 5.18423e-19 rtol = 1e-5
        @test emission_fraction(g, 0.44, 0.45) ≈ emission_fraction(g, 0.75, 0.76) rtol =
            1e-9
        @test emission_fraction(g, 0.60, 0.75) + emission_fraction(g, 0.75, Inf) ≈ 0.5
        @test emission_fraction(g, big"0.58", big"0.62") isa Float64
        @test_throws ArgumentError emission_fraction(g, 0.7, 0.6)
        @test_throws ArgumentError emission_fraction(g, NaN, 0.6)
        @test_throws ArgumentError GaussianSpectrum(center = 0.0, fwhm = 0.04)
        @test_throws ArgumentError GaussianSpectrum(center = 0.6, fwhm = 0.0)
        @test_throws ArgumentError GaussianSpectrum(center = Inf, fwhm = 0.04)
        @test_throws ArgumentError GaussianSpectrum(center = 0.6, fwhm = NaN)
        # Values that are finite in their own type but not as the Float64 stored
        @test_throws ArgumentError GaussianSpectrum(center = big"1e400", fwhm = 0.04)
        @test_throws ArgumentError GaussianSpectrum(center = 0.6, fwhm = big"1e-400")
        @test_throws ArgumentError GaussianSpectrum(center = 0.6, fwhm = nextfloat(0.0))
        @test occursin("0.6", sprint(show, g)) && occursin("fwhm", sprint(show, g))
    end

    @testset "TabulatedSpectrum" begin
        table(w, v) = TabulatedSpectrum(wavelength = w, intensity = v)
        # A triangle from 0.5 to 0.7 with its peak at 0.6, given in arbitrary units
        w = [0.5, 0.6, 0.7]
        v = [0.0, 40.0, 0.0]
        t = table(w, v)
        @test emission_fraction(t, 0.0, 1.0) == 1.0
        @test emission_fraction(t, -Inf, Inf) == 1.0
        @test emission_fraction(t, 0.5, 0.6) ≈ 0.5
        @test emission_fraction(t, 0.5, 0.55) ≈ 0.125
        @test emission_fraction(t, 0.55, 0.65) ≈ 0.75
        @test emission_fraction(t, 0.2, 0.5) == 0.0        # zero outside the samples
        @test emission_fraction(t, 0.7, 0.9) == 0.0
        @test emission_fraction(t, 0.61, 0.61) == 0.0
        # Normalized on construction, and the inputs are copied
        @test t.intensity ≈ [0.0, 10.0, 0.0]
        @test v == [0.0, 40.0, 0.0]
        w[2] = 0.65
        @test t.wavelength == [0.5, 0.6, 0.7]
        # Uneven samples: each piece's share is its trapezoid
        u = table([0.50, 0.52, 0.60], [1.0, 1.0, 0.0])
        area = 0.02 * 1.0 + 0.08 * 0.5
        @test emission_fraction(u, 0.50, 0.52) ≈ 0.02 / area
        @test emission_fraction(u, 0.52, 0.60) ≈ 0.04 / area
        @test emission_fraction(u, 0.56, 0.60) ≈ (0.04 * 0.5 / 2) / area
        # A finely sampled Gaussian agrees with the Gaussian spectrum
        g = GaussianSpectrum(center = 0.60, fwhm = 0.04)
        σ = 0.04 / (2 * sqrt(2 * log(2)))
        ws = range(0.45, 0.75; length = 3001)
        fine = table(ws, exp.(-(ws .- 0.60) .^ 2 ./ (2σ^2)))
        for (lo, hi) in ((0.55, 0.59), (0.59, 0.6), (0.6, 0.66), (0.5, 0.7))
            @test emission_fraction(fine, lo, hi) ≈ emission_fraction(g, lo, hi) atol = 1e-6
        end
        @test sum(emission_fraction(fine, a, a + 0.01) for a in 0.45:0.01:0.74) ≈ 1
        # A weak band keeps its relative accuracy: the last piece holds 2e-20 of the photons
        weak = table([0.5, 0.6, 0.7, 0.8], [1, 0, 1e-20, 1e-20])
        @test emission_fraction(weak, 0.7, 0.8) ≈ 2e-20 rtol = 1e-9
        @test emission_fraction(weak, 0.75, 0.8) ≈ 1e-20 rtol = 1e-9
        # Wavelengths and intensities are used as Float64, whatever type they come in
        half = table([0.5, 0.5625, 0.625, 0.6875], Float16[16384, 0, 2.0^-12, 2.0^-12])
        @test half.intensity ==
              table([0.5, 0.5625, 0.625, 0.6875], [16384, 0, 2.0^-12, 2.0^-12]).intensity
        @test emission_fraction(half, 0.625, 0.6875) ≈ 2.9802321e-8 rtol = 1e-6
        @test table([0.5, 0.6, 0.7], Float32[1, 3, 1]).intensity ==
              table([0.5, 0.6, 0.7], [1, 3, 1]).intensity
        @test table([1 // 2, 3 // 5, 7 // 10], Real[1, 3.0, 1//1]) ==
              table([0.5, 0.6, 0.7], [1, 3, 1])
        @test emission_fraction(
            table([0.5, 0.625, 0.75], [1.0, 3.0, 1.0]),
            0.5625,
            0.6875,
        ) == 0.625
        # Very large intensity values still normalize
        huge = table([0.5, 0.6], [1e308, 1e308])
        @test emission_fraction(huge, 0.5, 0.55) ≈ 0.5
        @test emission_fraction(huge, 0.5, 0.6) == 1.0
        # The same samples are the same spectrum, a negative zero included
        @test table([0.5, 0.6, 0.7], [0, 4, 0]) == table([0.5, 0.6, 0.7], [0.0, 4.0, 0.0])
        @test table([0.5, 0.6, 0.7], [0, 4, 0]) != table([0.5, 0.6, 0.7], [1, 4, 0])
        neg, pos = table([0.5, 0.6, 0.7], [-0.0, 4.0, 0.0]),
        table([0.5, 0.6, 0.7], [0.0, 4.0, 0.0])
        @test neg == pos && hash(neg) == hash(pos) && length(Set([neg, pos])) == 1
        @test_throws ArgumentError table([0.5, 0.6], [1.0])
        @test_throws ArgumentError table([0.5], [1.0])
        @test_throws ArgumentError table([0.5, 0.5, 0.6], [1.0, 1.0, 1.0])
        @test_throws ArgumentError table([0.6, 0.5], [1.0, 1.0])
        @test_throws ArgumentError table([0.0, 0.5], [1.0, 1.0])
        @test_throws ArgumentError table([0.5, NaN], [1.0, 1.0])
        @test_throws ArgumentError table([0.5, 0.6], [1.0, -1.0])
        @test_throws ArgumentError table([0.5, 0.6], [1.0, Inf])
        @test_throws ArgumentError table([0.5, 0.6], [0.0, 0.0])
        # Intensities that are all zero as Float64; a range too narrow for a finite density
        @test_throws ArgumentError table([0.5, 0.6, 0.7], [1, 3, 1] .* big"1e-400")
        @test_throws ArgumentError table([1e-310, 2e-310, 3e-310], [1.0, 1.0, 1.0])
        @test_throws ArgumentError emission_fraction(t, 0.7, 0.6)
        @test occursin("3 samples", sprint(show, t))
    end

    @testset "bin_fractions" begin
        g = GaussianSpectrum(center = 0.60, fwhm = 0.04)
        edges = range(0.40, 0.80; length = 81)
        f = bin_fractions(g, edges)
        @test f isa Vector{Float64} && length(f) == 80
        @test sum(f) ≈ 1 atol = 1e-12
        @test f[40] ≈ f[41] && argmax(f) in (40, 41)
        # A grid that covers part of the spectrum holds that part
        @test sum(bin_fractions(g, [0.60, 0.65, 0.90])) ≈ 0.5
        # Unevenly spaced edges, as from a cubic pixel-to-wavelength calibration
        px = 0:541
        cubic = @. 0.50 + 6.2e-4 * px + 6.0e-8 * px^2 - 4.0e-11 * px^3
        fc = bin_fractions(g, cubic)
        @test length(fc) == 541
        @test sum(fc) ≈ emission_fraction(g, cubic[1], cubic[end])
        @test all(k -> fc[k] ≈ emission_fraction(g, cubic[k], cubic[k+1]), 1:541)
        # Splitting a bin splits its photons
        @test sum(bin_fractions(g, [0.58, 0.59, 0.6, 0.62])) ≈
              only(bin_fractions(g, [0.58, 0.62]))
        # Edges are used as Float64, whatever type or indexing they come in
        from_zero = ZeroBased([0.5, 0.6, 0.7])
        @test bin_fractions(g, from_zero) == bin_fractions(g, [0.5, 0.6, 0.7])
        @test bin_fractions(g, view(collect(edges), 40:42)) ≈ f[40:41]
        @test bin_fractions(g, [1 // 2, 3 // 5, 7 // 10]) ==
              bin_fractions(g, [0.5, 0.6, 0.7])
        @test bin_fractions(g, Float32[0.5, 0.75]) == bin_fractions(g, [0.5, 0.75])
        @test_throws ArgumentError bin_fractions(g, [0.5])
        @test_throws ArgumentError bin_fractions(g, [0.5, 0.5])
        @test_throws ArgumentError bin_fractions(g, [0.6, 0.5])
        @test_throws ArgumentError bin_fractions(g, [0.0, 0.5])
        @test_throws ArgumentError bin_fractions(g, [0.5, Inf])
        @test_throws ArgumentError bin_fractions(g, [0.5, NaN, 0.7])
        @test_throws ArgumentError bin_fractions(g, [big"1e400", big"2e400"])
        # Edges that are equal as Float64
        @test_throws ArgumentError bin_fractions(g, [0.5, 0.5 + big"1e-30"])
    end

    @testset "a spectrum type from outside the package" begin
        line = LineSpectrum(0.6328)
        @test bin_fractions(line, [0.60, 0.63, 0.64, 0.70]) == [0.0, 1.0, 0.0]
        @test bin_fractions(line, [0.50, 0.60]) == [0.0]
        # A band is lo <= λ < hi: a line exactly on a bin edge is in the bin above it, once
        @test bin_fractions(LineSpectrum(0.6), [0.5, 0.6, 0.7]) == [0.0, 1.0]
        @test bin_fractions(LineSpectrum(0.5), [0.5, 0.6, 0.7]) == [1.0, 0.0]
        @test bin_fractions(LineSpectrum(0.7), [0.5, 0.6, 0.7]) == [0.0, 0.0]
        cam = IdealCamera(16, 16, 0.1)
        smld =
            sp_smld([sp_emitter(0.8, 0.8, 500.0), sp_emitter(0.3, 1.1, 200.0; id = 2)], cam)
        @test spectral_photons(smld => line, [0.60, 0.63, 0.64]) == [0.0 500.0; 0.0 200.0]
        cube = sp_cube(
            GaussianPSF(0.13),
            smld => line;
            wavelength_edges = [0.60, 0.63, 0.64, 0.70],
        )
        @test cube[:, :, 2, 1] == first(gen_images(smld, GaussianPSF(0.13)))[:, :, 1]
        @test all(iszero, cube[:, :, [1, 3], 1])
        # A spectrum that does not keep the interface is refused, naming its type
        @test occursin("Greedy", sp_message(() -> bin_fractions(Greedy(), [0.5, 0.6, 0.7])))
        @test occursin(
            "Negative",
            sp_message(() -> bin_fractions(Negative(), [0.5, 0.6, 0.7])),
        )
        @test_throws MethodError bin_fractions(PlainDye(), [0.5, 0.6])
    end

    @testset "names" begin
        new_names = [:AbstractEmissionSpectrum, :GaussianSpectrum, :TabulatedSpectrum,
            :emission_fraction, :bin_fractions, :emission_spectrum, :SpectralSample,
            :spectral_photons]
        @test all(
            in(names(SMLMSim)),
            vcat(new_names, [:gen_spectral_images, :SpectralImageInfo]),
        )
        # The Core module exports them as well. This is the whole list of its other exports;
        # a name added to Core on purpose is added here too.
        core_other = [
            :AbstractLabeling, :BinomialLabeling, :CTMC, :Core, :FixedLabeling,
            :GenericFluor, :Line2D, :Line3D, :Molecule, :Nanoruler2D, :Nanoruler3D,
            :Nmer2D, :Nmer3D, :Pattern, :Pattern2D, :Pattern3D, :PoissonLabeling,
            :SMLMSimParams, :apply_labeling, :compute_equilibrium_distribution,
            :get_next, :get_num_tracks, :get_state, :get_track, :get_tracks,
            :intensity_trace, :kinetic_model, :n_fluorophores, :rotate!,
            :sample_discrete, :uniform2D, :uniform3D,
        ]
        @test sort(names(SMLMSim.Core)) == sort(vcat(core_other, new_names))
        # Every exported name is defined: a comma left after the last name of an export
        # list joins it to the next `export` line, which exports the word `export` and
        # drops the names after it
        @test all(n -> isdefined(SMLMSim.Core, n), names(SMLMSim.Core))
        @test all(n -> isdefined(SMLMSim, n), names(SMLMSim))
    end

    @testset "the spectrum on a fluorophore" begin
        g = GaussianSpectrum(center = 0.67, fwhm = 0.04)
        @test emission_spectrum(GenericFluor()) === nothing
        dye = GenericFluor(photons = 1e4, k_off = 20.0, k_on = 5.0, spectrum = g)
        @test emission_spectrum(dye) === g
        @test dye.γ == 1e4 && dye.q == [-20.0 20.0; 5.0 -5.0]
        @test_throws TypeError GenericFluor(photons = 1e4, spectrum = 0.67)
        # The two-argument form is as before the spectrum field: it converts its arguments
        whole = GenericFluor(10000, [-50.0 50.0; 0.1 -0.1])
        @test whole.γ === 10000.0 && whole.spectrum === nothing
        @test GenericFluor(1 // 2, [-50.0 50.0; 0.1 -0.1]).γ === 0.5
        @test GenericFluor(1.0f4, Float32[-50 50; 1 -1]).γ === 1.0f4
        # Any rate matrix by keyword, with or without a spectrum
        three = [-60.0 10.0 50.0; 1.0 -1.0 0.0; 0.0 0.0 0.0]
        f3 = GenericFluor(photons = 10000, q = three, spectrum = g)
        @test f3.q == three && f3.γ === 10000.0 && emission_spectrum(f3) === g
        @test GenericFluor(q = [-60 10 50; 1 -1 0; 0 0 0]).q == three
        @test GenericFluor(q = Float32.(three)).q isa Matrix{Float32}
        @test GenericFluor(q = three).γ === GenericFluor().γ
        @test_throws ArgumentError GenericFluor(q = three, k_off = 10.0)
        @test_throws ArgumentError GenericFluor(q = three, k_on = 1.0)
        @test_throws ArgumentError GenericFluor(q = [-1.0 1.0 0.0; 1.0 -1.0 0.0])
        # A matrix of mixed number types, or indexed from 0, gives one dense floating type
        mixed = GenericFluor(q = Real[-1.0f0 1.0f0; 1.0 -1.0])
        @test mixed.q isa Matrix{Float64} && mixed.q == [-1.0 1.0; 1.0 -1.0]
        @test length(intensity_trace(mixed, 5, 10.0; state1 = 1)) == 5
        @test GenericFluor(q = ZeroBased([-1 1; 2 -2])).q == [-1.0 1.0; 2.0 -2.0]
        # A rate that is given must be a number, as before the q keyword
        @test_throws TypeError GenericFluor(k_on = nothing)
        @test_throws TypeError GenericFluor(q = three, k_off = nothing)
        # The two-rate keywords are unchanged
        @test GenericFluor(k_off = 10).q == [-10.0 10.0; 1e-2 -1e-2]
        @test GenericFluor().q == [-50.0 50.0; 1e-2 -1e-2]
        # A molecule type from outside: none unless it declares one
        @test emission_spectrum(PlainDye()) === nothing
        @test emission_spectrum(LampDye()) == LineSpectrum(0.605)
        @test occursin("Emission spectrum", sprint(show, MIME"text/plain"(), dye))
        @test !occursin("spectrum", sprint(show, MIME"text/plain"(), GenericFluor()))

        # A simulation with a spectrum gives the same emitters and metadata keys as without
        plain = GenericFluor(photons = 1e4, k_off = 20.0, k_on = 5.0)
        cfg = StaticSMLMConfig(density = 2.0, nframes = 5, framerate = 20.0)
        cam = IdealCamera(32, 32, 0.1)
        Random.seed!(11)
        a, ia = simulate(cfg; molecule = plain, camera = cam)
        Random.seed!(11)
        b, ib = simulate(cfg; molecule = dye, camera = cam)
        same(p, q) =
            length(p.emitters) == length(q.emitters) &&
            all(
                i ->
                    p.emitters[i] == q.emitters[i] ||
                    all(fn -> getfield(p.emitters[i], fn) === getfield(q.emitters[i], fn),
                        fieldnames(typeof(p.emitters[i]))), eachindex(p.emitters))
        @test !isempty(a.emitters) && same(a, b) && same(ia.smld_model, ib.smld_model)
        @test keys(a.metadata) == keys(b.metadata)
        @test keys(ia.smld_model.metadata) == keys(ib.smld_model.metadata)
    end

    @testset "spectral_photons" begin
        g = GaussianSpectrum(center = 0.60, fwhm = 0.04)
        cam = IdealCamera(16, 16, 0.1)
        ems = [sp_emitter(0.8, 0.8, 500.0), sp_emitter(0.3, 1.1, 200.0; id = 2),
            sp_emitter(0.3, 1.1, 0.0; id = 3)]
        edges = [0.50, 0.58, 0.60, 0.61, 0.70]
        f = bin_fractions(g, edges)
        smld = sp_smld(ems, cam)
        p = spectral_photons(smld => g, edges)
        @test p isa Matrix{Float64} && size(p) == (3, 4)
        @test p == [500.0, 200.0, 0.0] * f'
        @test sum(p; dims = 2) ≈ [500.0, 200.0, 0.0] .* sum(f)
        # A data set paired with a fluorophore uses the fluorophore's spectrum
        @test spectral_photons(smld => sp_on(g), edges) == p
        @test spectral_photons(smld => LampDye(), edges) ==
              [0 0 500.0 0; 0 0 200.0 0; 0 0 0 0]
        @test occursin("no emission spectrum",
            sp_message(() -> spectral_photons(smld => GenericFluor(), edges)))
        @test occursin(
            "PlainDye",
            sp_message(() -> spectral_photons(smld => PlainDye(), edges)),
        )
        # A data set alone is not a sample
        @test_throws MethodError spectral_photons(smld, edges)
        # Any data set type, and one without records
        @test spectral_photons(BareSMLD(ems, cam, 1, 1) => g, edges) == p
        @test size(spectral_photons(sp_smld(empty(ems), cam) => g, edges)) == (0, 4)
        @test_throws ArgumentError spectral_photons(smld => g, [0.6, 0.5])
    end

    @testset "gen_spectral_images" begin
        psf = GaussianPSF(0.13)
        cam = IdealCamera(32, 24, 0.1)
        g = GaussianSpectrum(center = 0.60, fwhm = 0.04)
        r = GaussianSpectrum(center = 0.68, fwhm = 0.05)
        edges = [0.50, 0.57, 0.59, 0.60, 0.615, 0.66, 0.70, 0.76]   # uneven
        rng = Xoshiro(21)
        mk(n; frames = 3) =
            [
                sp_emitter(3.2 * rand(rng), 2.4 * rand(rng), 1000.0 * (0.5 + rand(rng));
                    frame = rand(rng, 1:frames), id = i) for i in 1:n
            ]
        a = sp_smld(mk(12), cam; n_frames = 3)
        b = sp_smld(mk(9), cam; n_frames = 3)
        fa, fb = bin_fractions(g, edges), bin_fractions(r, edges)
        ia, ib = first(gen_images(a, psf)), first(gen_images(b, psf))
        photons(s) = sum(e.photons for e in s.emitters)
        cube_of(args...; kwargs...) = sp_cube(args...; wavelength_edges = edges, kwargs...)
        bins_equal(cube, expected) = all(k -> cube[:, :, k, :] == expected(k), 1:7)

        @testset "one PSF: each bin is the image times the spectrum's share" begin
            cube, info = gen_spectral_images(psf, a => g; wavelength_edges = edges)
            @test cube isa Array{Float64,4} && size(cube) == (24, 32, 7, 3)
            @test bins_equal(cube, k -> fa[k] .* ia)
            @test info isa SpectralImageInfo
            @test info.output_size == (24, 32, 7, 3) && info.frames_generated == 3
            @test info.n_psfs == 1 && info.n_photons_total ≈ photons(a)
            @test info.backend == :cpu && info.device_id == -1 && info.elapsed_s >= 0
            @test sum(cube) ≈ sum(fa) * sum(ia)
            # The return type is known to the compiler, for a PSF and for a PSF function
            typed = @inferred gen_spectral_images(psf, a => g; wavelength_edges = edges)
            @test typed[1] == cube
            @inferred gen_spectral_images(
                λ -> psf,
                a => g,
                b => r;
                wavelength_edges = edges,
            )
        end

        @testset "species add" begin
            cube, info = gen_spectral_images(psf, a => g, b => r; wavelength_edges = edges)
            @test cube == cube_of(psf, a => g) .+ cube_of(psf, b => r)
            @test info.n_photons_total ≈ photons(a) + photons(b)
            @test all(k -> cube[:, :, k, :] ≈ fa[k] .* ia .+ fb[k] .* ib, 1:7)
            # A data set paired with a fluorophore uses the fluorophore's spectrum
            @test cube_of(psf, a => sp_on(g), b => sp_on(r)) == cube
            @test occursin("no emission spectrum",
                sp_message(() -> cube_of(psf, a => GenericFluor())))
            # A data set alone is not a sample
            @test_throws MethodError cube_of(psf, a)
            # Samples kept in a vector, where pairs of different kinds are held as
            # Pair{..., Any}, and splatted
            listed = [a => g, b => sp_on(r)]
            @test listed isa Vector{<:Pair{<:Any,Any}} && cube_of(psf, listed...) == cube
            @test spectral_photons(listed[2], edges) == spectral_photons(b => r, edges)
            @test occursin("paired with", sp_message(() -> cube_of(psf, a => 0.6)))
            # A species whose spectrum misses the bins adds nothing
            @test cube_of(psf, a => g, b => LineSpectrum(0.9)) == cube_of(psf, a => g)
        end

        @testset "a PSF that follows wavelength" begin
            # Three PSFs over seven bins; the function is called once per bin, at its center
            widths = [0.11, 0.11, 0.12, 0.12, 0.12, 0.14, 0.14]
            centers = [(edges[k] + edges[k+1]) / 2 for k in 1:7]
            width_at(λ) = widths[findfirst(≈(λ), centers)]
            seen = Float64[]
            cube, info =
                gen_spectral_images(λ -> (push!(seen, λ); GaussianPSF(width_at(λ))),
                    a => g, b => r; wavelength_edges = edges)
            @test seen ≈ centers && info.n_psfs == 3
            image(s, k) = first(gen_images(s, GaussianPSF(widths[k])))
            @test bins_equal(cube, k -> fa[k] .* image(a, k) .+ fb[k] .* image(b, k))
            # The do-block form
            again = gen_spectral_images(a => g, b => r; wavelength_edges = edges) do λ
                GaussianPSF(width_at(λ))
            end
            @test first(again) == cube
            # Edges of another number type are used as Float64: exact for Float32
            got = Float64[]
            log_center = λ -> (push!(got, λ); psf)
            sp_cube(
                log_center,
                a => g;
                wavelength_edges = Float32[0.5, nextfloat(0.5f0), 0.75],
            )
            next = Float64(nextfloat(0.5f0))
            @test got == [(0.5 + next) / 2, (next + 0.75) / 2]
            empty!(got)
            sp_cube(log_center, a => g; wavelength_edges = [1 // 2, 3 // 4, 1])
            @test got == [0.625, 0.875]
            # A new PSF for every bin still renders correctly, one render per bin
            @test last(
                gen_spectral_images(λ -> GaussianPSF(0.2 * λ), a => g;
                    wavelength_edges = edges),
            ).n_psfs == 7
            @test occursin("not a PSF", sp_message(() -> cube_of(λ -> 0.13, a => g)))
            @test occursin("first argument", sp_message(() -> cube_of(0.13, a => g)))
            @test occursin("first argument", sp_message(() -> cube_of(a => g, b => r)))
        end

        @testset "bins with the same PSF share one render" begin
            # Two PSF objects over seven bins, three frames, two species: each PSF renders
            # once per frame and species with records and light in its bins, not per bin
            p1, p2 = Counting(0.12), Counting(0.14)
            pick = λ -> λ < 0.61 ? p1 : p2
            cube, info =
                gen_spectral_images(pick, a => g, b => r; wavelength_edges = edges,
                    threaded = false)
            frames_with(s) = length(unique(e.frame for e in s.emitters))
            @test info.n_psfs == 2
            @test p1.renders[] == p2.renders[] == frames_with(a) + frames_with(b)
            σ(k) = (edges[k] + edges[k+1]) / 2 < 0.61 ? 0.12 : 0.14
            image(s, k) = first(gen_images(s, GaussianPSF(σ(k))))
            @test bins_equal(cube, k -> fa[k] .* image(a, k) .+ fb[k] .* image(b, k))
            # A species with no light in a PSF's bins is not rendered through it
            q1, q2 = Counting(0.12), Counting(0.14)
            cube_of(λ -> λ < 0.61 ? q1 : q2, a => LineSpectrum(0.58); threaded = false)
            @test q1.renders[] == frames_with(a) && q2.renders[] == 0
        end

        @testset "bins that hold almost none of a species' photons" begin
            # A narrow Gaussian at 0.52: the bin from 0.70 to 0.76 holds far below 1e-12
            narrow_g = GaussianSpectrum(center = 0.52, fwhm = 0.02)
            fn = bin_fractions(narrow_g, edges)
            @test 0 < fn[7] < 1e-12 && fn[1] > 0.1
            near, far = Counting(0.12), Counting(0.14)
            pick = λ -> λ < 0.68 ? near : far
            cube = cube_of(pick, a => narrow_g; threaded = false)
            @test all(iszero, cube[:, :, 7, :]) && far.renders[] == 0 && near.renders[] > 0
            @test cube[:, :, 1, :] == fn[1] .* first(gen_images(a, GaussianPSF(0.12)))
            # min_fraction = 0 renders every bin that holds any light
            cube = cube_of(pick, a => narrow_g; min_fraction = 0, threaded = false)
            @test cube[:, :, 7, :] == fn[7] .* first(gen_images(a, GaussianPSF(0.14)))
            @test sum(cube[:, :, 7, :]) > 0 && far.renders[] > 0
            # A bin holding exactly min_fraction is rendered; one just below it is not
            @test cube_of(psf, a => g; min_fraction = fa[3])[:, :, 3, :] == fa[3] .* ia
            @test all(
                iszero,
                cube_of(psf, a => g; min_fraction = nextfloat(fa[3]))[:, :, 3, :],
            )
            # The cut is compared as given: one just above a bin's fraction, in a wider
            # number type, still leaves the bin empty
            flat = TabulatedSpectrum(wavelength = [0.5, 0.75], intensity = [1, 1])
            halves = [0.5, 0.625, 0.75]
            @test bin_fractions(flat, halves) == [0.5, 0.5]
            just_above = nextfloat(BigFloat(0.5))
            cut(m) = sp_cube(psf, a => flat; wavelength_edges = halves, min_fraction = m)
            @test all(iszero, cut(just_above)) && sum(cut(0.5)) > 0
            # A larger cut drops more
            cube = cube_of(psf, a => g; min_fraction = 0.1)
            @test [any(!iszero, cube[:, :, k, :]) for k in 1:7] == (fa .>= 0.1)
            @test_throws ArgumentError cube_of(psf, a => g; min_fraction = -1e-3)
            @test_throws ArgumentError cube_of(psf, a => g; min_fraction = NaN)
        end

        @testset "light from outside the pixel grid" begin
            # A strip 8 pixels tall: an emitter on it, one 0.15 μm above its edge, one far
            strip = IdealCamera(64, 8, 0.1)
            on = sp_emitter(3.2, 0.4, 1000.0)
            near = sp_emitter(2.0, -0.15, 1000.0; id = 2)
            far = sp_emitter(4.0, -5.0, 1000.0; id = 3)
            one(e...) = sp_smld(collect(e), strip)
            narrow = [0.55, 0.65]
            share = only(bin_fractions(g, narrow))
            render(s; support) =
                sp_cube(psf, s => g; wavelength_edges = narrow, support = support)
            matches(s; support) =
                render(s; support = support)[:, :, 1, :] ==
                share .* first(gen_images(s, psf; support = support))
            # The emitter above the strip puts its tail on it
            cube = render(one(near); support = 1.0)
            @test 20 < sum(cube) < 500
            @test sum(cube[1, :, 1, 1]) > sum(cube[2, :, 1, 1]) > sum(cube[8, :, 1, 1])
            @test argmax(vec(sum(cube[:, :, 1, 1]; dims = 1))) in (20, 21)
            # One beyond the support adds nothing, exactly
            @test sum(render(one(far); support = 1.0)) == 0.0
            @test render(one(on, near, far); support = 1.0) ==
                  render(one(on, near); support = 1.0)
            # Every support gives what gen_images gives for the same records
            for support in (1.0, 0.3, Inf, (1.0, 5.0, 0.0, 0.8))
                @test matches(one(on, near, far); support = support)
            end
            # A number is the half-width of a square region, as in gen_images: an emitter
            # diagonally off a corner, farther than `support` from it but with its square on
            # the grid, adds its light; one whose square misses the grid adds nothing
            corner = one(sp_emitter(-0.09, -0.09, 1000.0))
            @test matches(corner; support = 0.1) && sum(render(corner; support = 0.1)) > 1
            @test sum(render(one(sp_emitter(-0.11, 0.4, 1000.0)); support = 0.1)) == 0.0
            # An emitter exactly at the reach of the grid's edge is treated as
            # integrate_pixels treats it, on all four sides (the strip spans 0 to 6.4 in x
            # and 0 to 0.8 in y)
            at_reach(lo, hi) = (lo - 1.0, prevfloat(lo - 1.0), nextfloat(lo - 1.0),
                hi + 1.0, prevfloat(hi + 1.0), nextfloat(hi + 1.0))
            spots = vcat([(3.2, y) for y in at_reach(0.0, 0.8)],
                [(x, 0.4) for x in at_reach(0.0, 6.4)])
            @test all(
                ((x, y),) -> matches(one(sp_emitter(x, y, 1e6)); support = 1.0),
                spots,
            )
        end

        @testset "a camera to render onto" begin
            # A strip of the field: rows 9 to 16 of the 24, from explicit pixel edges
            strip =
                IdealCamera(collect(cam.pixel_edges_x), collect(cam.pixel_edges_y[9:17]))
            cube, info = gen_spectral_images(psf, a => g, b => r; wavelength_edges = edges,
                camera = strip, support = 1.0)
            @test size(cube) == (8, 32, 7, 3)
            # It is what the same records give on a data set built on the strip
            image(s) = first(
                gen_images(sp_smld(s.emitters, strip; n_frames = 3), psf; support = 1.0),
            )
            @test bins_equal(cube, k -> fa[k] .* image(a) .+ fb[k] .* image(b))
            # and, with the whole PSF computed, the strip's rows of the full image
            full = cube_of(psf, a => g, b => r)
            @test cube_of(psf, a => g, b => r; camera = strip) ≈ full[9:16, :, :, :] rtol =
                1e-12
            @test info.n_photons_total ≈ photons(a) + photons(b)
            # Data sets on different grids need the camera said
            other = sp_smld(b.emitters, IdealCamera(32, 24, 0.2); n_frames = 3)
            @test occursin("`camera`", sp_message(() -> cube_of(psf, a => g, other => r)))
            @test cube_of(psf, a => g, other => r; camera = cam) == full
            # Grids with the same edges in different number types: each species on its own
            ex, ey = collect(0.0:0.125:3.0), collect(0.0:0.125:2.0)   # exact in both types
            a64 = sp_smld(a.emitters, IdealCamera(ex, ey); n_frames = 3)
            b32 = sp_smld(b.emitters, IdealCamera(Float32.(ex), Float32.(ey)); n_frames = 3)
            image64, image32 = first(gen_images(a64, psf)), first(gen_images(b32, psf))
            @test bins_equal(
                cube_of(psf, a64 => g, b32 => r),
                k -> fa[k] .* image64 .+ fb[k] .* image32,
            )

            # From simulate: a strip cut from a wide field is lit to its edge rows by the
            # emitters outside it
            dye = sp_on(g)
            cfg = StaticSMLMConfig(
                density = 30.0,
                nframes = 1,
                framerate = 10.0,
                minphotons = 1.0,
            )
            wide = IdealCamera(64, 40, 0.1)
            lane =
                IdealCamera(collect(wide.pixel_edges_x), collect(wide.pixel_edges_y[17:25]))
            Random.seed!(41)
            _, info_wide = simulate(cfg; molecule = dye, pattern = Nmer2D(n = 1, d = 0.0),
                camera = wide,
                state1 = 1)
            field = info_wide.smld_model
            lit = sp_cube(
                psf,
                field => dye;
                wavelength_edges = [0.5, 0.7],
                camera = lane,
                support = 1.0,
            )
            rows = vec(sum(lit; dims = (2, 3, 4)))
            @test (rows[1] + rows[8]) / (rows[4] + rows[5]) > 0.85
            # With only the emitters on the strip, its edge rows are dimmer
            inside = filter(
                e -> wide.pixel_edges_y[17] <= e.y <= wide.pixel_edges_y[25],
                field.emitters,
            )
            dim = sp_cube(psf, sp_smld(inside, wide) => dye; wavelength_edges = [0.5, 0.7],
                camera = lane, support = 1.0)
            rows = vec(sum(dim; dims = (2, 3, 4)))
            @test (rows[1] + rows[8]) / (rows[4] + rows[5]) < 0.8
        end

        @testset "frames and datasets" begin
            ems = [sp_emitter(1.0, 1.0, 100.0; frame = 1),
                sp_emitter(2.0, 1.0, 200.0; frame = 2, id = 2),
                sp_emitter(1.5, 1.5, 400.0; frame = 2, dataset = 2, id = 3),
                sp_emitter(2.5, 0.5, 800.0; frame = 4, id = 4)]
            s = sp_smld(ems, cam; n_frames = 4, n_datasets = 2)
            cube, info = gen_spectral_images(psf, s => g; wavelength_edges = edges)
            @test size(cube, 4) == 4 && info.n_photons_total == 1100.0
            @test all(iszero, cube[:, :, :, 3])
            for (frames, dataset) in
                ((2:2, 1), ([4, 1], 1), (1:4, 2), ([2, 2], 1), (Int[], 1), (5:6, 1))
                c, i = gen_spectral_images(psf, s => g; wavelength_edges = edges,
                    frames = frames,
                    dataset = dataset)
                ref, iref = gen_images(s, psf; frames = frames, dataset = dataset)
                @test size(c) == (24, 32, 7, length(frames))
                @test bins_equal(c, k -> fa[k] .* ref)
                @test i.n_photons_total == iref.n_photons_total
                @test i.frames_generated == length(frames)
            end
            # Data sets with different lengths need the frames said
            longer = sp_smld(ems, cam; n_frames = 6)
            @test occursin("n_frames", sp_message(() -> cube_of(psf, s => g, longer => r)))
            @test size(cube_of(psf, s => g, longer => r; frames = 1:2), 4) == 2
        end

        @testset "arguments" begin
            @test occursin("at least one", sp_message(() -> cube_of(psf)))
            @test_throws ArgumentError sp_cube(psf, a => g; wavelength_edges = [0.6, 0.5])
            @test_throws ArgumentError sp_cube(
                psf,
                a => g;
                wavelength_edges = [big"1e400", big"2e400"],
            )
            @test_throws UndefKeywordError gen_spectral_images(psf, a => g)
            # A render that fails makes the call throw, with several PSFs too, whatever the
            # thread count
            failed = try
                cube_of(λ -> λ < 0.6 ? psf : WrongShape(), a => g)
                nothing
            catch e
                e
            end
            @test failed !== nothing &&
                  occursin("DimensionMismatch", sprint(showerror, failed))
            @test_throws DimensionMismatch cube_of(WrongShape(), a => g)
            # No records at all
            empty_set = sp_smld(empty(a.emitters), cam; n_frames = 3)
            c, info = gen_spectral_images(psf, empty_set => g; wavelength_edges = edges)
            @test all(iszero, c) && size(c) == (24, 32, 7, 3) && info.n_photons_total == 0.0
            # Any data set type
            bare = BareSMLD(a.emitters, cam, 3, 1)
            @test cube_of(psf, bare => g) == cube_of(psf, a => g)
            # Float32 records: the cube is Float64; rounded to Float32 it is gen_images'
            # image
            e32 = [
                Emitter2DFit{Float32}(1.0f0, 1.2f0, 700.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0,
                    0.0f0;
                    frame = 1, dataset = 1, track_id = 1, id = 1),
            ]
            s32 = sp_smld(e32, cam)
            whole = sp_cube(psf, s32 => LineSpectrum(0.6); wavelength_edges = [0.5, 0.7])
            ref32 = first(gen_images(s32, psf))
            @test eltype(whole) == Float64 && eltype(ref32) == Float32
            @test Float32.(whole[:, :, 1, :]) == ref32
        end

        @testset "the threaded render in a process with four threads" begin
            program = joinpath(mktempdir(), "threaded_render.jl")
            write(program, SP_THREADED_PROGRAM)
            project = Base.active_project()
            cmd = `$(Base.julia_cmd()) --threads=4 --project=$project $program`
            out = IOBuffer()
            @test success(pipeline(cmd; stdout = out, stderr = stderr))
            @test occursin("threaded render checked on 4 threads", String(take!(out)))
        end

        @testset "end to end from simulate" begin
            green = GenericFluor(photons = 1e4, k_off = 20.0, k_on = 5.0,
                spectrum = GaussianSpectrum(center = 0.52, fwhm = 0.035))
            red = GenericFluor(photons = 1e4, k_off = 20.0, k_on = 5.0,
                spectrum = GaussianSpectrum(center = 0.67, fwhm = 0.040))
            cfg = StaticSMLMConfig(density = 2.0, nframes = 5, framerate = 20.0)
            Random.seed!(31)
            _, info_a = simulate(cfg; molecule = green, camera = cam)
            Random.seed!(32)
            _, info_b = simulate(cfg; molecule = red, camera = cam)
            sa, sb = info_a.smld_model, info_b.smld_model
            grid = range(0.45, 0.75; length = 31)
            cube = sp_cube(psf, sa => green, sb => red; wavelength_edges = grid)
            @test size(cube) == (24, 32, 30, 5)
            # Summed over pixels and frames, the two species sit at their own wavelengths
            per_bin = vec(sum(cube; dims = (1, 2, 4)))
            centers = (grid[1:(end-1)] .+ grid[2:end]) ./ 2
            lo, hi = centers .< 0.595, centers .>= 0.595
            @test sum(per_bin[lo] .* centers[lo]) / sum(per_bin[lo]) ≈ 0.52 atol = 0.003
            @test sum(per_bin[hi] .* centers[hi]) / sum(per_bin[hi]) ≈ 0.67 atol = 0.003
            images = sum(first(gen_images(sa, psf))) + sum(first(gen_images(sb, psf)))
            @test sum(per_bin) ≈ images rtol = 1e-3
        end
    end
end
