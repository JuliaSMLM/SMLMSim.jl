# Emission spectra: the spectrum types, the spectrum on a fluorophore, photons per wavelength bin
# and the (x, y, wavelength) cube.

using SMLMSim, Test, Distributions, MicroscopePSFs, Random

# A spectrum and a molecule defined as another package would define them: subtypes of SMLMSim's
# abstract types with methods added to SMLMSim's functions.
module OutsideSpectra
using SMLMSim
struct LineSpectrum <: AbstractEmissionSpectrum
    wavelength::Float64
end
SMLMSim.emission_fraction(s::LineSpectrum, lo::Real, hi::Real) = Float64(lo <= s.wavelength < hi)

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

# and one that declares its spectrum by a method
struct LampSMLD{E} <: SMLMSim.SMLMData.SMLD
    emitters::Vector{E}
    camera::SMLMSim.SMLMData.AbstractCamera
    n_frames::Int
    n_datasets::Int
end
SMLMSim.emission_spectrum(::LampSMLD) = LineSpectrum(0.605)

struct PlainDye <: Molecule end
struct LampDye <: Molecule end
SMLMSim.emission_spectrum(::LampDye) = LineSpectrum(0.6)
end

using .OutsideSpectra: LineSpectrum, Greedy, Negative, PlainDye, LampDye, BareSMLD, LampSMLD

# PSFs that watch how they are used. Each wraps a Gaussian PSF and takes over the pixel
# integration gen_spectral_images calls.
module WatchedPSFs
using SMLMSim, MicroscopePSFs
import MicroscopePSFs: integrate_pixels
using SMLMSim.SMLMData: AbstractCamera, AbstractEmitter

# Counts its renders, and fails if two of them overlap in time
struct Counting <: MicroscopePSFs.AbstractPSF
    inner::GaussianPSF{Float64}
    renders::Threads.Atomic{Int}
    busy::Threads.Atomic{Int}
    overlaps::Threads.Atomic{Int}
end
Counting(σ) = Counting(GaussianPSF(σ), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
function integrate_pixels(p::Counting, camera::AbstractCamera, emitters::Vector{<:AbstractEmitter}; kwargs...)
    Threads.atomic_add!(p.busy, 1) == 0 || Threads.atomic_add!(p.overlaps, 1)
    Threads.atomic_add!(p.renders, 1)
    yield()
    image = integrate_pixels(p.inner, camera, emitters; kwargs...)
    yield()
    Threads.atomic_sub!(p.busy, 1)
    return image
end

# Returns an image of the wrong shape
struct WrongShape <: MicroscopePSFs.AbstractPSF end
integrate_pixels(::WrongShape, camera::AbstractCamera, emitters::Vector{<:AbstractEmitter}; kwargs...) =
    zeros(length(camera.pixel_edges_x) - 1, length(camera.pixel_edges_y) - 1)
end
using .WatchedPSFs: Counting, WrongShape

sp_emitter(x, y, photons; frame=1, dataset=1, id=1) =
    Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0; frame=frame, dataset=dataset, track_id=id, id=id)
sp_smld(emitters, camera; n_frames=1, n_datasets=1, metadata=Dict{String,Any}()) =
    BasicSMLD(emitters, camera, n_frames, n_datasets, metadata)
sp_message(f) = try f(); "" catch e; e isa ArgumentError ? e.msg : rethrow() end

# The threaded render, as a program for a Julia process with several threads. The test process
# often has one thread (Pkg.test's default), where the threaded path is never taken.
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
Watched(σ) = Watched(GaussianPSF(σ), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
# Renders running at this moment over all the watched PSFs, and the most there were at once
const RUNNING = Threads.Atomic{Int}(0)
const MOST = Threads.Atomic{Int}(0)
function integrate_pixels(p::Watched, camera::AbstractCamera, emitters::Vector{<:AbstractEmitter}; kwargs...)
    Threads.atomic_add!(p.busy, 1) == 0 || Threads.atomic_add!(p.overlaps, 1)
    Threads.atomic_add!(p.renders, 1)
    Threads.atomic_max!(MOST, Threads.atomic_add!(RUNNING, 1) + 1)
    sleep(0.002)
    image = integrate_pixels(p.inner, camera, emitters; kwargs...)
    Threads.atomic_sub!(RUNNING, 1)
    Threads.atomic_sub!(p.busy, 1)
    return image
end
struct Failing <: MicroscopePSFs.AbstractPSF end
integrate_pixels(::Failing, camera::AbstractCamera, emitters::Vector{<:AbstractEmitter}; kwargs...) =
    throw(DomainError(0.0, "this PSF fails"))

rng = Xoshiro(5)
cam = IdealCamera(64, 16, 0.1)
records(n, frames) = [Emitter2DFit{Float64}(6.4 * rand(rng), 3.0 * rand(rng) - 0.7, 1000.0, 0.0, 0.0, 0.0, 0.0, 0.0;
                                            frame=rand(rng, 1:frames), dataset=1, track_id=i, id=i) for i in 1:n]
species = [BasicSMLD(records(300, 6), cam, 6, 1, Dict{String,Any}()) => GaussianSpectrum(center=c, fwhm=0.05)
           for c in (0.55, 0.62, 0.70)]
edges = collect(range(0.50, 0.80; length=121))
widths = [round(0.2 * (edges[k] + edges[k+1]) / 2; digits=2) for k in 1:120]
n_widths = length(unique(widths))
n_widths >= 4 || error("the check needs several PSFs")

# Many PSFs, several frames, three species: threaded equals unthreaded, repeatedly
plain = λ -> GaussianPSF(round(0.2 * λ; digits=2))
reference, info = gen_spectral_images(plain, species...; wavelength_edges=edges, support=0.8, threaded=false)
info.n_psfs == n_widths || error("expected $n_widths PSFs, got $(info.n_psfs)")
for _ in 1:10
    cube, _ = gen_spectral_images(plain, species...; wavelength_edges=edges, support=0.8, threaded=true)
    cube == reference || error("the threaded cube differs from the unthreaded one")
end

# No PSF object is used by two renders at once, and each renders once per frame and species
watched = Dict(w => Watched(w) for w in unique(widths))
cube, _ = gen_spectral_images(λ -> watched[round(0.2 * λ; digits=2)], species...; wavelength_edges=edges,
                              support=0.8, threaded=true, min_fraction=0)
cube == first(gen_spectral_images(plain, species...; wavelength_edges=edges, support=0.8, threaded=false, min_fraction=0)) ||
    error("the cube through the watched PSFs differs")
all(p -> p.overlaps[] == 0, values(watched)) || error("a PSF object was used by two renders at once")
MOST[] >= 2 || error("the different PSFs were never rendered at the same time: the threaded path was not taken")
all(p -> p.renders[] == 18, values(watched)) || error("renders per PSF: $(sort([p.renders[] for p in values(watched)])), expected 18 each")

# One PSF over many frames: also never two renders at once
single = Watched(0.13)
gen_spectral_images(single, species...; wavelength_edges=edges, support=0.8, threaded=true)
single.overlaps[] == 0 && single.renders[] == 18 || error("one PSF: $(single.overlaps[]) overlaps, $(single.renders[]) renders")

# A failure inside a threaded render is an error that carries the original one
failing = Failing()
err = try
    gen_spectral_images(λ -> λ < 0.6 ? GaussianPSF(0.12) : λ < 0.7 ? failing : GaussianPSF(0.14), species...;
                        wavelength_edges=edges, threaded=true)
    nothing
catch e
    e
end
err === nothing && error("a render whose PSF failed returned a cube")
(err isa CompositeException && first(err.exceptions) isa TaskFailedException &&
 first(err.exceptions).task.result isa DomainError) ||
    error("the failure does not carry the PSF's own error: $(typeof(err))")
# With one PSF a failure is an error too, and the PSF's own error can be reached
single = try gen_spectral_images(failing, species...; wavelength_edges=edges, threaded=true); nothing catch e; e end
single === nothing && error("a render whose one PSF failed returned a cube")
occursin("this PSF fails", sprint(showerror, single)) || error("one failing PSF: its error is not shown: $(typeof(single))")

# Whatever is thrown, a failed render does not return a cube
struct ThrowsNothing <: MicroscopePSFs.AbstractPSF end
integrate_pixels(::ThrowsNothing, camera::AbstractCamera, emitters::Vector{<:AbstractEmitter}; kwargs...) = throw(nothing)
quiet = ThrowsNothing()
returned = try
    gen_spectral_images(λ -> λ < 0.6 ? GaussianPSF(0.12) : λ < 0.7 ? quiet : GaussianPSF(0.14), species...;
                        wavelength_edges=edges, threaded=true)
    true
catch
    false
end
returned && error("a render that failed returned a cube")
println("threaded render checked on ", Threads.nthreads(), " threads")
"""

@testset "Emission spectra" begin

    @testset "GaussianSpectrum" begin
        g = GaussianSpectrum(center=0.60, fwhm=0.04)
        @test g isa AbstractEmissionSpectrum
        @test g == GaussianSpectrum(0.60, 0.04)
        @test emission_fraction(g, -Inf, Inf) == 1.0
        @test emission_fraction(g, 0.60, Inf) ≈ 0.5
        @test emission_fraction(g, 0.0, 0.60) ≈ 0.5
        # fwhm is the full width at half maximum: the share within it is erf(sqrt(log(2)))
        @test emission_fraction(g, 0.58, 0.62) ≈ 0.7609681085504878 rtol = 1e-12
        @test emission_fraction(g, 0.55, 0.55) == 0.0
        # Half maximum at center ± fwhm/2: the density there, by a narrow band, is half the peak's
        h = 1e-6
        peak = emission_fraction(g, 0.60 - h, 0.60 + h)
        @test emission_fraction(g, 0.62 - h, 0.62 + h) / peak ≈ 0.5 rtol = 1e-6
        @test_throws ArgumentError emission_fraction(g, 0.7, 0.6)
        @test_throws ArgumentError emission_fraction(g, NaN, 0.6)
        @test_throws ArgumentError GaussianSpectrum(center=0.0, fwhm=0.04)
        @test_throws ArgumentError GaussianSpectrum(center=0.6, fwhm=0.0)
        @test_throws ArgumentError GaussianSpectrum(center=Inf, fwhm=0.04)
        @test_throws ArgumentError GaussianSpectrum(center=0.6, fwhm=NaN)
        # Values that are finite in their own type but not as the Float64 stored
        @test_throws ArgumentError GaussianSpectrum(center=big"1e400", fwhm=0.04)
        @test_throws ArgumentError GaussianSpectrum(center=0.6, fwhm=big"1e-400")
        @test_throws ArgumentError GaussianSpectrum(center=0.6, fwhm=nextfloat(0.0))   # its standard deviation rounds to 0
        @test emission_fraction(g, big"0.58", big"0.62") isa Float64
        # A weak band far in a tail is small, not zero, on either side
        @test emission_fraction(g, 0.75, 0.76) ≈ 5.18423e-19 rtol = 1e-5
        @test emission_fraction(g, 0.44, 0.45) ≈ emission_fraction(g, 0.75, 0.76) rtol = 1e-9
        @test emission_fraction(g, 0.60, 0.75) + emission_fraction(g, 0.75, Inf) ≈ 0.5
        @test occursin("0.6", sprint(show, g)) && occursin("fwhm", sprint(show, g))
    end

    @testset "TabulatedSpectrum" begin
        # A triangle from 0.5 to 0.7 with its peak at 0.6, given in arbitrary units
        w = [0.5, 0.6, 0.7]
        v = [0.0, 40.0, 0.0]
        t = TabulatedSpectrum(wavelength=w, intensity=v)
        @test emission_fraction(t, 0.0, 1.0) == 1.0
        @test emission_fraction(t, -Inf, Inf) == 1.0
        @test emission_fraction(t, 0.5, 0.6) ≈ 0.5
        @test emission_fraction(t, 0.5, 0.55) ≈ 0.125      # (1/2)·(0.05/0.1)²·(1/2)·2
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
        u = TabulatedSpectrum(wavelength=[0.50, 0.52, 0.60], intensity=[1.0, 1.0, 0.0])
        area = 0.02 * 1.0 + 0.08 * 0.5
        @test emission_fraction(u, 0.50, 0.52) ≈ 0.02 / area
        @test emission_fraction(u, 0.52, 0.60) ≈ 0.04 / area
        @test emission_fraction(u, 0.56, 0.60) ≈ (0.04 * 0.5 / 2) / area
        # A finely sampled Gaussian agrees with the Gaussian spectrum
        g = GaussianSpectrum(center=0.60, fwhm=0.04)
        σ = 0.04 / (2 * sqrt(2 * log(2)))
        ws = range(0.45, 0.75; length=3001)
        fine = TabulatedSpectrum(wavelength=ws, intensity=exp.(-(ws .- 0.60) .^ 2 ./ (2σ^2)))
        for (lo, hi) in ((0.55, 0.59), (0.59, 0.6), (0.6, 0.66), (0.5, 0.7))
            @test emission_fraction(fine, lo, hi) ≈ emission_fraction(g, lo, hi) atol = 1e-6
        end
        # A range too narrow for a finite normalized density is refused
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[1e-310, 2e-310, 3e-310], intensity=[1.0, 1.0, 1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.5, 0.6], intensity=[1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.5], intensity=[1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.5, 0.5, 0.6], intensity=[1.0, 1.0, 1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.6, 0.5], intensity=[1.0, 1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.0, 0.5], intensity=[1.0, 1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.5, NaN], intensity=[1.0, 1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.5, 0.6], intensity=[1.0, -1.0])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.5, 0.6], intensity=[1.0, Inf])
        @test_throws ArgumentError TabulatedSpectrum(wavelength=[0.5, 0.6], intensity=[0.0, 0.0])
        @test_throws ArgumentError emission_fraction(t, 0.7, 0.6)
        @test occursin("3 samples", sprint(show, t))
        # A weak band keeps its relative accuracy: the last piece here holds 2e-20 of the photons
        weak = TabulatedSpectrum(wavelength=[0.5, 0.6, 0.7, 0.8], intensity=[1, 0, 1e-20, 1e-20])
        @test emission_fraction(weak, 0.7, 0.8) ≈ 2e-20 rtol = 1e-9
        @test emission_fraction(weak, 0.75, 0.8) ≈ 1e-20 rtol = 1e-9
        # The units of the intensities do not matter, however small or large
        tiny = TabulatedSpectrum(wavelength=[0.5, 0.6, 0.7], intensity=[1, 3, 1] .* big"1e-324")
        @test emission_fraction(tiny, 0.55, 0.65) ≈ emission_fraction(TabulatedSpectrum([0.5, 0.6, 0.7], [1, 3, 1]), 0.55, 0.65)
        @test emission_fraction(tiny, 0.55, 0.65) ≈ 0.625
        # nor does their number type: a weak tail in Float16 values is kept
        half = TabulatedSpectrum(wavelength=[0.5, 0.5625, 0.625, 0.6875], intensity=Float16[16384, 0, 2.0^-12, 2.0^-12])
        same = TabulatedSpectrum(wavelength=[0.5, 0.5625, 0.625, 0.6875], intensity=[16384, 0, 2.0^-12, 2.0^-12])
        @test half.intensity == same.intensity
        @test TabulatedSpectrum([0.5, 0.6, 0.7], Float32[1, 3, 1]).intensity == TabulatedSpectrum([0.5, 0.6, 0.7], [1, 3, 1]).intensity
        @test emission_fraction(half, 0.625, 0.6875) ≈ 2.9802321e-8 rtol = 1e-6
        # Very large intensity values still normalize
        huge = TabulatedSpectrum(wavelength=[0.5, 0.6], intensity=[1e308, 1e308])
        @test emission_fraction(huge, 0.5, 0.55) ≈ 0.5
        @test emission_fraction(huge, 0.5, 0.6) == 1.0
        # A band that ends on samples, and bands that tile the range
        @test emission_fraction(u, 0.52, 0.60) + emission_fraction(u, 0.50, 0.52) ≈ 1
        @test sum(emission_fraction(fine, a, b) for (a, b) in zip(0.45:0.01:0.74, 0.46:0.01:0.75)) ≈ 1
    end

    @testset "bin_fractions" begin
        g = GaussianSpectrum(center=0.60, fwhm=0.04)
        edges = range(0.40, 0.80; length=81)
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
        @test sum(bin_fractions(g, [0.58, 0.59, 0.6, 0.62])) ≈ only(bin_fractions(g, [0.58, 0.62]))
        # Integer edges and a tuple-free abstract vector are accepted; a view keeps its own indices
        @test bin_fractions(g, view(collect(edges), 40:42)) ≈ f[40:41]
        @test_throws ArgumentError bin_fractions(g, [0.5])
        @test_throws ArgumentError bin_fractions(g, [0.5, 0.5])
        @test_throws ArgumentError bin_fractions(g, [0.6, 0.5])
        @test_throws ArgumentError bin_fractions(g, [0.0, 0.5])
        @test_throws ArgumentError bin_fractions(g, [0.5, Inf])
        @test_throws ArgumentError bin_fractions(g, [0.5, NaN, 0.7])
    end

    @testset "a spectrum type from outside the package" begin
        line = LineSpectrum(0.6328)
        f = bin_fractions(line, [0.60, 0.63, 0.64, 0.70])
        @test f == [0.0, 1.0, 0.0]
        @test bin_fractions(line, [0.50, 0.60]) == [0.0]
        # A band is lo <= λ < hi: a line exactly on a bin edge is in the bin above it, once
        @test bin_fractions(LineSpectrum(0.6), [0.5, 0.6, 0.7]) == [0.0, 1.0]
        @test bin_fractions(LineSpectrum(0.5), [0.5, 0.6, 0.7]) == [1.0, 0.0]
        @test bin_fractions(LineSpectrum(0.7), [0.5, 0.6, 0.7]) == [0.0, 0.0]
        cam = IdealCamera(16, 16, 0.1)
        smld = sp_smld([sp_emitter(0.8, 0.8, 500.0), sp_emitter(0.3, 1.1, 200.0; id=2)], cam)
        @test spectral_photons(smld, [0.60, 0.63, 0.64]; spectrum=line) == [0.0 500.0; 0.0 200.0]
        cube, info = gen_spectral_images(GaussianPSF(0.13), smld => line; wavelength_edges=[0.60, 0.63, 0.64, 0.70])
        ref, _ = gen_images(smld, GaussianPSF(0.13))
        @test cube[:, :, 2, 1] == ref[:, :, 1]
        @test all(iszero, cube[:, :, [1, 3], 1])
        # A spectrum that does not keep the interface is refused, naming its type
        @test occursin("Greedy", sp_message(() -> bin_fractions(Greedy(), [0.5, 0.6, 0.7])))
        @test occursin("Negative", sp_message(() -> bin_fractions(Negative(), [0.5, 0.6, 0.7])))
        @test_throws MethodError bin_fractions(PlainDye(), [0.5, 0.6])
    end

    @testset "names" begin
        new_names = [:AbstractEmissionSpectrum, :GaussianSpectrum, :TabulatedSpectrum, :emission_fraction,
                     :bin_fractions, :emission_spectrum, :spectral_photons]
        @test all(in(names(SMLMSim)), vcat(new_names, [:gen_spectral_images, :SpectralImageInfo]))
        # The Core module exports the seven as well, and nothing else new. This is the list of its
        # exports before the spectra; a name added to Core on purpose is added here too.
        core_before = [
        :CTMC, :Core, :GenericFluor, :Line2D, :Line3D, :Molecule, :Nanoruler2D, :Nanoruler3D, :Nmer2D,
        :Nmer3D, :Pattern, :Pattern2D, :Pattern3D, :SMLMSimParams, :compute_equilibrium_distribution,
        :export, :get_next, :get_num_tracks, :get_state, :get_track, :get_tracks, :intensity_trace,
        :kinetic_model, :rotate!, :sample_discrete, :uniform2D, :uniform3D
        ]
        @test sort(names(SMLMSim.Core)) == sort(vcat(core_before, new_names))
    end

    @testset "the spectrum on a fluorophore" begin
        g = GaussianSpectrum(center=0.67, fwhm=0.04)
        @test emission_spectrum(GenericFluor()) === nothing
        @test emission_spectrum(GenericFluor(1e4, [-50.0 50.0; 1e-2 -1e-2])) === nothing
        @test GenericFluor(1e4, [-50.0 50.0; 1e-2 -1e-2]).spectrum === nothing
        dye = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0, spectrum=g)
        @test emission_spectrum(dye) === g
        @test dye.γ == 1e4 && dye.q == [-20.0 20.0; 5.0 -5.0]
        @test GenericFluor(1e4, [-20.0 20.0; 5.0 -5.0], g).spectrum === g
        # The two-argument form converts its arguments as it did before the spectrum field
        whole = GenericFluor(10000, [-50.0 50.0; 0.1 -0.1])
        @test whole.γ === 10000.0 && whole.spectrum === nothing
        @test GenericFluor(1 // 2, [-50.0 50.0; 0.1 -0.1]).γ === 0.5
        @test GenericFluor(1.0f4, Float32[-50 50; 1 -1]).γ === 1.0f4
        # Any rate matrix with a spectrum, by keyword
        three = [-60.0 10.0 50.0; 1.0 -1.0 0.0; 0.0 0.0 0.0]
        f3 = GenericFluor(1e4, three; spectrum=g)
        @test f3.q == three && emission_spectrum(f3) === g
        @test GenericFluor(10000, three; spectrum=g).γ === 10000.0
        @test_throws TypeError GenericFluor(photons=1e4, spectrum=0.67)
        # A molecule type from outside: none unless it declares one
        @test emission_spectrum(PlainDye()) === nothing
        @test emission_spectrum(LampDye()) == LineSpectrum(0.6)
        @test occursin("Emission spectrum", sprint(show, MIME"text/plain"(), dye))
        @test !occursin("spectrum", sprint(show, MIME"text/plain"(), GenericFluor()))
    end

    @testset "the simulation records the spectrum and is otherwise unchanged" begin
        g = GaussianSpectrum(center=0.67, fwhm=0.04)
        plain = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0)
        dye = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0, spectrum=g)
        cfg = StaticSMLMConfig(density=2.0, nframes=20, framerate=20.0)
        cam = IdealCamera(32, 32, 0.1)
        Random.seed!(11); a, ia = simulate(cfg; molecule=plain, camera=cam)
        Random.seed!(11); b, ib = simulate(cfg; molecule=dye, camera=cam)
        @test !isempty(a.emitters)
        same(p, q) = length(p.emitters) == length(q.emitters) &&
                     all(i -> all(fn -> getfield(p.emitters[i], fn) === getfield(q.emitters[i], fn),
                                  fieldnames(typeof(p.emitters[i]))), eachindex(p.emitters))
        @test same(a, b) && same(ia.smld_true, ib.smld_true) && same(ia.smld_model, ib.smld_model)
        for s in (b, ib.smld_true, ib.smld_model)
            @test s.metadata["emission_spectrum"] === g
            @test emission_spectrum(s) === g
        end
        for s in (a, ia.smld_true, ia.smld_model)
            @test !haskey(s.metadata, "emission_spectrum")
            @test emission_spectrum(s) === nothing
        end
        # Apart from the new key the metadata is the same
        @test collect(setdiff(keys(b.metadata), keys(a.metadata))) == ["emission_spectrum"]
        # With brightness the spectrum is still recorded
        Random.seed!(12); c, _ = simulate(cfg; molecule=dye, camera=cam, brightness=Uniform(0.5, 1.5))
        @test emission_spectrum(c) === g

        # kinetic_model called directly
        truth = sp_smld([sp_emitter(1.0, 1.0, 1.0), sp_emitter(2.0, 2.0, 1.0; id=2)], cam)
        on = [-1e-12 1e-12; 1.0 -1.0]
        k = kinetic_model(truth, GenericFluor(1e4, on, g), 5, 10.0; state1=1)
        @test emission_spectrum(k) === g
        @test !haskey(truth.metadata, "emission_spectrum")
        # A second run with another molecule records that molecule's spectrum, or none
        other = GaussianSpectrum(center=0.52, fwhm=0.03)
        @test emission_spectrum(kinetic_model(k, GenericFluor(1e4, on, other), 5, 10.0; state1=1)) === other
        again = kinetic_model(k, GenericFluor(1e4, on), 5, 10.0; state1=1)
        @test !haskey(again.metadata, "emission_spectrum")
        @test emission_spectrum(k) === g   # the input is not changed
        # A caller's own value under the key is not SMLMSim's to remove, and is not a spectrum
        own = sp_smld(truth.emitters, cam; metadata=Dict{String,Any}("emission_spectrum" => "Cy5"))
        kept = kinetic_model(own, GenericFluor(1e4, on), 5, 10.0; state1=1)
        @test kept.metadata["emission_spectrum"] == "Cy5"
        @test occursin("String", sp_message(() -> emission_spectrum(kept)))
    end

    @testset "spectral_photons" begin
        g = GaussianSpectrum(center=0.60, fwhm=0.04)
        cam = IdealCamera(16, 16, 0.1)
        ems = [sp_emitter(0.8, 0.8, 500.0), sp_emitter(0.3, 1.1, 200.0; id=2), sp_emitter(0.3, 1.1, 0.0; id=3)]
        edges = [0.50, 0.58, 0.60, 0.61, 0.70]
        f = bin_fractions(g, edges)
        recorded = sp_smld(ems, cam; metadata=Dict{String,Any}("emission_spectrum" => g))
        p = spectral_photons(recorded, edges)
        @test p isa Matrix{Float64} && size(p) == (3, 4)
        @test p == [500.0, 200.0, 0.0] * f'
        @test sum(p; dims=2) ≈ [500.0, 200.0, 0.0] .* sum(f)
        # A spectrum given wins over the one recorded
        line = LineSpectrum(0.605)
        @test spectral_photons(recorded, edges; spectrum=line) == [0 0 500.0 0; 0 0 200.0 0; 0 0 0 0]
        # No spectrum anywhere
        bare = sp_smld(ems, cam)
        @test occursin("records no emission spectrum", sp_message(() -> spectral_photons(bare, edges)))
        @test spectral_photons(bare, edges; spectrum=g) == p
        @test size(spectral_photons(sp_smld(empty(ems), cam), edges; spectrum=g)) == (0, 4)
        # Species joined into one data set keep only the first one's recorded spectrum: refused
        # unless the spectrum is given
        second = sp_smld(ems, cam; metadata=Dict{String,Any}("emission_spectrum" => line))
        for joined in (SMLMSim.SMLMData.cat_smld(recorded, second), SMLMSim.SMLMData.merge_smld(recorded, second))
            @test emission_spectrum(joined) === g
            @test occursin("joined", sp_message(() -> spectral_photons(joined, edges)))
            @test occursin("joined", sp_message(() -> gen_spectral_images(GaussianPSF(0.13), joined; wavelength_edges=edges)))
            @test size(spectral_photons(joined, edges; spectrum=g)) == (6, 4)
            @test size(first(gen_spectral_images(GaussianPSF(0.13), joined => g; wavelength_edges=edges)), 3) == 4
            # The rule is about the data set: also after kinetic_model records a spectrum on it
            rerun = kinetic_model(joined, GenericFluor(1e4, [-1e-12 1e-12; 1.0 -1.0]; spectrum=line), 2, 10.0; state1=1)
            @test emission_spectrum(rerun) === line
            @test occursin("joined", sp_message(() -> spectral_photons(rerun, edges)))
            @test size(spectral_photons(rerun, edges; spectrum=line), 2) == 4
        end
        # A data set type without metadata that declares its spectrum by a method
        lamp = LampSMLD(ems, cam, 1, 1)
        @test spectral_photons(lamp, edges) == spectral_photons(bare, edges; spectrum=line)
        @test first(gen_spectral_images(GaussianPSF(0.13), lamp; wavelength_edges=edges)) ==
              first(gen_spectral_images(GaussianPSF(0.13), bare => line; wavelength_edges=edges))
        # A data set type without metadata has no recorded spectrum, and takes one given
        nometa = BareSMLD(ems, cam, 1, 1)
        @test emission_spectrum(nometa) === nothing
        @test spectral_photons(nometa, edges; spectrum=g) == p
        @test occursin("records no emission spectrum", sp_message(() -> spectral_photons(nometa, edges)))
        @test first(gen_spectral_images(GaussianPSF(0.13), nometa => g; wavelength_edges=edges)) ==
              first(gen_spectral_images(GaussianPSF(0.13), bare => g; wavelength_edges=edges))
        @test_throws ArgumentError spectral_photons(recorded, [0.6, 0.5])
    end

    @testset "gen_spectral_images" begin
        psf = GaussianPSF(0.13)
        cam = IdealCamera(32, 24, 0.1)
        g = GaussianSpectrum(center=0.60, fwhm=0.04)
        r = GaussianSpectrum(center=0.68, fwhm=0.05)
        edges = [0.50, 0.57, 0.59, 0.60, 0.615, 0.66, 0.70, 0.76]   # uneven
        rng = Xoshiro(21)
        mk(n; frames=3, photons=1000.0) = [sp_emitter(3.2 * rand(rng), 2.4 * rand(rng), photons * (0.5 + rand(rng));
                                                      frame=rand(rng, 1:frames), id=i) for i in 1:n]
        a = sp_smld(mk(12), cam; n_frames=3, metadata=Dict{String,Any}("emission_spectrum" => g))
        b = sp_smld(mk(9), cam; n_frames=3, metadata=Dict{String,Any}("emission_spectrum" => r))
        fa, fb = bin_fractions(g, edges), bin_fractions(r, edges)
        ia, _ = gen_images(a, psf)
        ib, _ = gen_images(b, psf)

        @testset "one PSF: each bin is the image times the spectrum's share" begin
            cube, info = gen_spectral_images(psf, a; wavelength_edges=edges)
            @test cube isa Array{Float64,4} && size(cube) == (24, 32, 7, 3)
            @test all(k -> cube[:, :, k, :] == fa[k] .* ia, 1:7)
            @test info isa SpectralImageInfo
            @test info.output_size == (24, 32, 7, 3) && info.frames_generated == 3 && info.n_psfs == 1
            @test info.n_photons_total ≈ sum(e.photons for e in a.emitters)
            @test info.backend == :cpu && info.device_id == -1 && info.elapsed_s >= 0
            # Photons are conserved up to what leaves the bins and the pixel grid
            @test sum(cube) ≈ sum(fa) * sum(ia)
            @test sum(cube) <= info.n_photons_total
        end

        @testset "species add" begin
            cube, info = gen_spectral_images(psf, a, b; wavelength_edges=edges)
            only_a, _ = gen_spectral_images(psf, a; wavelength_edges=edges)
            only_b, _ = gen_spectral_images(psf, b; wavelength_edges=edges)
            @test cube == only_a .+ only_b
            @test info.n_photons_total ≈ sum(e.photons for e in a.emitters) + sum(e.photons for e in b.emitters)
            @test all(k -> cube[:, :, k, :] ≈ fa[k] .* ia .+ fb[k] .* ib, 1:7)
        end

        @testset "a spectrum paired with the data set" begin
            bare = sp_smld(a.emitters, cam; n_frames=3)
            cube, _ = gen_spectral_images(psf, bare => g; wavelength_edges=edges)
            @test cube == first(gen_spectral_images(psf, a; wavelength_edges=edges))
            # The pair's spectrum wins over the recorded one
            cube, _ = gen_spectral_images(psf, a => r; wavelength_edges=edges)
            @test all(k -> cube[:, :, k, :] == fb[k] .* ia, 1:7)
            @test occursin("records no emission spectrum",
                           sp_message(() -> gen_spectral_images(psf, bare; wavelength_edges=edges)))
        end

        @testset "a PSF that follows wavelength" begin
            # Three PSFs over seven bins; bins with the same PSF object share a render
            widths = [0.11, 0.11, 0.12, 0.12, 0.12, 0.14, 0.14]
            centers = [(edges[k] + edges[k+1]) / 2 for k in 1:7]
            seen = Float64[]
            by_wavelength = λ -> (push!(seen, λ); GaussianPSF(widths[findfirst(≈(λ), centers)]))
            cube, info = gen_spectral_images(by_wavelength, a, b; wavelength_edges=edges)
            @test seen ≈ centers           # called once per bin, with the bin's center
            @test info.n_psfs == 3
            for k in 1:7
                pa, _ = gen_images(a, GaussianPSF(widths[k]))
                pb, _ = gen_images(b, GaussianPSF(widths[k]))
                @test cube[:, :, k, :] == fa[k] .* pa .+ fb[k] .* pb
            end
            # The do-block form
            again, _ = gen_spectral_images(a, b; wavelength_edges=edges) do λ
                GaussianPSF(widths[findfirst(≈(λ), centers)])
            end
            @test again == cube
            # The function gets the exact center of a bin whatever the edges' number type
            got = Float64[]
            gen_spectral_images(λ -> (push!(got, λ); psf), a => g; wavelength_edges=Float32[0.5, nextfloat(0.5f0), 0.75])
            @test got == [(0.5 + Float64(nextfloat(0.5f0))) / 2, (Float64(nextfloat(0.5f0)) + 0.75) / 2]
            @test 0.5 < got[1] < Float64(nextfloat(0.5f0)) < got[2] < 0.75
            # Rational edges: the center is computed exactly before it becomes a Float64
            got = Float64[]
            gen_spectral_images(λ -> (push!(got, λ); psf), a => g; wavelength_edges=[531 // 1000, 532 // 1000])
            @test got == [0.5315]
            # in any rational or integer type, without overflow, rounded once
            center_of(e) = (c = Float64[]; gen_spectral_images(λ -> (push!(c, λ); psf), a => LineSpectrum(Float64(e[1])); wavelength_edges=e); only(c))
            @test center_of([1 // 2, 501 // 1000 + 1 // 10^16]) == 0.5005000000000001
            @test center_of(Rational{Int16}[53 // 100, 532 // 999]) == Float64((big(53) // 100 + big(532) // 999) / 2)
            @test center_of([2^53 + 1, 2^53 + 3]) == 2.0^53 + 2
            @test center_of(Float32[0.5, 0.75]) == 0.625
            @test_throws ArgumentError gen_spectral_images(psf, a => g; wavelength_edges=[big"1e400", big"2e400"])
            @test_throws ArgumentError gen_spectral_images(psf, a => g; wavelength_edges=[big"1e-400", big"2e-400"])
            # A new PSF for every bin still renders correctly, one render per bin
            _, info = gen_spectral_images(λ -> GaussianPSF(0.2 * λ), a; wavelength_edges=edges)
            @test info.n_psfs == 7
            @test occursin("not a PSF", sp_message(() -> gen_spectral_images(λ -> 0.13, a; wavelength_edges=edges)))
            @test occursin("first argument", sp_message(() -> gen_spectral_images(0.13, a; wavelength_edges=edges)))
            @test occursin("first argument", sp_message(() -> gen_spectral_images(a, b; wavelength_edges=edges)))
        end

        @testset "bins with the same PSF share one render" begin
            # Two PSF objects over seven bins, three frames, two species: each PSF renders once
            # per frame and species that has records and light in its bins, not once per bin
            p1, p2 = Counting(0.12), Counting(0.14)
            pick = λ -> λ < 0.61 ? p1 : p2
            cube, info = gen_spectral_images(pick, a, b; wavelength_edges=edges, threaded=false)
            frames_a = length(unique(e.frame for e in a.emitters))
            frames_b = length(unique(e.frame for e in b.emitters))
            @test info.n_psfs == 2
            @test p1.renders[] == frames_a + frames_b && p2.renders[] == frames_a + frames_b
            for k in 1:7
                σ = (edges[k] + edges[k+1]) / 2 < 0.61 ? 0.12 : 0.14
                @test cube[:, :, k, :] == fa[k] .* first(gen_images(a, GaussianPSF(σ))) .+ fb[k] .* first(gen_images(b, GaussianPSF(σ)))
            end
            # A species with no light in a PSF's bins is not rendered through it
            q1, q2 = Counting(0.12), Counting(0.14)
            gen_spectral_images(λ -> λ < 0.61 ? q1 : q2, a => LineSpectrum(0.58); wavelength_edges=edges, threaded=false)
            @test q1.renders[] == frames_a && q2.renders[] == 0
        end

        @testset "bins that hold almost none of a species' photons" begin
            # A narrow Gaussian at 0.52: the bin from 0.70 to 0.76 holds a fraction far below 1e-12
            narrow_g = GaussianSpectrum(center=0.52, fwhm=0.02)
            fn = bin_fractions(narrow_g, edges)
            @test 0 < fn[7] < 1e-12 && fn[1] > 0.1
            near, far = Counting(0.12), Counting(0.14)
            pick = λ -> λ < 0.68 ? near : far
            cube, _ = gen_spectral_images(pick, a => narrow_g; wavelength_edges=edges, threaded=false)
            @test all(iszero, cube[:, :, 7, :]) && far.renders[] == 0 && near.renders[] > 0
            @test cube[:, :, 1, :] == fn[1] .* first(gen_images(a, GaussianPSF(0.12)))
            # min_fraction = 0 renders every bin that holds any light
            cube, _ = gen_spectral_images(pick, a => narrow_g; wavelength_edges=edges, min_fraction=0, threaded=false)
            @test cube[:, :, 7, :] == fn[7] .* first(gen_images(a, GaussianPSF(0.14)))
            @test sum(cube[:, :, 7, :]) > 0 && far.renders[] > 0
            # A bin holding exactly min_fraction is rendered; one just below it is not
            at, _ = gen_spectral_images(psf, a => g; wavelength_edges=edges, min_fraction=fa[3])
            above, _ = gen_spectral_images(psf, a => g; wavelength_edges=edges, min_fraction=nextfloat(fa[3]))
            @test at[:, :, 3, :] == fa[3] .* ia && all(iszero, above[:, :, 3, :])
            # A larger cut drops more
            cube, _ = gen_spectral_images(psf, a => g; wavelength_edges=edges, min_fraction=0.1)
            @test [any(!iszero, cube[:, :, k, :]) for k in 1:7] == (fa .>= 0.1)
            @test_throws ArgumentError gen_spectral_images(psf, a => g; wavelength_edges=edges, min_fraction=-1e-3)
            @test_throws ArgumentError gen_spectral_images(psf, a => g; wavelength_edges=edges, min_fraction=NaN)
        end

        @testset "light from outside the pixel grid" begin
            # A strip 8 pixels tall: one emitter on it, one 0.15 μm above its top edge, one far away
            strip = IdealCamera(64, 8, 0.1)
            on = sp_emitter(3.2, 0.4, 1000.0)
            near = sp_emitter(2.0, -0.15, 1000.0; id=2)
            far = sp_emitter(4.0, -5.0, 1000.0; id=3)
            one(e...) = sp_smld(collect(e), strip)
            narrow = [0.55, 0.65]
            total(s; support) = sum(first(gen_spectral_images(psf, s => g; wavelength_edges=narrow, support=support)))
            # The emitter above the strip puts its tail on it
            tail = total(one(near); support=1.0)
            @test 20 < tail < 500
            cube, _ = gen_spectral_images(psf, one(near) => g; wavelength_edges=narrow, support=1.0)
            @test sum(cube[1, :, 1, 1]) > sum(cube[2, :, 1, 1]) > sum(cube[8, :, 1, 1])
            @test argmax(vec(sum(cube[:, :, 1, 1]; dims=1))) in (20, 21)
            # One beyond the support radius adds nothing, exactly
            @test total(one(far); support=1.0) == 0.0
            @test first(gen_spectral_images(psf, one(on, near, far) => g; wavelength_edges=narrow, support=1.0)) ==
                  first(gen_spectral_images(psf, one(on, near) => g; wavelength_edges=narrow, support=1.0))
            # Every support gives what gen_images gives for the same records
            for support in (1.0, 0.3, Inf, (1.0, 5.0, 0.0, 0.8))
                c, _ = gen_spectral_images(psf, one(on, near, far) => g; wavelength_edges=narrow, support=support)
                ref, _ = gen_images(one(on, near, far), psf; support=support)
                @test c[:, :, 1, :] == only(bin_fractions(g, narrow)) .* ref
            end
            # The support of a number is a square region, as in gen_images: an emitter diagonally
            # off a corner, farther than `support` from it but with its square on the grid, adds
            # its light there; one whose square misses the grid adds nothing
            corner = one(sp_emitter(-0.09, -0.09, 1000.0))
            c, _ = gen_spectral_images(psf, corner => g; wavelength_edges=narrow, support=0.1)
            @test c[:, :, 1, :] == only(bin_fractions(g, narrow)) .* first(gen_images(corner, psf; support=0.1))
            @test sum(c) > 1
            @test total(one(sp_emitter(-0.11, 0.4, 1000.0)); support=0.1) == 0.0
            # An emitter exactly at the reach of the grid's edge is treated as integrate_pixels treats
            # it, on all four sides (the strip spans 0 to 6.4 in x and 0 to 0.8 in y)
            at_reach(lo, hi) = (lo - 1.0, prevfloat(lo - 1.0), nextfloat(lo - 1.0), hi + 1.0, prevfloat(hi + 1.0), nextfloat(hi + 1.0))
            for (x, y) in vcat([(3.2, y) for y in at_reach(0.0, 0.8)], [(x, 0.4) for x in at_reach(0.0, 6.4)])
                s = one(sp_emitter(x, y, 1e6))
                c, _ = gen_spectral_images(psf, s => g; wavelength_edges=narrow, support=1.0)
                ref, _ = gen_images(s, psf; support=1.0)
                @test c[:, :, 1, :] == only(bin_fractions(g, narrow)) .* ref
            end
        end

        @testset "a camera to render onto" begin
            # A strip of the field: rows 9 to 16 of the 24, all 32 columns, from explicit pixel edges
            strip = IdealCamera(collect(cam.pixel_edges_x), collect(cam.pixel_edges_y[9:17]))
            cube, info = gen_spectral_images(psf, a, b; wavelength_edges=edges, camera=strip, support=1.0)
            @test size(cube) == (8, 32, 7, 3)
            # It is what the same records give on a data set built on the strip
            on_strip(s) = sp_smld(s.emitters, strip; n_frames=3)
            @test all(k -> cube[:, :, k, :] == fa[k] .* first(gen_images(on_strip(a), psf; support=1.0)) .+
                                               fb[k] .* first(gen_images(on_strip(b), psf; support=1.0)), 1:7)
            # and, with the whole PSF computed, the strip's rows of the full image
            full, _ = gen_spectral_images(psf, a, b; wavelength_edges=edges)
            part, _ = gen_spectral_images(psf, a, b; wavelength_edges=edges, camera=strip)
            @test part ≈ full[9:16, :, :, :] rtol = 1e-12
            @test info.n_photons_total ≈ sum(e.photons for e in a.emitters) + sum(e.photons for e in b.emitters)
            # Data sets on different grids need the camera said
            other = sp_smld(b.emitters, IdealCamera(32, 24, 0.2); n_frames=3)
            @test occursin("`camera`", sp_message(() -> gen_spectral_images(psf, a, other => r; wavelength_edges=edges)))
            c, _ = gen_spectral_images(psf, a, other => r; wavelength_edges=edges, camera=cam)
            @test c == first(gen_spectral_images(psf, a, b; wavelength_edges=edges))

            # From simulate: a strip cut from a wide field is lit to its edge rows; a field
            # simulated on the strip alone is dimmer there, with nothing outside it
            on = GenericFluor(1e4, [-1e-12 1e-12; 1.0 -1.0]; spectrum=g)
            cfg = StaticSMLMConfig(density=40.0, nframes=1, framerate=10.0, minphotons=1.0)
            point = Nmer2D(n=1, d=0.0)
            wide = IdealCamera(256, 40, 0.1)
            lane = IdealCamera(collect(wide.pixel_edges_x), collect(wide.pixel_edges_y[17:25]))   # rows 17 to 24
            Random.seed!(41); _, info_wide = simulate(cfg; molecule=on, pattern=point, camera=wide, state1=1)
            cube, _ = gen_spectral_images(psf, info_wide.smld_model; wavelength_edges=[0.5, 0.7], camera=lane, support=1.0)
            rows = vec(sum(cube; dims=(2, 3, 4)))
            @test (rows[1] + rows[8]) / 2 > 0.85 * (rows[4] + rows[5]) / 2
            Random.seed!(42); _, info_lane = simulate(cfg; molecule=on, pattern=point, camera=IdealCamera(256, 8, 0.1), state1=1)
            alone, _ = gen_spectral_images(psf, info_lane.smld_model; wavelength_edges=[0.5, 0.7], support=1.0)
            rows = vec(sum(alone; dims=(2, 3, 4)))
            @test (rows[1] + rows[8]) / 2 < 0.8 * (rows[4] + rows[5]) / 2
        end

        @testset "frames and datasets" begin
            ems = [sp_emitter(1.0, 1.0, 100.0; frame=1), sp_emitter(2.0, 1.0, 200.0; frame=2, id=2),
                   sp_emitter(1.5, 1.5, 400.0; frame=2, dataset=2, id=3), sp_emitter(2.5, 0.5, 800.0; frame=4, id=4)]
            s = sp_smld(ems, cam; n_frames=4, n_datasets=2)
            cube, info = gen_spectral_images(psf, s => g; wavelength_edges=edges)
            @test size(cube, 4) == 4 && info.n_photons_total == 1100.0
            @test all(iszero, cube[:, :, :, 3])
            for (frames, dataset) in ((2:2, 1), ([4, 1], 1), (1:4, 2), ([2, 2], 1), (Int[], 1), (5:6, 1))
                c, i = gen_spectral_images(psf, s => g; wavelength_edges=edges, frames=frames, dataset=dataset)
                ref, iref = gen_images(s, psf; frames=frames, dataset=dataset)
                @test size(c) == (24, 32, 7, length(frames))
                @test all(k -> c[:, :, k, :] == fa[k] .* ref, 1:7)
                @test i.n_photons_total == iref.n_photons_total && i.frames_generated == length(frames)
            end
            # Data sets with different lengths need the frames said
            longer = sp_smld(ems, cam; n_frames=6)
            @test occursin("n_frames", sp_message(() -> gen_spectral_images(psf, s => g, longer => r; wavelength_edges=edges)))
            c, _ = gen_spectral_images(psf, s => g, longer => r; wavelength_edges=edges, frames=1:2)
            @test size(c, 4) == 2
        end

        @testset "arguments" begin
            other_cam = sp_smld(a.emitters, IdealCamera(32, 24, 0.2); n_frames=3)
            @test occursin("pixel grids", sp_message(() -> gen_spectral_images(psf, a, other_cam => r; wavelength_edges=edges)))
            @test occursin("at least one", sp_message(() -> gen_spectral_images(psf; wavelength_edges=edges)))
            @test_throws ArgumentError gen_spectral_images(psf, a; wavelength_edges=[0.6, 0.5])
            @test_throws UndefKeywordError gen_spectral_images(psf, a)
            # Cameras with the same pixel edges in different number types: each species is
            # rendered on its own
            ex, ey = collect(0.0:0.125:3.0), collect(0.0:0.125:2.0)   # exact in both number types
            cam64, cam32 = IdealCamera(ex, ey), IdealCamera(Float32.(ex), Float32.(ey))
            @test cam32.pixel_edges_x == cam64.pixel_edges_x && eltype(cam32.pixel_edges_x) == Float32
            a64 = sp_smld(a.emitters, cam64; n_frames=3)
            b32 = sp_smld(b.emitters, cam32; n_frames=3)
            c, _ = gen_spectral_images(psf, a64 => g, b32 => r; wavelength_edges=edges)
            @test all(k -> c[:, :, k, :] == fa[k] .* first(gen_images(a64, psf)) .+ fb[k] .* first(gen_images(b32, psf)), 1:7)
            c, _ = gen_spectral_images(psf, sp_smld(empty(a.emitters), cam32; n_frames=3) => g, a64 => g; wavelength_edges=edges)
            @test all(k -> c[:, :, k, :] == fa[k] .* first(gen_images(a64, psf)), 1:7)
            # A render that fails makes the call throw, with several PSFs too, whatever the thread count
            bad = λ -> λ < 0.6 ? psf : WrongShape()
            failed = try gen_spectral_images(bad, a; wavelength_edges=edges); nothing catch e; e end
            @test failed !== nothing && occursin("DimensionMismatch", sprint(showerror, failed))
            # A PSF type whose pixel integration returns the wrong shape is refused
            @test_throws DimensionMismatch gen_spectral_images(WrongShape(), a; wavelength_edges=edges)
            # A species whose spectrum misses the bins adds nothing
            c, info = gen_spectral_images(psf, a, b => LineSpectrum(0.9); wavelength_edges=edges)
            @test c == first(gen_spectral_images(psf, a; wavelength_edges=edges))
            # No records at all
            empty_set = sp_smld(empty(a.emitters), cam; n_frames=3)
            c, info = gen_spectral_images(psf, empty_set => g; wavelength_edges=edges)
            @test all(iszero, c) && size(c) == (24, 32, 7, 3) && info.n_photons_total == 0.0
            # 3D records through a 2D PSF, and Float32 photons
            e3 = [Emitter3DFit{Float64}(1.0, 1.2, 0.3, 700.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0; frame=1, dataset=1, track_id=1, id=1)]
            s3 = sp_smld(e3, cam)
            c, _ = gen_spectral_images(psf, s3 => g; wavelength_edges=edges)
            @test c[:, :, 3, :] == fa[3] .* first(gen_images(s3, psf))
            e32 = [Emitter2DFit{Float32}(1.0f0, 1.2f0, 700.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0, 0.0f0; frame=1, dataset=1, track_id=1, id=1)]
            c, _ = gen_spectral_images(psf, sp_smld(e32, cam) => g; wavelength_edges=edges)
            # With all the photons in one bin, the cube rounded to Float32 is gen_images' image
            whole, _ = gen_spectral_images(psf, sp_smld(e32, cam) => LineSpectrum(0.6); wavelength_edges=[0.5, 0.7])
            ref32, _ = gen_images(sp_smld(e32, cam), psf)
            @test eltype(ref32) == Float32 && Float32.(whole[:, :, 1, :]) == ref32
            @test eltype(c) == Float64
            @test sum(c) ≈ 700 * sum(fa) rtol = 1e-3
        end

        @testset "the threaded render in a process with four threads" begin
            program = joinpath(mktempdir(), "threaded_render.jl")
            write(program, SP_THREADED_PROGRAM)
            cmd = `$(Base.julia_cmd()) --threads=4 --project=$(Base.active_project()) $program`
            out = IOBuffer()
            ok = success(pipeline(cmd; stdout=out, stderr=stderr))
            @test ok
            @test occursin("threaded render checked on 4 threads", String(take!(out)))
        end

        @testset "threads do not change the result" begin
            widths = λ -> GaussianPSF(round(0.2 * λ; digits=2))
            x, ix = gen_spectral_images(widths, a, b; wavelength_edges=edges, support=0.8, threaded=true)
            y, iy = gen_spectral_images(widths, a, b; wavelength_edges=edges, support=0.8, threaded=false)
            @test x == y && ix.n_psfs == iy.n_psfs
            # No PSF object is used by two renders at once, with one PSF over many frames or several
            many = sp_smld([sp_emitter(3.2 * rand(rng), 2.4 * rand(rng), 500.0; frame=f, id=f) for f in 1:24], cam; n_frames=24)
            one_psf = Counting(0.13)
            x, _ = gen_spectral_images(one_psf, many => g; wavelength_edges=edges, threaded=true)
            @test one_psf.overlaps[] == 0 && one_psf.renders[] == 24
            @test x == first(gen_spectral_images(psf, many => g; wavelength_edges=edges, threaded=false))
            w1, w2, w3 = Counting(0.11), Counting(0.13), Counting(0.15)
            x, info = gen_spectral_images(λ -> λ < 0.59 ? w1 : λ < 0.63 ? w2 : w3, many => g; wavelength_edges=edges, threaded=true)
            @test info.n_psfs == 3 && w1.overlaps[] + w2.overlaps[] + w3.overlaps[] == 0
            @test w1.renders[] == w2.renders[] == w3.renders[] == 24
            @test x == first(gen_spectral_images(λ -> GaussianPSF(λ < 0.59 ? 0.11 : λ < 0.63 ? 0.13 : 0.15), many => g;
                                                 wavelength_edges=edges, threaded=false))
        end

        @testset "end to end from simulate" begin
            green = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0, spectrum=GaussianSpectrum(center=0.52, fwhm=0.035))
            red = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0, spectrum=GaussianSpectrum(center=0.67, fwhm=0.040))
            cfg = StaticSMLMConfig(density=2.0, nframes=5, framerate=20.0)
            Random.seed!(31); _, info_a = simulate(cfg; molecule=green, camera=cam)
            Random.seed!(32); _, info_b = simulate(cfg; molecule=red, camera=cam)
            sa, sb = info_a.smld_model, info_b.smld_model
            grid = range(0.45, 0.75; length=31)
            cube, info = gen_spectral_images(psf, sa, sb; wavelength_edges=grid)
            @test size(cube) == (24, 32, 30, 5)
            # Summed over pixels and frames, the two species sit at their own wavelengths
            per_bin = vec(sum(cube; dims=(1, 2, 4)))
            centers = (grid[1:end-1] .+ grid[2:end]) ./ 2
            lo, hi = centers .< 0.595, centers .>= 0.595
            @test sum(per_bin[lo] .* centers[lo]) / sum(per_bin[lo]) ≈ 0.52 atol = 0.003
            @test sum(per_bin[hi] .* centers[hi]) / sum(per_bin[hi]) ≈ 0.67 atol = 0.003
            @test sum(per_bin) ≈ sum(first(gen_images(sa, psf))) + sum(first(gen_images(sb, psf))) rtol = 1e-3
        end
    end
end
