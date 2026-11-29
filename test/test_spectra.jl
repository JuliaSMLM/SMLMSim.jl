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

struct PlainDye <: Molecule end
struct LampDye <: Molecule end
SMLMSim.emission_spectrum(::LampDye) = LineSpectrum(0.6)
end

using .OutsideSpectra: LineSpectrum, Greedy, Negative, PlainDye, LampDye

sp_emitter(x, y, photons; frame=1, dataset=1, id=1) =
    Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0; frame=frame, dataset=dataset, track_id=id, id=id)
sp_smld(emitters, camera; n_frames=1, n_datasets=1, metadata=Dict{String,Any}()) =
    BasicSMLD(emitters, camera, n_frames, n_datasets, metadata)
sp_message(f) = try f(); "" catch e; e isa ArgumentError ? e.msg : rethrow() end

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
        # The same samples are the same spectrum
        @test TabulatedSpectrum([0.5, 0.6, 0.7], [0, 4, 0]) == TabulatedSpectrum(wavelength=[0.5, 0.6, 0.7], intensity=[0.0, 4.0, 0.0])
        @test hash(TabulatedSpectrum([0.5, 0.6, 0.7], [0, 4, 0])) == hash(TabulatedSpectrum([0.5, 0.6, 0.7], [0.0, 4.0, 0.0]))
        @test TabulatedSpectrum([0.5, 0.6, 0.7], [0, 4, 0]) != TabulatedSpectrum([0.5, 0.6, 0.7], [1, 4, 0])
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

    @testset "the spectrum on a fluorophore" begin
        g = GaussianSpectrum(center=0.67, fwhm=0.04)
        @test emission_spectrum(GenericFluor()) === nothing
        @test emission_spectrum(GenericFluor(1e4, [-50.0 50.0; 1e-2 -1e-2])) === nothing
        @test GenericFluor(1e4, [-50.0 50.0; 1e-2 -1e-2]).spectrum === nothing
        dye = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0, spectrum=g)
        @test emission_spectrum(dye) === g
        @test dye.γ == 1e4 && dye.q == [-20.0 20.0; 5.0 -5.0]
        @test GenericFluor(1e4, [-20.0 20.0; 5.0 -5.0], g).spectrum === g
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
            # A new PSF for every bin still renders correctly, one render per bin
            _, info = gen_spectral_images(λ -> GaussianPSF(0.2 * λ), a; wavelength_edges=edges)
            @test info.n_psfs == 7
            @test occursin("not a PSF", sp_message(() -> gen_spectral_images(λ -> 0.13, a; wavelength_edges=edges)))
            @test occursin("first argument", sp_message(() -> gen_spectral_images(0.13, a; wavelength_edges=edges)))
            @test occursin("first argument", sp_message(() -> gen_spectral_images(a, b; wavelength_edges=edges)))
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
            # An emitter exactly at the reach of the grid's edge is treated as integrate_pixels treats it
            for y in (-1.0, prevfloat(-1.0), nextfloat(-1.0), 1.8, prevfloat(1.8), nextfloat(1.8))
                s = one(sp_emitter(3.2, y, 1e6))
                c, _ = gen_spectral_images(psf, s => g; wavelength_edges=narrow, support=1.0)
                ref, _ = gen_images(s, psf; support=1.0)
                @test c[:, :, 1, :] == only(bin_fractions(g, narrow)) .* ref
            end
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
            @test occursin("pixel grid", sp_message(() -> gen_spectral_images(psf, a, other_cam => r; wavelength_edges=edges)))
            @test occursin("at least one", sp_message(() -> gen_spectral_images(psf; wavelength_edges=edges)))
            @test_throws ArgumentError gen_spectral_images(psf, a; wavelength_edges=[0.6, 0.5])
            @test_throws UndefKeywordError gen_spectral_images(psf, a)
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
            @test eltype(c) == Float64
            @test sum(c) ≈ 700 * sum(fa) rtol = 1e-3
        end

        @testset "threads do not change the result" begin
            widths = λ -> GaussianPSF(round(0.2 * λ; digits=2))
            x, ix = gen_spectral_images(widths, a, b; wavelength_edges=edges, support=0.8, threaded=true)
            y, iy = gen_spectral_images(widths, a, b; wavelength_edges=edges, support=0.8, threaded=false)
            @test x == y && ix.n_psfs == iy.n_psfs
        end

        @testset "end to end from simulate" begin
            green = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0, spectrum=GaussianSpectrum(center=0.52, fwhm=0.035))
            red = GenericFluor(photons=1e4, k_off=20.0, k_on=5.0, spectrum=GaussianSpectrum(center=0.67, fwhm=0.040))
            cfg = StaticSMLMConfig(density=2.0, nframes=5, framerate=20.0)
            Random.seed!(31); sa, _ = simulate(cfg; molecule=green, camera=cam)
            Random.seed!(32); sb, _ = simulate(cfg; molecule=red, camera=cam)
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
