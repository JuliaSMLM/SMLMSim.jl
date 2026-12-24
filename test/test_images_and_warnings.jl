# Images hold the light a camera would see, and warnings about settings show in every run: one test set for each fault
# found by comparing the package with theory. Simulated data only.
using SMLMSim
using SMLMSim: SMLMSim
using MicroscopePSFs
using Random
using Statistics
using Test

const ID = SMLMSim.InteractionDiffusion
const QUIET = Base.CoreLogging.Warn

fit(x, y; photons=1.0, frame=1, id=1) =
    Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0; σ_xy=0.0, frame=frame, track_id=id, id=id)

page(parts...) = read(joinpath(pkgdir(SMLMSim), parts...), String)

@testset "images are made from the true positions" begin
    psf = GaussianPSF(0.13)
    params = StaticSMLMConfig(density=0.5, nframes=20, ndatasets=1)
    camera = IdealCamera(32, 32, 0.1)
    Random.seed!(1)
    on = GenericFluor(1e4, [-1.0 1.0; 50.0 -50.0])
    noisy, info = simulate(params; molecule=on, camera=camera)
    warned = (:warn, r"carry localization error.*info.smld_model")
    # every call, not once per session
    @test_logs(warned, warned, respect_maxlog=true, min_level=QUIET,
               (gen_images(noisy, psf; frames=[1]); gen_images(noisy, psf; frames=[2])))
    @test_logs warned min_level=QUIET gen_spectral_images(
        psf, noisy => GaussianSpectrum(center=0.6, fwhm=0.03); wavelength_edges=[0.5, 0.7], frames=[1])
    @test_logs min_level=QUIET gen_images(info.smld_model, psf; frames=[1])
    odd = BasicSMLD(info.smld_model.emitters, camera, 20, 1, Dict{String,Any}("simulation_type" => missing))
    @test_logs min_level=QUIET gen_images(odd, psf; frames=[1])
    diffusing, _ = simulate(DiffusionSMLMConfig(t_max=0.1, box_size=2.0))
    @test_logs min_level=QUIET gen_images(diffusing, psf)
    # a molecule that stands still stays put in the images of the true positions
    still, info = simulate(params; molecule=on, starting_conditions=[fit(1.6, 1.6)], camera=camera, state1=1)
    centers = 0.05:0.1:3.15
    cx(s) = [sum(im .* centers') / sum(im) for im in eachslice(gen_images(s, psf)[1]; dims=3) if sum(im) > 0]
    @test length(cx(info.smld_model)) > 10 && all(x -> isapprox(x, 1.6; atol=1e-6), cx(info.smld_model))
    # the examples a user copies
    for text in (page("README.md"), page("src", "SMLMSim.jl"), page("docs", "src", "images.md"))
        @test !occursin(r"gen_images?\(\s*smld_noisy", text)
    end
end

@testset "the detection threshold takes no light from the images" begin
    # 1000 molecules, about 10,000 blinks: the light is the emission rate times the time in the bright state
    k_on, k_off, γ, framerate, n = 0.5, 50.0, 1e4, 50.0, 1000
    params = StaticSMLMConfig(minphotons=50, nframes=1000, ndatasets=1, framerate=framerate)
    start = [fit(3.0 + 0.01i, 5.0; id=i) for i in 1:n]
    Random.seed!(2)
    noisy, info = simulate(params; molecule=GenericFluor(γ, [-k_off k_off; k_on -k_on]), starting_conditions=start)
    model = info.smld_model.emitters
    expected = n * γ * params.nframes / framerate * k_on / (k_on + k_off)
    @test sum(e -> e.photons, model) ≈ expected rtol = 0.045   # 3 standard errors; 7.5% was missing
    @test minimum(e -> e.photons, model) < 1 && all(e -> e.photons > 0, model)
    # the localizations are the records at or above the threshold, in the same order
    bright = filter(e -> e.photons >= 50 * (1 - 1e-9), model)
    key(e) = (e.dataset, e.frame, e.track_id, e.photons)
    @test key.(noisy.emitters) == key.(bright) && length(bright) < length(model)
    @test info.n_localizations == length(noisy.emitters)
    # and noise added to the model by hand needs, and takes, the threshold
    @test key.(apply_noise(info.smld_model, 0.13; minphotons=50).emitters) == key.(noisy.emitters)
    m3 = BasicSMLD([Emitter3DFit{Float64}(1.0, 1.0, 0.0, p, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0; track_id=1) for p in (2.0, 60.0)],
                   IdealCamera(32, 32, 0.1), 1, 1)
    @test [e.photons for e in apply_noise(m3, [0.13, 0.13, 0.39]; minphotons=50).emitters] == [60.0]
    @test length(apply_noise(m3, [0.13, 0.13, 0.39]).emitters) == 2
    # a whole frame at exactly the threshold is localized: rounding does not decide
    params = StaticSMLMConfig(minphotons=100, nframes=1000, ndatasets=1, framerate=100.0)
    noisy, info = simulate(params; molecule=GenericFluor(γ, [-k_off k_off; 5.0 -5.0]), starting_conditions=start[1:100])
    whole(s) = count(e -> e.photons > 100 * (1 - 1e-6), s.emitters)
    @test whole(info.smld_model) > 1000
    @test whole(noisy) == whole(info.smld_model) == length(noisy.emitters)
end

@testset "light from beyond the camera reaches its edge pixels" begin
    psf = GaussianPSF(0.13)
    camera = IdealCamera(32, 32, 0.1)
    edges = collect(-1.0:0.1:4.2)
    grid = -0.975:0.05:4.175                                  # an even sheet of light, 4 molecules per pixel
    sheet = BasicSMLD(vec([fit(x, y) for x in grid, y in grid]), IdealCamera(edges, edges), 1, 1)
    image = gen_images(sheet, psf; camera=camera)[1][:, :, 1]
    @test size(image) == (32, 32)
    @test all(v -> isapprox(v, 4.0; rtol=1e-3), image)
    # the same molecules without those beyond the camera: the outermost row loses a third
    inside = BasicSMLD(filter(e -> 0 < e.x < 3.2 && 0 < e.y < 3.2, sheet.emitters), camera, 1, 1)
    dark = gen_images(inside, psf)[1][:, :, 1]
    @test 0.6 < dark[1, 16] / dark[16, 16] < 0.7
    # the noise model is that of the camera rendered onto
    scmos = SCMOSCamera(32, 32, 0.1, 1.6; offset=100.0)
    @test mean(gen_images(sheet, psf; camera=scmos, camera_noise=true)[1]) > 90
end

@testset "a setting's warning shows in every run" begin
    Random.seed!(5)
    run(; kw...) = simulate(DiffusionSMLMConfig(; density=0.5, box_size=2.0, t_max=0.2, dt=0.01, kw...);
                            override_count=1)   # one molecule: nothing to pair with
    @test_logs((:warn, r"camera_exposure=0.053"), (:warn, r"camera_exposure=0.001"), respect_maxlog=true,
               min_level=QUIET, (run(camera_exposure=0.053); run(camera_exposure=0.001)))
    big, bigger = IdealCamera(30, 30, 0.1), IdealCamera(40, 40, 0.1)
    p = DiffusionSMLMConfig(density=0.5, box_size=2.0, t_max=0.1, r_react=0.0)
    @test_logs((:warn, r"0.0 to 3.0"), (:warn, r"0.0 to 4.0"), respect_maxlog=true, min_level=QUIET,
               (simulate(p; camera=big); simulate(p; camera=bigger)))
end

@testset "the support region written in the manual holds light" begin
    text = page("docs", "src", "images.md")
    found = [parse.(Float64, split(m[1], ",")) for m in eachmatch(r"support=\(([0-9., ]+)\)", text)]
    @test !isempty(found)
    smld = BasicSMLD([fit(x, y; photons=100.0) for x in 0.5:1.0:12.5 for y in 0.5:1.0:12.5], IdealCamera(128, 128, 0.1), 1, 1)
    for region in found
        image = gen_images(smld, GaussianPSF(0.15); support=Tuple(region))[1][:, :, 1]
        xmin, xmax, ymin, ymax = region
        @test sum(image) > 100
        lit = findall(>(0), image)   # [row, column] is [y, x]
        @test all(i -> xmin <= 0.1 * i[2] && 0.1 * (i[2] - 1) <= xmax && ymin <= 0.1 * i[1] && 0.1 * (i[1] - 1) <= ymax, lit)
    end
end

# A PSF that records the keywords of its pixel integration
struct KeywordPSF <: MicroscopePSFs.AbstractPSF
    seen::Vector{Any}
end
function MicroscopePSFs.integrate_pixels(psf::KeywordPSF, camera::SMLMSim.AbstractCamera,
                                         emitters::Vector{<:SMLMSim.AbstractEmitter}; kwargs...)
    push!(psf.seen, get(kwargs, :sampling, missing))
    return zeros(length(camera.pixel_edges_y) - 1, length(camera.pixel_edges_x) - 1)
end

@testset "MicroscopePSFs chooses the pixel sampling unless told" begin
    smld = BasicSMLD([fit(1.6, 1.6)], IdealCamera(32, 32, 0.1), 1, 1)
    psf = KeywordPSF([])
    gen_images(smld, psf)
    gen_images(smld, psf; sampling=4)
    gen_spectral_images(psf, smld => GaussianSpectrum(center=0.6, fwhm=0.03); wavelength_edges=[0.5, 0.7])
    gen_spectral_images(psf, smld => GaussianSpectrum(center=0.6, fwhm=0.03); wavelength_edges=[0.5, 0.7], sampling=4)
    @test isequal(psf.seen, [missing, 4, missing, 4])
end
