# Images hold the light a camera would see, and molecules pair as often as diffusion theory says: one test set for
# each fault found by comparing the whole package with theory. Simulated data only.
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
    @test_logs((:warn, r"k_off=200.0"), (:warn, r"k_off=5000.0"), respect_maxlog=true, min_level=QUIET,
               (run(k_off=200.0); run(k_off=5000.0)))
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

@testset "at the longest step without a warning molecules meet at 0.85 of the rate of theory" begin
    # two molecules in a periodic square 1 μm wide: the mean time to come within r_react from random positions is
    # (log(1/r_react) - 1.3105) / (2π(D1 + D2)) for r_react much smaller than the box
    p = DiffusionSMLMConfig(box_size=1.0, k_off=0.0, r_react=0.04, dt=0.001)
    theory = (log(1 / p.r_react) - 1.3105) / (2π * 2 * p.diff_monomer)
    @test_logs min_level=QUIET simulate(p; override_count=2)
    Random.seed!(3)
    times = map(1:1500) do _
        e, k = ID.build_emitters(p, 1.0, 2), 0
        while e[1].state == :monomer && k * p.dt < 100 * theory
            e = ID.update_system(e, p, p.dt)
            k += 1
        end
        (k - 0.5) * p.dt
    end
    # standard error 0.022
    @test 0.75 < theory / mean(times) < 1.05
end

@testset "a step that jumps over encounters warns" begin
    Random.seed!(4)   # so that no two molecules that stand still start within r_react
    small(; kw...) = DiffusionSMLMConfig(; box_size=2.0, t_max=0.1, r_react=0.04, dt=0.001, camera_exposure=0.01,
                                         camera_framerate=100.0, kw...)
    long = (:warn, r"dt=.* is too long for r_react=.*less often than diffusion theory.*use dt <= ")
    @test_logs long min_level=QUIET simulate(DiffusionSMLMConfig(density=0.1))   # the defaults
    @test_logs min_level=QUIET simulate(small())
    @test_logs long min_level=QUIET simulate(small(dt=0.002))
    @test_logs long min_level=QUIET simulate(small(r_react=0.01))
    # the dt it names: a step of 15 nm in 2D and 7.5 nm in 3D for r_react = 30 nm and D = 0.1 μm²/s each
    for (nd, dt) in ((2, 5.6e-4), (3, 1.4e-4))
        logs, _ = Test.collect_test_logs(() -> simulate(small(ndims=nd, r_react=0.03)))
        @test [m[1] for l in logs for m in eachmatch(r"use dt <= ([0-9.e-]+) s", string(l.message))] == [string(dt)]
    end
    @test_logs min_level=QUIET simulate(small(ndims=3, dt=0.00025))
    @test_logs min_level=QUIET simulate(small(r_react=0.04f0))                  # a radius given as Float32
    # the two fastest molecules decide; one alone, or molecules that do not move, cannot be missed
    mol(id; state=:monomer, partner=nothing) = DiffusingEmitter2D{Float64}(0.3id, 1.0, 1.0, 0.0, 1, 1, id, state, partner)
    three, D = [mol(1), mol(2), mol(3)], Dict(1 => 0.1, 2 => 0.0, 3 => 0.2)
    @test_logs long min_level=QUIET ID._warn_binding_step(small(), three, id -> D[id])
    @test_logs min_level=QUIET ID._warn_binding_step(small(), three, id -> id == 1 ? 0.2 : 0.0)
    # the dimension is that of the molecules, whatever the config says
    deep = [DiffusingEmitter3D{Float64}(0.3id, 1.0, 1.0, 1.0, 0.0, 1, 1, id, :monomer, nothing) for id in 1:2]
    other = (:warn, r"-dimensional and this config has ndims")
    @test_logs other long min_level=QUIET simulate(small(); starting_conditions=deep)
    @test_logs other min_level=QUIET simulate(small(ndims=3); starting_conditions=three)
    # a pair that never breaks leaves nobody free
    pair = [mol(1; state=:dimer, partner=2), mol(2; state=:dimer, partner=1)]
    @test_logs min_level=QUIET simulate(small(dt=0.002, k_off=0.0); starting_conditions=pair)
    @test_logs min_level=QUIET simulate(small(dt=0.002); override_count=1)
    @test_logs min_level=QUIET simulate(small(dt=0.002, monomer_mobility=[(1.0, 0.0)]))
    # partners released at r_react itself are captured again however short the step
    near = (:warn, r"d_dimer=0.04 μm is not larger than r_react=0.04 μm.*use d_dimer > r_react")
    @test_logs near min_level=QUIET simulate(small(d_dimer=0.04))
    @test_logs min_level=QUIET simulate(small(d_dimer=0.04, k_off=0.0))
    @test_logs min_level=QUIET simulate(small(d_dimer=0.04, diff_monomer=0.0))
    # r_react = 0: nothing pairs, at any step and density, and nothing warns
    crowd, _ = @test_logs min_level=QUIET simulate(small(density=200.0, r_react=0.0, dt=0.01))
    @test all(e -> e.state == :monomer, crowd.emitters)
    @test_throws ArgumentError DiffusionSMLMConfig(r_react=-0.01)
end
