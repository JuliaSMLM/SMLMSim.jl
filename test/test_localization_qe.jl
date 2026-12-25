# The localization error of static runs follows from the photons the camera detects: the photons times its quantum efficiency

using SMLMSim
using SMLMSim.SMLMData
using MicroscopePSFs: GaussianPSF
using Random, Statistics
using Test

const EDGES = collect(0.0:0.1:3.2)
spot(x, y; photons=200.0, frame=1) =
    Emitter2DFit{Float64}(x, y, photons, 0.0, 0.0, 0.0, 0.0, 0.0; frame, dataset=1, track_id=1, id=1)
spot(x, y, z; photons=200.0) =
    Emitter3DFit{Float64}(x, y, z, photons, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0; frame=1, dataset=1, track_id=1, id=1)
data(es, camera) = BasicSMLD(es, camera, maximum(e -> e.frame, es), 1, Dict{String,Any}())
sigma(e, camera, σ=0.13) = only(apply_noise(data([e], camera), σ).emitters).σ_x
camera(qe) = SCMOSCamera(EDGES, collect(0.0:0.1:2.4); readnoise=0.0, qe)      # 32 columns, 24 rows

@testset "one quantum efficiency for the camera" begin
    e = spot(1.5, 1.2)
    @test sigma(e, IdealCamera(EDGES, EDGES)) == sigma(e, camera(1.0)) == 0.13 / sqrt(200)
    for qe in (0.72, 0.5)
        @test sigma(e, camera(qe)) ≈ 0.13 / sqrt(200qe)
        n = only(apply_noise(data([spot(1.5, 1.2, 0.0)], camera(qe)), [0.13, 0.13, 0.39]).emitters)
        @test (n.σ_x, n.σ_y, n.σ_z) == (0.13, 0.13, 0.39) ./ sqrt(200qe)
        @test n.photons == 200                                                  # still those before the camera
    end
    # The errors drawn have the size stated, and the same seed moves a position by the same share of it
    es = [spot(1.5, 1.2; frame=f) for f in 1:4000]
    draws = map((1.0, 0.5)) do qe
        Random.seed!(1)
        [n.x - 1.5 for n in apply_noise(data(es, camera(qe)), 0.13).emitters]
    end
    @test std(draws[2]) ≈ 0.13 / sqrt(100) rtol = 0.05
    @test draws[2] ≈ draws[1] .* sqrt(2)
end

@testset "the error stated is that of positions from the images" begin
    # Without background and read noise the centroid of an image is the best position for a Gaussian PSF. Pixels of
    # 50 nm add a^2/12 to its variance for one photoelectron
    n, a, photons = 3000, 0.05, 500.0
    for qe in (1.0, 0.5)
        Random.seed!(2)
        cam = SCMOSCamera(32, 32, a, 0.0; qe)
        run = data([spot(0.81, 0.79; photons, frame=f) for f in 1:n], cam)
        images, _ = gen_images(run, GaussianPSF(0.13); camera_noise=true)
        c = ((1:32) .- 0.5) .* a
        x = [sum(view(images, :, :, f) .* c') / sum(view(images, :, :, f)) for f in 1:n]
        @test sqrt(var(x) - a^2 / 12 / (qe * photons)) ≈ mean(e -> e.σ_x, apply_noise(run, 0.13).emitters) rtol = 0.05
    end
end

@testset "a map of the quantum efficiency" begin
    e = spot(1.5, 1.2)
    @test sigma(e, camera(fill(0.72, 24, 32))) ≈ 0.13 / sqrt(200 * 0.72)
    # Rows are y and columns x: a step at x = 1.6 counts for a molecule by its distance to it
    step = [j <= 16 ? 0.9 : 0.3 for i in 1:24, j in 1:32]
    @test sigma(spot(0.8, 2.0), camera(step)) ≈ 0.13 / sqrt(200 * 0.9)
    @test sigma(spot(2.4, 0.4), camera(step)) ≈ 0.13 / sqrt(200 * 0.3)
    @test sigma(spot(1.6, 1.2), camera(step)) ≈ 0.13 / sqrt(200 * 0.6)
    # The mean is that of the light: the photoelectrons in the image of the same molecule
    noisy_map = 0.5 .+ 0.4 .* rand(MersenneTwister(3), 24, 32)
    image = gen_images(data([e], IdealCamera(EDGES, collect(0.0:0.1:2.4))), GaussianPSF(0.13); sampling=1)[1][:, :, 1]
    @test (0.13 / sigma(e, camera(noisy_map)))^2 / 200 ≈ sum(image .* noisy_map) / sum(image) rtol = 0.02
    # One dead pixel under the molecule does not matter much; where nothing is detected there is no localization
    dead = fill(0.8, 24, 32); dead[12, 15] = 0.0
    @test 0.13 / sqrt(200 * 0.8) < sigma(spot(1.45, 1.15), camera(dead)) < 0.13 / sqrt(200 * 0.6)
    blind = [j <= 16 ? 0.8 : 0.0 for i in 1:24, j in 1:32]
    @test [n.frame for n in apply_noise(data([spot(2.5, 1.2; frame=1), spot(0.8, 1.2; frame=2)], camera(blind)), 0.13).emitters] == [2]
    # Off the camera the nearest pixels count, and a PSF of width 0 is the pixel under the molecule
    @test sigma(spot(-0.5, 1.2), camera(step)) ≈ 0.13 / sqrt(200 * 0.9)
    @test sigma(spot(9.0, -9.0), camera(step)) ≈ 0.13 / sqrt(200 * 0.3)
    @test SMLMSim.StaticSMLM._image_qe(step, 1.55, 0.0, 0.0, 0.0, camera(step)) == 0.9
end

@testset "simulate uses the camera it is given" begin
    params = StaticSMLMConfig(density=2.0, nframes=200, ndatasets=1)
    locs, info = simulate(params; camera=camera(0.72), molecule=GenericFluor(photons=1e4, k_off=10.0, k_on=1.0))
    @test !isempty(locs.emitters)
    @test all(e -> e.σ_x ≈ params.σ_psf / sqrt(0.72 * e.photons), locs.emitters)
    # The threshold counts photons before the camera
    @test [e.photons for e in locs.emitters] == [e.photons for e in info.smld_model.emitters if e.photons >= params.minphotons]
end
