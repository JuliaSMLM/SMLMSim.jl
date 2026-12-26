# The localization error of static runs follows from the photons the camera detects: the photons times its quantum efficiency

using SMLMSim
using SMLMSim.SMLMData
using MicroscopePSFs: GaussianPSF
using Random, Statistics
using Distributions: Normal, cdf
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

@testset "an efficiency of 1 changes no number" begin
    for T in (Float64, Float32)
        es = [Emitter2DFit{T}(T.((3rand(), 2rand(), 100 + 200rand(), 0, 0, 0, 0, 0))...; frame=1, dataset=1, track_id=i, id=i) for i in 1:200]
        results = map((IdealCamera(EDGES, collect(0.0:0.1:2.4)), camera(1.0), camera(ones(24, 32)))) do cam
            Random.seed!(4)
            [(n.x, n.y, n.σ_x, n.σ_y) for n in apply_noise(data(es, cam), 0.13).emitters]
        end
        @test results[1] == results[2] == results[3]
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
    rows = [i <= 12 ? 0.9 : 0.3 for i in 1:24, j in 1:32]
    @test sigma(spot(2.9, 0.5), camera(rows)) ≈ 0.13 / sqrt(200 * 0.9)
    @test sigma(spot(0.3, 1.9), camera(rows)) ≈ 0.13 / sqrt(200 * 0.3)
    # Each axis has its own width: 0.1 μm from the step, an image of width 0.1 μm across it has 84.1% of its light on that side
    share = 0.8413
    for (e3, map, widths) in ((spot(1.5, 0.5, 0.0), step, [0.1, 0.3, 0.5]), (spot(0.5, 1.1, 0.0), rows, [0.3, 0.1, 0.5]))
        n = only(apply_noise(data([e3], camera(map)), widths).emitters)
        @test n.σ_z ≈ 0.5 / sqrt(200 * (0.9share + 0.3 * (1 - share))) rtol = 1e-3
    end
    # In 3D on a cropped camera with uneven pixels: the mean over the whole sensor, summed directly
    ex, ey = 5.0 .+ cumsum([0.0; repeat([0.08, 0.13], 15)]), -3.0 .+ cumsum([0.0; repeat([0.11, 0.07, 0.1], 8)])
    qe = 0.2 .+ 0.7 .* rand(MersenneTwister(5), length(ey) - 1, length(ex) - 1)
    share_on(edges, x, σ) = diff(cdf.(Normal(x, σ), edges))
    wx, wy = share_on(ex, 6.9, 0.1), share_on(ey, -2.2, 0.2)
    n = only(apply_noise(data([spot(6.9, -2.2, 0.4)], SCMOSCamera(ex, ey; readnoise=1.0, qe)), [0.1, 0.2, 0.5]).emitters)
    @test n.σ_z ≈ 0.5 / sqrt(200 * (wy' * qe * wx) / (sum(wy) * sum(wx))) rtol = 1e-4
    # The mean is that of the light: the photoelectrons in the image of the same molecule
    noisy_map = 0.5 .+ 0.4 .* rand(MersenneTwister(3), 24, 32)
    image = gen_images(data([e], IdealCamera(EDGES, collect(0.0:0.1:2.4))), GaussianPSF(0.13); sampling=1)[1][:, :, 1]
    @test (0.13 / sigma(e, camera(noisy_map)))^2 / 200 ≈ sum(image .* noisy_map) / sum(image) rtol = 0.02
    # One dead pixel under the molecule does not matter much; where nothing is detected there is no localization
    dead = fill(0.8, 24, 32); dead[12, 15] = 0.0
    @test 0.13 / sqrt(200 * 0.8) < sigma(spot(1.45, 1.15), camera(dead)) < 0.13 / sqrt(200 * 0.6)
    # A dead pixel may be marked by NaN: it detects nothing, for localizations as in images
    marked = replace(dead, 0.0 => NaN)
    @test sigma(spot(1.45, 1.15), camera(marked)) == sigma(spot(1.45, 1.15), camera(dead))
    @test isequal(map((dead, marked)) do qe; Random.seed!(6); scmos_noise(fill(50.0, 24, 32), camera(qe)); end...)
    blind = [j <= 16 ? 0.8 : 0.0 for i in 1:24, j in 1:32]
    @test [n.frame for n in apply_noise(data([spot(2.5, 1.2; frame=1), spot(0.8, 1.2; frame=2)], camera(blind)), 0.13).emitters] == [2]
    # Off the camera the nearest pixels count, and a PSF of width 0 is the pixel under the molecule
    @test sigma(spot(-0.5, 1.2), camera(step)) ≈ 0.13 / sqrt(200 * 0.9)
    @test sigma(spot(9.0, -9.0), camera(step)) ≈ 0.13 / sqrt(200 * 0.3)
    @test SMLMSim.StaticSMLM._image_qe(step, 1.55, 0.0, 0.0, 0.0, camera(step)) == 0.9
    # A map of another size, which this constructor lets pass, would be read at the wrong pixels
    for n in ((48, 64), (32, 24), (12, 16))
        other = SCMOSCamera(EDGES, collect(0.0:0.1:2.4), 0.0, 1.0, 0.0, fill(0.8, n))
        @test_throws "qe is a map of $(n[1]) × $(n[2]) pixels and the camera has 24 × 32" apply_noise(data([e], other), 0.13)
    end
    @test_throws ArgumentError sigma(e, camera(NaN))        # refused here, or by SMLMData when the camera is built
    @test_throws "photons detected are NaN" sigma(spot(NaN, 1.2), camera(step))
end

@testset "simulate uses the camera it is given" begin
    params = StaticSMLMConfig(density=2.0, nframes=200, ndatasets=1)
    locs, info = simulate(params; camera=camera(0.72), molecule=GenericFluor(photons=1e4, k_off=10.0, k_on=1.0))
    @test !isempty(locs.emitters)
    @test all(e -> e.σ_x ≈ params.σ_psf / sqrt(0.72 * e.photons), locs.emitters)
    # The threshold counts photons before the camera
    @test [e.photons for e in locs.emitters] == [e.photons for e in info.smld_model.emitters if e.photons >= params.minphotons]
end
