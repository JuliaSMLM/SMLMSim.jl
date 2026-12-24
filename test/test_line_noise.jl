# Noise that the pixels of one camera line share (LineNoise): its covariance, its place in the noise model, its errors
using SMLMSim, MicroscopePSFs, Random, Statistics, Test

# A camera that adds nothing itself: photons in the dark come out as the offsets of the lines, in electrons
silent_camera(ny, nx; kwargs...) = SCMOSCamera(nx, ny, 0.1, 0.0; offset=0.0, gain=1.0, qe=1.0, kwargs...)
dark_frames(noise, ny, nx, n; camera=silent_camera(ny, nx)) =
    stack(scmos_noise(zeros(ny, nx), camera; line_noise=noise) for _ in 1:n)

# Mean over frames of the product of pixels dy lines and dx along the line apart, with its standard error
function covariance(frames, dy, dx)
    ny, nx, n = size(frames)
    c = [mean(@view(frames[1:ny-dy, 1:nx-dx, k]) .* @view(frames[1+dy:ny, 1+dx:nx, k])) for k in 1:n]
    return mean(c), std(c) / sqrt(n)
end

@testset "line noise" begin
    @testset "covariance: exponential along a line, only the next line related" begin
        Random.seed!(41)
        sd, L, neighbor = 0.4, 30.0, -0.2
        frames = dark_frames(LineNoise(; sd, corr_length=L, neighbor), 64, 128, 800)
        for (dy, share) in ((0, 1.0), (1, neighbor), (2, 0.0), (5, 0.0)), dx in (0, 1, 10, 30, 90)
            c, err = covariance(frames, dy, dx)
            @test abs(c - share * sd^2 * exp(-dx / L)) < 4.5err
            @test err < 0.02sd^2     # the comparison above means something
        end
        # new in every frame
        c = mean(frames[:, :, 1:end-1] .* frames[:, :, 2:end])
        @test abs(c) < 0.01sd^2
        # as strong at the ends of the lines and at the first and last line as anywhere
        for part in (frames[:, 1, :], frames[:, end, :], frames[1, :, :], frames[end, :, :])
            @test std(part) ≈ sd rtol = 0.06
        end
        @test abs(mean(frames)) < 0.01
    end

    @testset "the offsets are Gaussian" begin
        Random.seed!(42)
        x = vec(dark_frames(LineNoise(sd=2.0, corr_length=0.5, neighbor=0.3), 200, 200, 5)) ./ 2
        @test mean(x .^ 3) ≈ 0 atol = 0.05
        @test mean(x .^ 4) ≈ 3 rtol = 0.03
    end

    @testset "corr_length = Inf: one offset for a line" begin
        Random.seed!(43)
        frame = dark_frames(LineNoise(sd=0.3), 2000, 7, 1)[:, :, 1]
        @test all(row -> all(==(row[1]), row), eachrow(frame))
        @test std(frame[:, 1]) ≈ 0.3 rtol = 0.07
        for neighbor in (-0.5, 0.5)     # the ends of the range
            f = dark_frames(LineNoise(; sd=0.3, neighbor), 20_000, 1, 1)[:, 1, 1]
            @test cor(f[1:end-1], f[2:end]) ≈ neighbor atol = 0.03
            @test std(f) ≈ 0.3 rtol = 0.04
        end
    end

    @testset "direction of the lines, and the camera's gain" begin
        rows, columns = LineNoise(sd=1.0, corr_length=9.0), LineNoise(sd=1.0, corr_length=9.0, dims=1)
        gain = [0.5 + 0.1i + 0.01j for i in 1:6, j in 1:11]     # e⁻/ADU
        of(noise, ny, nx; kwargs...) =
            (Random.seed!(44); dark_frames(noise, ny, nx, 1; camera=silent_camera(ny, nx; kwargs...))[:, :, 1])
        @test of(columns, 11, 6) == permutedims(of(rows, 6, 11))
        # the offset is in electrons: the output has it divided by the gain, pixel by pixel
        for (noise, ny, nx, g) in ((rows, 6, 11, gain), (columns, 11, 6, permutedims(gain)), (rows, 6, 11, 0.25))
            camera = SCMOSCamera(collect(0.0:0.1:0.1nx), collect(0.0:0.1:0.1ny), 100.0, g, 0.0, 1.0)
            @test of(noise, ny, nx) ≈ ((Random.seed!(44); scmos_noise(zeros(ny, nx), camera; line_noise=noise)) .- 100) .* g
        end
    end

    @testset "noise under a molecule: theory for a Gaussian image" begin
        Random.seed!(45)
        σ, r, sd = 1.5, 1.0, 0.3
        g = [exp(-x^2 / 2σ^2) for x in -10:10]
        w = g * g' ./ sum(abs2, g)^2
        camera = SCMOSCamera(21, 21, 0.1, r)
        photons = [sum(w .* scmos_noise(zeros(21, 21), camera; line_noise=LineNoise(; sd))) for _ in 1:20_000]
        alone = r^2 * sum(abs2, w)
        @test var(photons) / alone ≈ 1 + 2sqrt(π) * σ * sd^2 / r^2 rtol = 0.04
    end

    @testset "off by default, and what it is added to stays" begin
        camera = SCMOSCamera(24, 24, 0.1, 1.2; offset=100.0, gain=0.24, qe=0.8)
        photons = fill(20.0, 24, 24)
        draw(; kwargs...) = (Random.seed!(46); scmos_noise(photons, camera; kwargs...))
        plain = draw()
        @test draw(line_noise=nothing) == plain
        @test draw(line_noise=LineNoise(sd=0.0)) == plain
        with = draw(line_noise=LineNoise(sd=0.3))
        @test with != plain
        @test maximum(std(with .- plain; dims=2)) < 1e-10      # one offset for a line on top of the same pixel noise
        @test photons == fill(20.0, 24, 24)
        same = copy(photons)
        Random.seed!(46)
        @test scmos_noise!(same, camera; line_noise=LineNoise(sd=0.3)) === nothing
        @test same == with
        single = fill(20.0f0, 24, 24)
        scmos_noise!(single, camera; line_noise=LineNoise(sd=0.3))
        @test eltype(single) == Float32 && all(isfinite, single)
    end

    @testset "in gen_images" begin
        psf = GaussianPSF(0.13)
        camera = silent_camera(30, 40)
        smld = BasicSMLD([Emitter2DFit{Float64}(2.0, 1.5, 0.0, 0.0, 0.01, 0.01, 0.0, 0.0; frame=1)], camera, 3, 1)
        Random.seed!(47)
        images, _ = gen_images(smld, psf; camera_noise=true, line_noise=LineNoise(sd=0.5))
        @test size(images) == (30, 40, 3)
        for k in 1:3
            @test images[:, :, k] ≈ repeat(images[:, 1, k], 1, 40)
        end
        @test images[:, 1, 1] != images[:, 1, 2] != images[:, 1, 3]
        @test_throws "camera_noise=true" gen_images(smld, psf; line_noise=LineNoise(sd=0.5))
        @test_throws "SCMOSCamera" gen_images(smld, psf; camera=IdealCamera(40, 30, 0.1), camera_noise=true,
                                              line_noise=LineNoise(sd=0.5))
        image, _ = gen_image(smld, psf, 2; camera_noise=true, line_noise=LineNoise(sd=0.5))
        @test image ≈ repeat(image[:, 1], 1, 40)
    end

    @testset "settings" begin
        noise = @inferred LineNoise(sd=1, corr_length=200, neighbor=0, dims=1)
        @test (noise.sd, noise.corr_length, noise.neighbor, noise.dims) === (1.0, 200.0, 0.0, 1)
        @test @inferred(SMLMSim.CameraImages._line_offsets(noise, 3, 4)) isa Matrix{Float64}
        @test_throws UndefKeywordError LineNoise()
        for (settings, name) in (((; sd=-1), "sd"), ((; sd=NaN), "sd"), ((; sd=Inf), "sd"),
                                 ((; sd=1, corr_length=0), "corr_length"), ((; sd=1, corr_length=NaN), "corr_length"),
                                 ((; sd=1, neighbor=0.6), "neighbor"), ((; sd=1, neighbor=NaN), "neighbor"),
                                 ((; sd=1, dims=3), "dims"))
            @test_throws ArgumentError LineNoise(; settings...)
            @test_throws name LineNoise(; settings...)
        end
    end
end
