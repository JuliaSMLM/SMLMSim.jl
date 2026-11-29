# Render emitters into an (x, y, wavelength) cube of expected photons

# One species of a sample: a data set with its recorded spectrum, or a data set paired with one
const SpectralSample = Union{SMLD,Pair{<:SMLD,<:AbstractEmissionSpectrum}}
_sample_smld(s::SMLD) = s
_sample_smld(s::Pair) = first(s)
_sample_spectrum(s::SMLD) = _spectrum_of(s, nothing)
_sample_spectrum(s::Pair) = last(s)

# The PSF of each wavelength bin: the distinct PSFs, and for each bin the index of its PSF.
# Bins whose PSF is the same object (===) share one render.
_bin_psfs(psf::AbstractPSF, centers::Vector{Float64}) = (AbstractPSF[psf], ones(Int, length(centers)))
function _bin_psfs(psf, centers::Vector{Float64})
    applicable(psf, first(centers)) ||
        throw(ArgumentError("the first argument must be a PSF, or a function of wavelength (μm) that returns one; got a $(typeof(psf))"))
    psfs = AbstractPSF[]
    index = Vector{Int}(undef, length(centers))
    for (k, c) in enumerate(centers)
        p = psf(c)
        p isa AbstractPSF ||
            throw(ArgumentError("the psf function returned a $(typeof(p)) for the wavelength $c μm, not a PSF"))
        g = findfirst(q -> q === p, psfs)
        if g === nothing
            push!(psfs, p)
            g = length(psfs)
        end
        index[k] = g
    end
    return psfs, index
end

# An emitter contributes to no pixel when its support region misses the pixel grid (the test
# MicroscopePSFs' integrate_pixels applies, with the same arithmetic). Only a finite radius can
# be tested per emitter; with any other support every emitter is rendered.
_in_reach(e, support::Real, edges_x, edges_y) =
    isinf(support) ||
    (e.x + support > first(edges_x) && e.x - support < last(edges_x) &&
     e.y + support > first(edges_y) && e.y - support < last(edges_y))
_in_reach(e, support, edges_x, edges_y) = true

# The records of one dataset by frame, for the frames wanted, without those out of reach of
# the pixel grid; and the photons of all the records of those frames
function _records_by_frame(emitters::Vector{E}, dataset::Int, wanted::Set{Int}, camera, support) where {E}
    by_frame = Dict{Int,Vector{E}}()
    photons = Dict{Int,Float64}()
    for e in emitters
        (e.dataset == dataset && e.frame in wanted) || continue
        photons[e.frame] = get(photons, e.frame, 0.0) + Float64(e.photons)
        _in_reach(e, support, camera.pixel_edges_x, camera.pixel_edges_y) || continue
        push!(get!(() -> E[], by_frame, e.frame), e)
    end
    return by_frame, photons
end

# cube[:, :, k, i] += w * image
function _add_scaled!(cube::Array{Float64,4}, image::AbstractMatrix, w::Float64, k::Int, i::Int)
    @inbounds for col in axes(image, 2), row in axes(image, 1)
        cube[row, col, k, i] += w * image[row, col]
    end
    return cube
end

# One species through one PSF in one frame: render its records, add the image to each of the
# PSF's bins with the species' share of photons there
_render_species!(cube, psf, camera, ::Nothing, fractions, bins, i; kwargs...) = cube
function _render_species!(cube::Array{Float64,4}, psf::AbstractPSF, camera, records::Vector,
                          fractions::Vector{Float64}, bins::Vector{Int}, i::Int; support, sampling, threaded)
    isempty(bins) && return cube
    image = integrate_pixels(psf, camera, records; support=support, sampling=sampling, threaded=threaded)
    for k in bins
        _add_scaled!(cube, image, fractions[k], k, i)
    end
    return cube
end

"""
    gen_spectral_images(psf, samples...; wavelength_edges, kwargs...) -> Tuple{Array{Float64,4}, SpectralImageInfo}

Render emitters into a cube of expected photons over camera pixels and wavelength bins:
`cube[y, x, bin, frame]`. Each emitter record's photons are divided over the bins by its
species' emission spectrum, and each bin is imaged through the PSF. No noise and no background
are added; apply an instrument's own optics to the cube, then `poisson_noise` or `scmos_noise`.

# Arguments
- `psf`: an `AbstractPSF` used for every bin, or a function of wavelength (μm) that returns the
  PSF of a bin; it is called once per bin with the bin's center wavelength. Bins for which it
  returns the same object (`===`) are rendered together, so a function that returns one PSF
  for a run of neighboring bins costs one render for the run.
- `samples...`: one entry per species, all on the same camera pixel grid. An entry is a data set
  that records its spectrum (`emission_spectrum(smld)`, set by the static `simulate` for a
  molecule with a spectrum), or `smld => spectrum`.

# Keyword arguments
- `wavelength_edges`: bin edges in μm, strictly increasing, not necessarily evenly spaced; bin
  `k` is `[wavelength_edges[k], wavelength_edges[k+1]]`
- `dataset::Int=1`: dataset number to render
- `frames=nothing`: frames to generate (default: `1:n_frames`, which then must be the same in
  every data set)
- `support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf`: PSF support region, as in
  `gen_images`. With a radius, an emitter outside the pixel grid still contributes the part of
  its PSF that lies within the radius and on the grid.
- `sampling::Int=2`: supersampling factor for PSF integration
- `threaded::Bool=true`: use multithreading, over frames and PSFs; the result is the same as
  without

# Returns
- `cube`: expected photons, dimensions `[height, width, n_bins, n_frames]`
- `info`: [`SpectralImageInfo`](@ref)

# Example
```julia
green = GenericFluor(photons=1e4, spectrum=GaussianSpectrum(center=0.52, fwhm=0.035))
red   = GenericFluor(photons=1e4, spectrum=GaussianSpectrum(center=0.67, fwhm=0.040))
cam = IdealCamera(64, 64, 0.1)
a, _ = simulate(StaticSMLMConfig(); molecule=green, camera=cam)
b, _ = simulate(StaticSMLMConfig(); molecule=red, camera=cam)

edges = range(0.48, 0.75; length=28)
cube, info = gen_spectral_images(GaussianPSF(0.13), a, b; wavelength_edges=edges, frames=1:10)

# A PSF whose width follows wavelength
cube, info = gen_spectral_images(a, b; wavelength_edges=edges, frames=1:10) do λ
    GaussianPSF(round(0.21 * λ / 1.4; digits=3))
end
```
"""
function gen_spectral_images(psf, samples::SpectralSample...;
                             wavelength_edges::AbstractVector{<:Real},
                             dataset::Int=1,
                             frames=nothing,
                             support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf,
                             sampling::Int=2,
                             threaded::Bool=true)
    start_time = time_ns()

    isempty(samples) && throw(ArgumentError("give at least one data set to render, after the PSF"))
    smlds = map(_sample_smld, samples)
    camera = first(smlds).camera
    for s in smlds
        (s.camera.pixel_edges_x == camera.pixel_edges_x && s.camera.pixel_edges_y == camera.pixel_edges_y) ||
            throw(ArgumentError("the data sets must share one camera pixel grid"))
    end

    # Each species' share of its photons in each bin (this also checks the edges)
    fractions = [bin_fractions(_sample_spectrum(s), wavelength_edges) for s in samples]
    n_bins = length(wavelength_edges) - 1
    i0 = firstindex(wavelength_edges)
    centers = Float64[(wavelength_edges[i0+k-1] + wavelength_edges[i0+k]) / 2 for k in 1:n_bins]
    psfs, psf_index = _bin_psfs(psf, centers)

    if frames === nothing
        all(s -> s.n_frames == first(smlds).n_frames, smlds) ||
            throw(ArgumentError("the data sets have different n_frames; say which frames to render with `frames`"))
        frames = 1:first(smlds).n_frames
    end
    frame_list = collect(Int, frames)

    width = length(camera.pixel_edges_x) - 1
    height = length(camera.pixel_edges_y) - 1
    cube = zeros(Float64, height, width, n_bins, length(frame_list))
    n_photons_total = 0.0
    wanted = Set(frame_list)

    # Per species: the bins of each PSF it emits into, and its records by frame
    species = map(enumerate(smlds)) do (s, smld)
        f = fractions[s]
        bins = [Int[] for _ in psfs]
        for k in 1:n_bins
            f[k] > 0 && push!(bins[psf_index[k]], k)
        end
        by_frame, photons = _records_by_frame(smld.emitters, dataset, wanted, camera, support)
        (fractions=f, bins=bins, by_frame=by_frame, photons=photons)
    end
    for frame in frame_list, sp in species
        n_photons_total += get(sp.photons, frame, 0.0)
    end

    # One job per frame and PSF. Jobs write to different bins or frames of the cube, so they can
    # run at the same time; within a job the species are added in the order given.
    jobs = [(i, g) for i in eachindex(frame_list) for g in eachindex(psfs)
            if any(sp -> !isempty(sp.bins[g]) && haskey(sp.by_frame, frame_list[i]), species)]
    function run_job(job, inner_threaded)
        i, g = job
        for sp in species
            _render_species!(cube, psfs[g], camera, get(sp.by_frame, frame_list[i], nothing), sp.fractions,
                             sp.bins[g], i; support=support, sampling=sampling, threaded=inner_threaded)
        end
    end
    if threaded && length(jobs) > 1 && Threads.nthreads() > 1
        Threads.@threads for job in jobs
            run_job(job, false)
        end
    else
        foreach(job -> run_job(job, threaded), jobs)
    end

    info = SpectralImageInfo(
        elapsed_s=(time_ns() - start_time) / 1e9,
        backend=:cpu,
        device_id=-1,
        frames_generated=length(frame_list),
        n_photons_total=n_photons_total,
        output_size=size(cube),
        n_psfs=length(psfs)
    )
    return cube, info
end
