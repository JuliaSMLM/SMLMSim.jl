# Render emitters into an (x, y, wavelength) cube of expected photons

# The PSF of each wavelength bin: the distinct PSFs, and for each bin the index of its PSF.
# Bins whose PSF is the same object (===) share one render.
_bin_psfs(psf::AbstractPSF, centers::Vector{Float64}) =
    (AbstractPSF[psf], ones(Int, length(centers)))
function _bin_psfs(@nospecialize(psf), centers::Vector{Float64})
    applicable(psf, first(centers)) ||
        throw(ArgumentError("the first argument must be a PSF, or a function of " *
                            "wavelength (μm) that returns one; got a $(typeof(psf))"))
    psfs = AbstractPSF[]
    index = Vector{Int}(undef, length(centers))
    for (k, c) in enumerate(centers)
        p = psf(c)
        p isa AbstractPSF ||
            throw(ArgumentError("the psf function returned a $(typeof(p)) for the " *
                                "wavelength $c μm, not a PSF"))
        g = findfirst(q -> q === p, psfs)
        if g === nothing
            push!(psfs, p)
            g = length(psfs)
        end
        index[k] = g
    end
    return psfs, index
end

# A speed workaround, to be deleted when MicroscopePSFs no longer needs it. Its
# multi-emitter integrate_pixels allocates and adds a full-size image for every emitter,
# also for one whose support region misses the pixel grid, which on a small grid in a large
# field is most of the time and memory. Such emitters are skipped here, by the test
# integrate_pixels itself applies (the square of half-width `support` around the emitter
# against the grid, the same arithmetic), so the result is unchanged. Only a finite
# `support` can be tested per emitter.
_in_reach(e, support::Real, edges_x, edges_y) =
    isinf(support) ||
    (e.x + support > first(edges_x) && e.x - support < last(edges_x) &&
     e.y + support > first(edges_y) && e.y - support < last(edges_y))
_in_reach(e, support, edges_x, edges_y) = true

# The records of one dataset by frame, for the frames wanted, without those out of reach of
# the pixel grid; and the photons of all the records of those frames
function _records_by_frame(emitters::AbstractVector{E}, dataset::Int, wanted::Set{Int},
                           camera, support) where {E}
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
function _add_scaled!(cube::Array{Float64,4}, image::AbstractMatrix, w::Float64, k::Int,
                      i::Int)
    grid_axes = (axes(cube, 1), axes(cube, 2))
    axes(image) == grid_axes ||
        throw(DimensionMismatch("the PSF's pixel integration returned an image with axes " *
                                "$(axes(image)); the camera grid has $grid_axes"))
    @inbounds for col in axes(image, 2), row in axes(image, 1)
        cube[row, col, k, i] += w * image[row, col]
    end
    return cube
end

# One species through one PSF in one frame: render its records, add the image to each of the
# PSF's bins with the species' share of photons there
_render_species!(cube, psf, camera, ::Nothing, fractions, bins, i; kwargs...) = cube
function _render_species!(cube::Array{Float64,4}, psf::AbstractPSF, camera, records::Vector,
                          fractions::Vector{Float64}, bins::Vector{Int}, i::Int;
                          support, sampling, threaded)
    isempty(bins) && return cube
    image = integrate_pixels(psf, camera, records; support=support, sampling=sampling,
                             threaded=threaded)
    for k in bins
        _add_scaled!(cube, image, fractions[k], k, i)
    end
    return cube
end

"""
    gen_spectral_images(psf, samples...; wavelength_edges, kwargs...) -> (cube, info)

Render emitters into a cube of expected photons over camera pixels and wavelength bins,
`cube[y, x, bin, frame]`.

Each emitter record's photons are divided over the bins by its species' emission spectrum,
and each bin is imaged through the PSF. No noise and no background are added: apply an
instrument's own optics to the cube, then `poisson_noise` or `scmos_noise`.

# Arguments
- `psf`: an `AbstractPSF` used for every bin, or a function of wavelength (μm) that returns
  the PSF of a bin; it is called once per bin with the bin's center wavelength. Bins for
  which it returns the same object (`===`) share one render.
- `samples...`: one entry per species, `smld => spectrum` or `smld => molecule`
  ([`SpectralSample`](@ref))

# Keyword Arguments
- `wavelength_edges`: bin edges in μm, strictly increasing, not necessarily evenly spaced,
  used as `Float64`; bin `k` holds the wavelengths from edge `k` up to edge `k+1`
- `min_fraction::Real=1e-12`: a species adds nothing to a bin that holds less than this
  fraction of its photons, so the far tails of a spectrum cost no renders; `0` renders
  every bin that holds any light
- `camera::Union{Nothing,AbstractCamera}=nothing`: pixel grid to render onto (default: the
  data sets' own, which then must be the same for all). A camera that covers part of a
  simulated field, such as a strip, is lit to its edge by the emitters outside it.
- `dataset::Int=1`: dataset number to render
- `frames=nothing`: frames to generate (default: `1:n_frames`, which then must be the same
  in every data set)
- `support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf`: PSF support region, as in
  `gen_images`. A number is the half-width in μm of the square region around each emitter
  over which its PSF is computed; an emitter outside the pixel grid contributes the part of
  that region that lies on the grid.
- `sampling::Int=2`: supersampling factor for PSF integration
- `threaded::Bool=true`: use multithreading, see Notes

# Returns
- `cube::Array{Float64,4}`: expected photons, `[height, width, n_bins, n_frames]`
- `info`: [`SpectralImageInfo`](@ref)

# Notes
- Each bin of the cube is the image `gen_images` gives for a species' records times the
  species' fraction in the bin, summed over the species that hold at least `min_fraction`
  of their photons there. The cube is computed in `Float64`; `gen_images` rounds its image
  to the records' number type.
- With `threaded=true` and several different PSFs, the PSFs are rendered at the same time,
  each PSF object in one render at a time, and the result is the same as without for the
  PSFs of MicroscopePSFs. A PSF type that writes to storage shared between calls (its own,
  shared by several PSF objects, or kept by the type) needs `threaded=false`. An error
  raised on another thread may arrive wrapped in a `CompositeException`.
- The cube holds `height * width * n_bins * n_frames` values: with many bins, choose
  `frames` and a `camera` so that it fits in memory.

# Example
```julia
# Two dyes that are on about 90% of the time
green = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0,
                     spectrum=GaussianSpectrum(center=0.52, fwhm=0.035))
red = GenericFluor(photons=1e4, k_off=1.0, k_on=10.0,
                   spectrum=GaussianSpectrum(center=0.67, fwhm=0.040))
cam = IdealCamera(64, 64, 0.1)
params = StaticSMLMConfig(nframes=10)
_, info_a = simulate(params; molecule=green, camera=cam)
_, info_b = simulate(params; molecule=red, camera=cam)
a, b = info_a.smld_model, info_b.smld_model   # blinking emitters at their true positions

edges = range(0.48, 0.75; length=28)
cube, info = gen_spectral_images(GaussianPSF(0.13), a => green, b => red;
                                 wavelength_edges=edges)

# A PSF that follows wavelength in steps of 20 nm: 14 different PSFs over the 27 bins
airy = Dict(n => AiryPSF(1.4, 0.02n) for n in 24:38)
cube, info = gen_spectral_images(a => green, b => red; wavelength_edges=edges) do λ
    airy[round(Int, λ / 0.02)]
end
```
"""
function gen_spectral_images(psf, samples::SpectralSample...;
                             wavelength_edges::AbstractVector{<:Real},
                             min_fraction::Real=1e-12,
                             camera::Union{Nothing,AbstractCamera}=nothing,
                             dataset::Int=1,
                             frames=nothing,
                             support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf,
                             sampling::Int=2,
                             threaded::Bool=true)
    isempty(samples) &&
        throw(ArgumentError("give at least one sample to render, after the PSF"))
    0 <= min_fraction <= 1 ||
        throw(ArgumentError("min_fraction must be between 0 and 1, got $min_fraction"))
    edges = _wavelength_edges(wavelength_edges)
    return _spectral_cube(psf, samples, edges, min_fraction, camera, dataset, frames,
                          support, sampling, threaded)
end

# The render itself. Compiled once, not again for every PSF function and every combination
# of sample, camera, frame and support types: the work is done in the functions called from
# here, which are compiled for their own types.
function _spectral_cube(psf, samples::Tuple, edges::Vector{Float64}, min_fraction::Real,
                        camera, dataset::Int, frames, support, sampling::Int,
                        threaded::Bool)
    @nospecialize psf samples min_fraction camera frames support
    start_time = time_ns()

    smlds = map(first, samples)
    if camera === nothing
        grid = first(smlds).camera
        all(s -> s.camera.pixel_edges_x == grid.pixel_edges_x &&
                 s.camera.pixel_edges_y == grid.pixel_edges_y, smlds) ||
            throw(ArgumentError("the data sets have different camera pixel grids; give " *
                                "the one to render onto with `camera`"))
    else
        grid = camera
    end

    # Each species' share of its photons in each bin, and each bin's center (halving first
    # cannot overflow, and the sum is the midpoint rounded once)
    fractions = [_bin_fractions(_sample_spectrum(s), edges) for s in samples]
    n_bins = length(edges) - 1
    centers = Float64[edges[k] / 2 + edges[k+1] / 2 for k in 1:n_bins]
    psfs, psf_index = _bin_psfs(psf, centers)

    if frames === nothing
        all(s -> s.n_frames == first(smlds).n_frames, smlds) ||
            throw(ArgumentError("the data sets have different n_frames; say which frames " *
                                "to render with `frames`"))
        frames = 1:first(smlds).n_frames
    end
    frame_list = collect(Int, frames)

    width = length(grid.pixel_edges_x) - 1
    height = length(grid.pixel_edges_y) - 1
    # The camera's type is not known to the compiler (an SMLD holds an AbstractCamera), so
    # the cube's type is stated for the caller
    cube = zeros(Float64, height, width, n_bins, length(frame_list))::Array{Float64,4}
    n_photons_total = 0.0
    wanted = Set(frame_list)

    # Per species: the bins of each PSF it emits into (at least min_fraction of its
    # photons), and its records by frame
    species = map(enumerate(smlds)) do (s, smld)
        f = fractions[s]
        bins = [Int[] for _ in psfs]
        for k in 1:n_bins
            f[k] > 0 && f[k] >= min_fraction && push!(bins[psf_index[k]], k)
        end
        # On the camera given, else on its own (equal grids can differ in number type)
        cam = camera === nothing ? smld.camera : camera
        by_frame, photons = _records_by_frame(smld.emitters, dataset, wanted, cam, support)
        (fractions=f, bins=bins, by_frame=by_frame, photons=photons, camera=cam)
    end
    for frame in frame_list, sp in species
        n_photons_total += get(sp.photons, frame, 0.0)
    end

    # One job per PSF: its renders in every frame. Jobs write to different bins of the cube
    # and use different PSF objects, so they can run at the same time; no PSF object is used
    # by two renders at once. Within a job the frames and the species go in the order given.
    has_light(g) = any(sp -> !isempty(sp.bins[g]) && !isempty(sp.by_frame), species)
    active = filter(has_light, eachindex(psfs))
    function run_psf(g, inner_threaded)
        for (i, frame) in enumerate(frame_list), sp in species
            records = get(sp.by_frame, frame, nothing)
            _render_species!(cube, psfs[g], sp.camera, records, sp.fractions, sp.bins[g], i;
                             support=support, sampling=sampling, threaded=inner_threaded)
        end
    end
    if threaded && length(active) > 1 && Threads.nthreads() > 1
        Threads.@threads for g in active
            run_psf(g, false)
        end
    else
        foreach(g -> run_psf(g, threaded), active)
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
