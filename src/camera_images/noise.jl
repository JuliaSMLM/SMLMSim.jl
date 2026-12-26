# Camera noise models for SMLM imaging
# Distributions package is imported at the module level

"""
    poisson_noise(image::AbstractArray{T}) where T<:Real -> Array{Float64}

Apply Poisson noise to an image or image stack.

# Arguments
- `image::AbstractArray{T}`: Input image or image stack with values representing photon counts

# Returns
- Array with same dimensions as input, with Poisson noise applied to each pixel

# Details
This function creates a copy of the input array and applies Poisson noise 
to each pixel using the in-place poisson_noise! function.

Non-integer and negative values are handled specially:
- Non-integer values are accepted (treating them as expected photon counts)
- Negative values are clipped to zero before applying noise
- Zero values remain zero (as Poisson(0) always returns 0)
- NaN throws `ArgumentError`; through 0.7.3 it became zero

# Example
```julia
# Add Poisson noise to a clean image
clean_image = ones(100, 100) * 100.0  # 100 expected photons per pixel
noisy_image = poisson_noise(clean_image)
```
"""
function poisson_noise(image::AbstractArray{T}) where T<:Real
    # Create a copy of the input array with Float64 type
    result = similar(image, Float64)
    result .= image
    
    # Apply in-place function to the copy
    poisson_noise!(result)
    
    return result
end

"""
    poisson_noise!(image::AbstractArray{T}) where T<:Real -> nothing

Apply Poisson noise to an image or image stack in-place.

# Arguments
- `image::AbstractArray{T}`: Input image or image stack with values representing photon counts

# Returns
- `nothing`: The input array is modified in-place

# Details
Same as `poisson_noise`, but modifies the input array directly instead of creating a new one.
This can be more memory-efficient for large images or when processing multiple frames.

# Example
```julia
# Add Poisson noise to an image in-place
image = ones(100, 100) * 100.0  # 100 expected photons per pixel
poisson_noise!(image)  # image is modified in-place
```
"""
function poisson_noise!(image::AbstractArray{T}) where T<:Real
    _check_no_nan(image)
    # Apply Poisson noise to each element in-place
    for i in eachindex(image)
        # Clip negative values to 0
        λ = max(image[i], 0.0)

        # Sample from Poisson distribution
        if λ > 0.0
            image[i] = Float64(rand(Poisson(λ)))
        else
            image[i] = 0.0
        end
    end

    return nothing
end

# A NaN in an image, from the photons of a molecule or a background, would turn into a dark pixel. Internal.
_check_no_nan(image) = any(isnan, image) && throw(ArgumentError("the image holds NaN: check the photons of the molecules and the background"))

"""
    LineNoise(; sd, corr_length=Inf, neighbor=0.0, dims=2)

Noise that the pixels of one line of a camera share: in every frame each line gets an offset of its own, which
can drift along the line. It is an optional part of the sCMOS noise model: give it to [`scmos_noise`](@ref) or
[`gen_images`](@ref) as `line_noise`. The pixels' own read noise stays a property of the camera.

The offset is a stationary Gaussian process, new in every frame. Two pixels `d` apart on one line have the covariance
`sd^2 * exp(-d / corr_length)`; two pixels on lines next to each other, `neighbor` times that; pixels on lines further apart, none.

# Keyword arguments
- `sd::Real`: standard deviation of the offset at one pixel, in electrons (like the camera's `readnoise`)
- `corr_length::Real=Inf`: distance along the line, in pixels, over which the covariance falls to 1/e. `Inf` gives
  every pixel of a line the same offset
- `neighbor::Real=0.0`: correlation between the offsets of lines next to each other, from -0.5 to 0.5
- `dims::Int=2`: the dimension of the image along which a line runs. Images are `[y, x]`, so 2 is a line along x (a
  row of the matrix) and 1 is a line along y (a column)

# Why it matters
Independent noise averages out over the pixels of a molecule's image; noise shared by a line does not. For a sum
of pixels with weights `w`, each line adds about `sd^2` times the square of its summed weights to the variance.
A single pixel hardly shows it: its variance is `readnoise^2 + sd^2`.

# Measuring it
Take dark frames and multiply them by the camera's gain, which gives electrons. Subtract each frame from the next, so that
whatever stands still cancels, and halve the covariances of these differences, which hold the noise of two frames.
- `sd^2` is the covariance between pixels of one line, extended to distance 0 (without the pixel with itself, which adds its read noise)
- `corr_length` is the distance over which that covariance falls to 1/e
- `neighbor` is the covariance between lines next to each other, divided by that within a line at the same distance

A read noise measured from single pixels, as their standard deviation over dark frames, already contains the offset:
give the camera `sqrt(measured^2 - sd^2)`.

# Example
```julia
camera = SCMOSCamera(128, 128, 0.1, 1.0)               # 1 e⁻ read noise in each pixel
noise = LineNoise(sd=0.5, corr_length=100.0)           # and 0.5 e⁻ shared along each line
image = scmos_noise(fill(10.0, 128, 128), camera; line_noise=noise)
```
"""
struct LineNoise
    sd::Float64
    corr_length::Float64
    neighbor::Float64
    dims::Int

    function LineNoise(; sd::Real, corr_length::Real=Inf, neighbor::Real=0.0, dims::Integer=2)
        isfinite(sd) && sd >= 0 || throw(ArgumentError("sd must be finite and not negative (electrons), got $sd"))
        corr_length > 0 || throw(ArgumentError("corr_length must be above 0 (pixels; Inf for one offset per line), got $corr_length"))
        abs(neighbor) <= 0.5 ||
            throw(ArgumentError("neighbor must be from -0.5 to 0.5, got $neighbor: lines correlated only with the next line cannot be correlated more"))
        dims in (1, 2) || throw(ArgumentError("dims must be 1 (lines along y) or 2 (lines along x), got $dims"))
        return new(sd, corr_length, neighbor, dims)
    end
end

# The offsets of one frame in electrons, `n_lines` × `n_pixels`, a column for each position along the lines.
# Along a line, each value is `decay` times the one before plus fresh noise, which gives the exponential covariance
# exactly. The noise of line i is a * w[i] + b * w[i-1] with w independent, a^2 + b^2 = 1 and a * b = neighbor.
function _line_offsets(noise::LineNoise, n_lines::Int, n_pixels::Int)
    a = (sqrt(1 + 2noise.neighbor) + sqrt(1 - 2noise.neighbor)) / 2
    b = noise.neighbor / a
    decay = exp(-1 / noise.corr_length)
    fresh = sqrt(-expm1(-2 / noise.corr_length))
    offsets = Matrix{Float64}(undef, n_lines, n_pixels)
    for k in 1:n_pixels
        keep, add = k == 1 ? (0.0, noise.sd) : (decay, noise.sd * fresh)
        w_before = randn()
        for i in 1:n_lines
            w = randn()
            before = k == 1 ? 0.0 : offsets[i, k-1]
            offsets[i, k] = keep * before + add * (a * w + b * w_before)
            w_before = w
        end
    end
    return offsets
end

# In a map a gain of 0 or NaN marks a dead pixel, which reads its offset alone: no electrons become digital units. Internal.
_live_gain(gain) = iszero(gain) || isnan(gain) ? oftype(gain, Inf) : gain

# In a map an offset or a read noise that is not finite marks a dead pixel too, which reads 0: a camera records no NaN. Internal.
_zero_dead!(image, ::Number) = nothing
function _zero_dead!(image, map::AbstractMatrix)
    for k in CartesianIndices(map)
        isfinite(map[k]) || (image[k] = 0)
    end
    return nothing
end

_add_line_noise!(image, ::Nothing, gain) = nothing
function _add_line_noise!(image::AbstractMatrix, noise::LineNoise, gain)
    lines = noise.dims == 2 ? image : transpose(image)
    gains = gain isa Number ? gain : _live_gain.(noise.dims == 2 ? gain : transpose(gain))
    lines .+= _line_offsets(noise, size(lines)...) ./ gains
    return nothing
end

"""
    scmos_noise(image::AbstractMatrix{T}, camera::SCMOSCamera; line_noise=nothing) where T<:Real -> Matrix{Float64}

Apply realistic sCMOS camera noise model to an image.

# Arguments
- `image::AbstractMatrix{T}`: Input image with values representing photon counts
- `camera::SCMOSCamera`: sCMOS camera with calibration parameters (offset, gain, readnoise, qe). When one of them is a map, the
  image must have the map's size, else `DimensionMismatch`: for a part of the sensor, give a camera with that part of the maps.
  Through 0.7.3 a smaller image got the calibration of the sensor's first corner. In a map, a qe or gain of 0 or NaN and
  an offset or readnoise that is not finite mark a dead pixel. With that qe it detects nothing, with that gain it reads its
  offset alone, and with that offset or readnoise it reads 0; through 0.7.3 the last three could give Inf or NaN

# Keyword arguments
- `line_noise::Union{Nothing,LineNoise}=nothing`: noise shared by the pixels of a line, see [`LineNoise`](@ref)

# Returns
- Matrix with same dimensions as input, with full sCMOS noise model applied

# Details
The sCMOS noise model applies the following transformations in order:
1. Quantum efficiency: Convert photons to photoelectrons
2. Poisson noise: Shot noise on photoelectrons
3. Read noise: Gaussian noise per pixel, and with `line_noise` the offset each line has in this image
4. Gain: Convert electrons to ADU (analog-to-digital units)
5. Offset: Add dark level

The process simulates the physical detection chain:
- QE: Not all photons generate photoelectrons
- Poisson: Fundamental shot noise
- Read noise: Electronic noise from amplifier/ADC
- Gain & Offset: Conversion to digital units

# Example
```julia
# Create an sCMOS camera with 1.6 e⁻ read noise
camera = SCMOSCamera(128, 128, 0.1, 1.6)

# Apply realistic noise to a clean image
clean_image = ones(128, 128) * 100.0  # 100 photons per pixel
noisy_image = scmos_noise(clean_image, camera)
```
"""
function scmos_noise(image::AbstractMatrix{T}, camera::SCMOSCamera;
                     line_noise::Union{Nothing,LineNoise}=nothing) where T<:Real
    result = similar(image, Float64)
    result .= image
    scmos_noise!(result, camera; line_noise)
    return result
end

"""
    scmos_noise!(image::AbstractMatrix{T}, camera::SCMOSCamera; line_noise=nothing) where T<:Real -> nothing

Apply realistic sCMOS camera noise model to an image in-place.

# Arguments
- `image::AbstractMatrix{T}`: Input image with values representing photon counts (modified in-place)
- `camera::SCMOSCamera`: sCMOS camera with calibration parameters

# Keyword arguments
- `line_noise::Union{Nothing,LineNoise}=nothing`: noise shared by the pixels of a line, see [`LineNoise`](@ref)

# Returns
- `nothing`: The input array is modified in-place

# Details
Same as `scmos_noise`, but modifies the input array directly instead of creating a new one.

# Example
```julia
camera = SCMOSCamera(128, 128, 0.1, 1.6)
image = ones(128, 128) * 100.0
scmos_noise!(image, camera)  # image is modified in-place
```
"""
function scmos_noise!(image::AbstractMatrix{T}, camera::SCMOSCamera;
                      line_noise::Union{Nothing,LineNoise}=nothing) where T<:Real
    height, width = size(image)
    for name in (:offset, :gain, :readnoise, :qe)
        _check_map_size(getfield(camera, name), name, size(image), "the image")
    end
    _check_no_nan(image)

    # Apply sCMOS noise model to each pixel in-place
    for j in 1:width
        for i in 1:height
            # Get pixel-specific parameters (scalar or indexed)
            qe = camera.qe isa Number ? camera.qe : camera.qe[i, j]
            gain = camera.gain isa Number ? camera.gain : _live_gain(camera.gain[i, j])
            offset = camera.offset isa Number ? camera.offset : camera.offset[i, j]
            readnoise = camera.readnoise isa Number ? camera.readnoise : camera.readnoise[i, j]

            # 1. Apply quantum efficiency: photons -> photoelectrons
            photons = max(image[i, j], 0.0)
            photoelectrons_mean = photons * qe

            # 2. Apply Poisson noise (shot noise)
            if photoelectrons_mean > 0.0
                photoelectrons = Float64(rand(Poisson(photoelectrons_mean)))
            else
                photoelectrons = 0.0
            end

            # 3. Add read noise (Gaussian, in electrons)
            if readnoise > 0.0
                photoelectrons += randn() * readnoise
            end

            # 4. Convert to ADU using gain: electrons -> ADU
            adu = photoelectrons / gain

            # 5. Add offset (dark level)
            image[i, j] = adu + offset
        end
    end

    # The offsets the lines share, in electrons like the read noise, so converted by the same gain
    _add_line_noise!(image, line_noise, camera.gain)

    _zero_dead!(image, camera.offset)
    _zero_dead!(image, camera.readnoise)
    return nothing
end
