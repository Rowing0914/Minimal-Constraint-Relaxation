# computeVolumeRemaining.jl
# Julia analogue of the MATLAB function computeVolumeRemaining.

"""
    computeVolumeRemaining(allBounds)

Given a 3D array `allBounds` of size (D, 2, N), where each slice `allBounds[:, :, i]`
holds lower/upper bounds for a D-dimensional box (col 1 = lower, col 2 = upper),
return the sum of volumes over all N boxes.

Equivalent to the MATLAB code:
    volume = 0
    for i = 1:N
        B = allBounds(:,:,i)
        gap = B(:,2)-B(:,1)
        v = prod(gap)
        volume += v
    end
"""
function computeVolumeRemaining(allBounds::AbstractArray{<:Real,3})
    D, two, N = size(allBounds)
    @assert two == 2 "Second dimension must be 2 (lower, upper). Got $two."
    vol = zero(eltype(allBounds))
    @inbounds for i in 1:N
        B = view(allBounds, :, :, i)
        v = prod(@view(B[:, 2]) .- @view(B[:, 1]))
        vol += v
    end
    return vol
end

# ------------------------------ Test Harness ------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    using Random
    Random.seed!(0)

    # Helper to build a (D,2) bounds matrix from lowers/uppers
    make_bounds(l, u) = hcat(l, u)

    D = 5

    # Box 1: unit cube in 5D
    B1 = make_bounds(zeros(D), ones(D))                 # volume = 1^5 = 1

    # Box 2: cube of side length 2 in 5D
    B2 = make_bounds(-ones(D), ones(D))                 # volume = 2^5 = 32

    # Box 3: random bounds, ensure upper > lower per row
    raw = rand(D, 2)
    # sort each row so col1 < col2
    B3 = similar(raw)
    @inbounds for r in 1:D
        a, b = raw[r, 1], raw[r, 2]
        lo, hi = a <= b ? (a, b) : (b, a)
        B3[r, 1] = lo; B3[r, 2] = hi
    end
    # stack into (D,2,N)
    allBounds = cat(B1, B2, B3; dims=3)

    # Compute with our function
    vol = computeVolumeRemaining(allBounds)

    # Expected volume: sum of per-box products of side lengths
    v1 = prod(B1[:, 2] .- B1[:, 1])  # 1
    v2 = prod(B2[:, 2] .- B2[:, 1])  # 32
    v3 = prod(B3[:, 2] .- B3[:, 1])  # random
    expected = v1 + v2 + v3

    println("Testing computeVolumeRemaining...")
    println("Computed volume: ", vol)
    println("Expected volume: ", expected)
    println("Difference: ", abs(vol - expected))

    if isapprox(vol, expected; atol=1e-12, rtol=0)
        println("✅ Test passed!")
    else
        println("❌ Test failed!")
        exit(1)
    end
end
