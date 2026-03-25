#!/usr/bin/env julia

using LinearAlgebra
using Random

"""
    mendoncaAndCipolla(upperA, Fs, costList) -> C

Compute the Mendonça & Cipolla cost for a stack of Fundamental matrices.

# Arguments
- `upperA::AbstractVector{<:Real}`: Length-5 vector with upper-triangular camera intrinsics
  laid out as `[a11, a22, a13, a23, a33]`. The full K-like matrix is

      A = [upperA[1]  upperA[3]  upperA[4];
           0          upperA[2]  upperA[5];
           0          0          1]

- `Fs::AbstractArray{<:Real,3}`: 3×3×N array where `Fs[:,:,i]` is the i-th Fundamental matrix.
- `costList::AbstractVector{<:Real}`: Length-N weights (will be normalised internally).

# Returns
- `C::Vector{Float64}`: Length-N cost vector where each entry is
  `(1/weight_i) * (σ₁ - σ₂)/σ₂` with σ’s the top-2 singular values of `A' * F_i * A`.

Notes:
- We add a small ϵ = 1e-3 to the normalised weights (as in the MATLAB code).
- No checks on F rank; costs remain finite provided σ₂ > 0 (guaranteed by SVD on real matrices unless degenerate).
"""
function mendoncaAndCipolla(upperA::AbstractVector{<:Real},
                            Fs::AbstractArray{<:Real,3},
                            costList::AbstractVector{<:Real})
    @assert length(upperA) == 5 "upperA must have 5 elements: [a11, a22, a13, a23, a33]"
    @assert size(Fs,1) == 3 && size(Fs,2) == 3 "Fs must be 3×3×N"
    N = size(Fs,3)
    @assert length(costList) == N "costList length must match number of Fs (N=$N)"

    # Construct A from upperA (fix the (3,3) to 1 as per given MATLAB)
    A = @views [
        float(upperA[1])  float(upperA[3])  float(upperA[4]);
        0.0               float(upperA[2])  float(upperA[5]);
        0.0               0.0               1.0
    ]

    # Normalise weights and add small epsilon
    wsum = sum(costList)
    @assert wsum != 0 "sum(costList) must be non-zero"
    weights = 1e-3 .+ costList ./ wsum

    C = zeros(Float64, N)
    AT = transpose(A)
    @inbounds for i in 1:N
        Fi = @views AT * (Fs[:,:,i]) * A          # e_ij = A' * F_i * A
        S = svd(Fi).S                              # singular values (Diagonal)
        σ1 = S[1]
        σ2 = S[2]
        C[i] = (1.0/weights[i]) * (σ1 - σ2) / σ2
    end
    return C
end

# Helper: recreate A from upperA (for the optional test block)
function upperA_to_A(upperA)
    [
        float(upperA[1])  float(upperA[3])  float(upperA[4]);
        0.0               float(upperA[2])  float(upperA[5]);
        0.0               0.0               1.0
    ]
end

# --------------------------
# Self-contained test block
# --------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    println("Running Mendonça & Cipolla cost test…")

    # Deterministic randomness for reproducibility
    Random.seed!(42)

    # Example upper-triangular intrinsics vector: [a11, a22, a13, a23, a33]
    upperA = [1000.0, 950.0, 0.2, 0.1, 1.0]

    # Create N random rank-2 Fundamental matrices
    N = 3
    Fs = zeros(Float64, 3, 3, N)
    for i in 1:N
        M = randn(3,3)
        U, _, V = svd(M)
        S = Diagonal([1.0, 1.0, 0.0])  # enforce rank-2
        Fs[:,:,i] = U * S * V'
    end

    # Random positive weights
    costList = rand(N)

    # Compute costs
    C = mendoncaAndCipolla(upperA, Fs, costList)

    println("upperA = ", upperA)
    println("costList (raw) = ", costList)
    println("Computed cost vector C = ")
    show(stdout, "text/plain", C); println()

    # Simple sanity checks
    @assert length(C) == N
    @assert all(isfinite, C)

    # Optional: a near-essential stress test (σ1 ≈ σ2)
    # Make one Fi closer to an essential-like matrix by construction
    begin
        R = I(3)                 # identity rotation
        t̂ = [0  -1   0; 1   0   0; 0   0   0]  # skew([0,0,1])
        E = R * t̂               # a simple essential-like matrix (not perfect)
        Fs[:,:,1] = inv(transpose(upperA_to_A(upperA))) * E * inv(upperA_to_A(upperA))  # approx back to F-space
        C2 = mendoncaAndCipolla(upperA, Fs, costList)
        println("After injecting near-essential case, C = ")
        show(stdout, "text/plain", C2); println()
    end
end
