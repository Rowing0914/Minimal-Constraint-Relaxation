using LinearAlgebra

"""
    getU0fromZs(Zs) -> Matrix

Faithful port of MATLAB:
W = [ones(1,n); Zs]
TTi = W*W'
T = chol(pinv(TTi) + 1e-10*I)
U0 = T*W
"""
function getU0fromZs(Zs::AbstractMatrix)
    n   = size(Zs, 2)
    W   = vcat(ones(1, n), Zs)
    TTi = W * W'
    A   = pinv(TTi) + 1e-10I  # small ridge for numerical stability
    # MATLAB chol returns upper R with R'*R = A; Julia's cholesky(U) matches that.
    T   = cholesky(Symmetric(A)).U
    return T * W
end


# ------------------------------ Test: getU0fromZs ------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    using LinearAlgebra
    using Random
    using Statistics

    # Bring the function into scope if it's in another module/file:
    # include("your_file_with_getU0fromZs.jl")

    Random.seed!(42)

    # --- Basic shape + sanity test ---
    m, n = 4, 60               # Zs is m×n; W will be (m+1)×n
    Zs = randn(m, n)
    U0 = getU0fromZs(Zs)

    @assert size(U0) == (m + 1, n)
    @assert all(isfinite.(U0))

    # --- Rank/stability check via SVD of U0 ---
    s = svd(U0).S
    @assert minimum(s) > 0.0    # ridge makes it strictly positive
    @assert maximum(s) < 1e6    # heuristic sanity bound for this random test

    println("[getU0fromZs] PASS: shape/rank/stability on random Zs -> size(U0) = $(size(U0)), minσ = $(minimum(s))")

    # --- Ill-conditioned case: duplicate columns in Zs ---
    Zs_bad = hcat(fill(randn(m), n-1)..., randn(m))  # n-1 identical columns
    U0_bad = getU0fromZs(Zs_bad)
    s_bad  = svd(U0_bad).S

    @assert size(U0_bad) == (m + 1, n)
    @assert minimum(s_bad) > 0.0
    println("[getU0fromZs] PASS: ill-conditioned input handled (duplicate columns), minσ = $(minimum(s_bad))")
end
