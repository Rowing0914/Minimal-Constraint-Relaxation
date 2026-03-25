#!/usr/bin/env julia
using LinearAlgebra, Random

# ---------- Function under test ----------
"""
    evaluateSimplifiedKruppa(Fn, x) -> errC::Float64

Port of the MATLAB function. `x = [x1,x2,x3,x4,x5]` and

    w = [x1 x2 x3;
         x2 x4 x5;
         x3 x5 1]
"""
function evaluateSimplifiedKruppa(Fn::AbstractMatrix{<:Real}, x::AbstractVector{<:Real})
    S = svd(Matrix{Float64}(Fn))      # SVD object
    r = S.S[1]                         # first singular value
    s = S.S[2]                         # second singular value
    U = S.U
    V = S.Vt'                          # convert Vt to V
    v1 = V[:,1]; v2 = V[:,2]
    u1 = U[:,1]; u2 = U[:,2]

    w = [
        x[1] x[2] x[3];
        x[2] x[4] x[5];
        x[3] x[5] 1.0
    ]

    term =  ((r*r*(v1' * w * v1))*(-u1' * w * u2) - (r*s*(v1' * w * v2))*(u2' * w * u2)) +
            ((r*r*(v1' * w * v1))*( u1' * w * u1) - (s*s*(v2' * w * v2))*(u2' * w * u2)) +
            ((r*s*(v1' * w * v2))*( u1' * w * u1) - (s*s*(v2' * w * v2))*(-u1' * w * u2))
    return only(term) |> float
end

# ---------- Tests ----------
if abspath(PROGRAM_FILE) == @__FILE__
    skew(v) = @inbounds [  0.0   -v[3]   v[2];
                      v[3]    0.0   -v[1];
                     -v[2]    v[1]   0.0 ]

    function rodrigues(axis::AbstractVector{<:Real}, θ::Real)
        a = normalize(collect(axis))
        K = skew(a)
        return I + sin(θ)*K + (1 - cos(θ))*(K*K)
    end

    println("Running unit tests for evaluateSimplifiedKruppa…")
    Random.seed!(7)

    # Use K = I to avoid scaling complications; then w = I, x is trivial.
    K = I(3)
    w = Matrix(K*K')
    x = [w[1,1]; w[1,2]; w[1,3]; w[2,2]; w[2,3]]  # -> [1,0,0,1,0]

    # Build a *consistent* essential matrix E = [t]_x R
    θ = 0.4
    axis = randn(3); R = rodrigues(axis, θ)
    t = normalize(randn(3))           # arbitrary non-zero translation
    E = skew(t) * R

    # Fundamental matrix consistent with K
    F = inv(Matrix(K))' * E * inv(Matrix(K))  # with K = I, this is just E

    # Optional: normalise F to remove arbitrary global scale
    F ./= opnorm(F)

    # Evaluate residual
    err = evaluateSimplifiedKruppa(F, x)
    println("Error (consistent F, K=I) = ", err)

    # Expect near-zero (allow a small numeric tolerance)
    @assert isfinite(err)
    @assert abs(err) < 1e-8

    # Perturb F slightly and ensure the error doesn’t blow up
    F2 = F .+ 1e-6 .* randn(3,3)
    F2 ./= opnorm(F2)
    err2 = evaluateSimplifiedKruppa(F2, x)
    println("Error after tiny perturbation = ", err2)
    @assert isfinite(err2)
    @assert abs(err2 - err) < 1e-4   # small absolute change

    println("✓ All evaluateSimplifiedKruppa tests passed.")
end
