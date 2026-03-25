#!/usr/bin/env julia

# Mendonça–Cipolla + BnB node scoring (Julia)
using LinearAlgebra
using Random
using Statistics

include("mendoncaAndCipolla.jl")
include("evaluateSimplifiedKruppa.jl")

# ============== Utilities ==============

# Build A (upper-triangular intrinsics-like) from a 5-vector
# Layout: upperA = [a11, a22, a13, a23, a33]
upperA_to_A(upperA) = [
    float(upperA[1])  float(upperA[3])  float(upperA[4]);
    0.0               float(upperA[2])  float(upperA[5]);
    0.0               0.0               1.0
]

# Convert Fs to a uniform 3×3×N array (accepts either 3D array or Vector of 3×3)
function to_Fstack(Fs)
    if ndims(Fs) == 3 && size(Fs,1) == 3 && size(Fs,2) == 3
        return Array{Float64,3}(Fs)
    elseif isa(Fs, AbstractVector) && all(M -> size(M) == (3,3), Fs)
        N = length(Fs)
        out = zeros(Float64, 3,3,N)
        @inbounds for i in 1:N
            out[:,:,i] = Fs[i]
        end
        return out
    else
        error("Fs must be either a 3×3×N array or a Vector of 3×3 matrices.")
    end
end

# ============== Core math ==============
"""
    getUpperA(vI) -> upperA::Vector{Float64}, ok::Bool

Given vI = [x1,x2,x3,x4,x5], form w, check PSD via eigenvalues, then
Cholesky factorise (with small jitter), normalise by A[end,end], and
return the 5-vector [A11, A22, A12, A13, A23].
"""
function getUpperA(vI::AbstractVector{<:Real})
    w = [
        vI[1] vI[2] vI[3];
        vI[2] vI[4] vI[5];
        vI[3] vI[5] 1.0
    ]
    e = eigen(Symmetric(w)).values
    if minimum(e) < 0
        return Float64[], false
    end
    A = cholesky(Symmetric(w) + 1e-10I).U
    A ./= A[end,end]
    upperA = [A[1,1]; A[2,2]; A[1,2]; A[1,3]; A[2,3]]
    return upperA, true
end

# ============== Tiny Gauss–Newton solver ==============

"""
    gauss_newton(residual, x0; maxiter=10, tol=1e-5, λ=1e-6) -> x

A simple, self-contained Gauss–Newton with finite-difference Jacobian.
- `residual(x)` must return a Vector{Float64}.
- Adds small Tikhonov λI to J'J if near-singular.
"""
function gauss_newton(residual::Function, x0::AbstractVector{<:Real};
                      maxiter::Int=10, tol::Float64=1e-5, λ::Float64=1e-6)
    x = collect(float.(x0))
    r = residual(x)
    prev_norm = norm(r)
    for k in 1:maxiter
        # Finite-difference Jacobian
        m = length(r); n = length(x)
        J = zeros(Float64, m, n)
        @inbounds for j in 1:n
            δ = 1e-6 * max(1.0, abs(x[j]))
            xj = x[j]
            x[j] = xj + δ
            r2 = residual(x)
            x[j] = xj
            @views J[:,j] .= (r2 .- r) ./ δ
        end
        # Normal equations with small damping
        H = J'J + λ*I
        g = J' * r
        Δ = -H \ g
        x .= x .+ Δ
        r = residual(x)
        new_norm = norm(r)
        if abs(prev_norm - new_norm) <= tol*(1 + prev_norm)
            break
        end
        prev_norm = new_norm
    end
    return x
end

# ============== Main API ==============

using LsqFit


"""
    findPessimisticInliers(B, Fs, errDist) -> num::Int, vF::Vector{Float64}

- `B` is a 5×2 matrix: [lower upper] bounds for (x1,x2,x3,x4,x5).
- `Fs`: either 3×3×N array or Vector of 3×3 fundamental matrices.
- `errDist`: inlier threshold for evaluateSimplifiedKruppa.

Procedure (matches your MATLAB logic):
1) vI = mean(B, 2).
2) Score all Fs with evaluateSimplifiedKruppa(F, vI).
3) Select indices with cost < 5000*errDist.
4) If any selected, refine A via Mendonça–Cipolla (Gauss–Newton here),
   then vF from w = A*A'.
5) Count inliers under vF with threshold errDist and return (num, vF).
"""
function findPessimisticInliers(B::AbstractMatrix{<:Real}, Fs, errDist::Real;
                                maxiter::Int=10, tol::Float64=1e-5, refine_algo::String="LM")
    
    """ Notation:
    - B: 5xN samples for vF = [x1,x2,x3,x4,x5]
    - A: Intrinsic K
    - vI / vF: 5-vector parametrisation of w = K K' (DIAC)
    """
    
    @assert size(B) == (5,2) "B must be 5×2: [lower upper] bounds"
    Fstack = to_Fstack(Fs)
    N = size(Fstack,3)

    vI = vec(mean(Matrix(B), dims=2))  # 5×1 midpoint

    # Initial costs at vI
    costI = zeros(Float64, N)
    @inbounds for i in 1:N
        costI[i] = evaluateSimplifiedKruppa(Fstack[:,:,i], vI)
    end

    selectIdx = findall(<(5000*errDist), costI)  # cost < 5000*errDist

    # If nothing passes, return counts at vI
    if isempty(selectIdx)
        num = count(<(errDist), costI)
        return num, vI
    end

    # Pack selected Fs and costs
    allFs = Fstack[:,:,selectIdx]
    costS = costI[selectIdx]

    # Initial upperA from vI
    upperA0, ok = getUpperA(vI)
    if ok && refine_algo != "none"
        residual = x -> mendoncaAndCipolla(x, allFs, costS)

        if refine_algo == "GN"
            # ------- Gauss–Newton refinement -------
            aF = gauss_newton(residual, upperA0; maxiter=maxiter, tol=tol)
        elseif refine_algo == "LM"
            # ------- LM refinement -------
            # Initial guess
            p0 = upperA0
            y0 = zeros(length(residual(p0)))

            # --- Minimal LM (no bounds) ---
            fit = LsqFit.lmfit(residual, p0, y0;
                            maxIter = maxiter,
                            x_tol   = tol,
                            g_tol   = tol)

            # ======= Not working...
            # # --- If you want bounds from the node box, use this instead ---
            # xL, xU = B[:,1], B[:,2]
            # fit = LsqFit.lmfit(residual, p0, y0;
            #                    maxIter = maxiter,
            #                    x_tol   = tol,
            #                    g_tol   = tol,
            #                    lower   = xL,
            #                    upper   = xU)
            aF = coef(fit)
        else
            error("refine_algo must be either 'GN' or 'LM'")
        end
        
        A  = upperA_to_A(aF)
        w  = A * A'
        vF = [w[1,1]; w[1,2]; w[1,3]; w[2,2]; w[2,3]]
    else
        vF = vI
    end


    # Final scores at vF
    @inbounds for i in 1:N
        costI[i] = evaluateSimplifiedKruppa(Fstack[:,:,i], vF)
    end
    num = count(<(errDist), costI)
    return num, vF
end


# ============== Self-contained test (aligned with evaluateSimplifiedKruppa) ==============
if abspath(PROGRAM_FILE) == @__FILE__
    println("Running test for findPessimisticInliers (K=I, consistent E=[t]_x R)…")
    Random.seed!(7)

    # ---- Same setup as evaluateSimplifiedKruppa test ----
    K = I(3)                             # identity intrinsics
    w = Matrix(K*K')                     # = I
    xgt = [w[1,1]; w[1,2]; w[1,3]; w[2,2]; w[2,3]]   # -> [1, 0, 0, 1, 0]

    # Bounds around xgt (tight but not degenerate)
    dx = [0.2, 0.01, 0.01, 0.2, 0.01]
    xl = xgt .- dx
    xu = xgt .+ dx
    B  = hcat(xl, xu)                   # 5×2

    # Helpers (mirroring the other test)
    skew(v) = @inbounds [  0.0   -v[3]   v[2];
                           v[3]    0.0   -v[1];
                          -v[2]    v[1]   0.0 ]
    function rodrigues(axis, θ)
        a = normalize(collect(axis))
        K = skew(a)
        return I + sin(θ)*K + (1 - cos(θ))*(K*K)
    end

    # ---- Build consistent fundamentals ----
    N_in  = 8
    N_out = 4
    Fs_in = Matrix{Float64}[]
    for _ in 1:N_in
        θ = 0.3 + 0.6*rand()                 # random rotation angle
        R = rodrigues(randn(3), θ)
        t = normalize(randn(3))
        E = skew(t) * R
        F = Matrix(E)                         # with K = I, F = E
        F ./= opnorm(F)                       # normalise scale
        push!(Fs_in, F)
    end

    # ---- Add a few outliers (slightly corrupted) ----
    Fs_out = Matrix{Float64}[]
    for i in 1:N_out
        F = copy(Fs_in[mod1(i, length(Fs_in))])
        F .+= 3e-2 .* randn(3,3)              # noticeable corruption
        F ./= opnorm(F)
        push!(Fs_out, F)
    end

    Fs_all = vcat(Fs_in, Fs_out)

    # ---- Run the routine ----
    errDist = 1e-4                            # strict threshold (Kruppa residual near 0)
    num, vF = findPessimisticInliers(B, Fs_all, errDist)

    # ---- Console report ----
    println("Total pairs: ", length(Fs_all), "   (inliers:", length(Fs_in), ", outliers:", length(Fs_out), ")")
    println("Counted inliers under vF: ", num)
    println("Estimated vF: ", vF)
    println("Ground-truth xgt: ", xgt)

    # ---- Minimal sanity checks ----
    @assert length(vF) == 5
    @assert isa(num, Int)
    # Expect at least most of the true inliers to be counted with strict errDist
    @assert num >= round(Int, 0.75*length(Fs_in))  # allow for numerical noise

    println("✓ findPessimisticInliers test (K=I) passed.")
end
