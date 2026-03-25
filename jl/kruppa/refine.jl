# === add these at the very top ===
using LinearAlgebra
using Random
using Statistics

# central-difference Jacobian
function fd_jacobian(f, p::AbstractVector; h::Float64 = 1e-6)
    m = length(f(p))        # residual dimension
    n = length(p)           # parameter dimension
    J = zeros(m, n)
    for j in 1:n
        e = zeros(n); e[j] = 1.0
        rp = f(p .+ h*e)
        rm = f(p .- h*e)
        J[:, j] = (rp .- rm) ./ (2h)
    end
    return J
end

# ------------------------------------------
# 3) Gauss–Newton and Levenberg–Marquardt
# ------------------------------------------
function gauss_newton(f, p0; maxiter=30, tol_grad=1e-10, tol_step=1e-12)
    p = copy(p0)
    for k in 1:maxiter
        r = f(p)
        J = fd_jacobian(f, p)
        g = J' * r
        if norm(g, Inf) < tol_grad
            return p, (iters=k, reason=:grad_small, rms=sqrt(mean(abs2, r)))
        end
        # Solve (J'J) Δ = -J'r (normal equations)
        Δ = - (J'J) \ (J' * r)
        if norm(Δ) < tol_step * (norm(p) + tol_step)
            return p, (iters=k, reason=:step_small, rms=sqrt(mean(abs2, r)))
        end
        p .= p .+ Δ
    end
    return p, (iters=maxiter, reason=:maxiter, rms=sqrt(mean(abs2, f(p))))
end

function levenberg_marquardt(f, p0; maxiter=50, λ0=1e-2, tol_grad=1e-10, tol_step=1e-12)
    p = copy(p0)
    r = f(p)
    λ = λ0
    for k in 1:maxiter
        J = fd_jacobian(f, p)
        g = J' * r
        if norm(g, Inf) < tol_grad
            return p, (iters=k, reason=:grad_small, rms=sqrt(mean(abs2, r)))
        end
        # (J'J + λI) Δ = -J'r
        A = J'J + λ * I
        Δ = - A \ g
        if norm(Δ) < tol_step * (norm(p) + tol_step)
            return p, (iters=k, reason=:step_small, rms=sqrt(mean(abs2, r)))
        end
        p_new = p .+ Δ
        r_new = f(p_new)

        # gain ratio ρ ~ model-predicted vs actual decrease
        num = dot(r, r) - dot(r_new, r_new)
        den = dot(Δ, λ*Δ .+ J'*(J*Δ)) + 1e-16
        ρ = num / den

        if ρ > 0             # accept step
            p .= p_new
            r = r_new
            λ = max(λ/3, 1e-12)
        else                  # reject step
            λ = λ * 2
        end
    end
    return p, (iters=maxiter, reason=:maxiter, rms=sqrt(mean(abs2, r)))
end


# ---------------------------------------------------------
# Example usage / quick test (no HC; start from doc's real roots)
# ---------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    using Random
    using LsqFit
    Random.seed!(2025)

    # Residuals of the toy system, written numerically (no HC, no subs)
    residual = function (p::AbstractVector)
        @assert length(p) == 2
        x = p[1]; y = p[2]
        r1 = (x^4 + y^4 - 1) * (x^2 + y^2 - 2) + x^5 * y
        r2 = x^2 + 2x*y^2 - 2y^2 - 1/2
        return [r1, r2]               # Vector{Float64}
    end
    # Mutating form for LsqFit (some versions prefer it)
    function residual!(r::AbstractVector, p)
        x = p[1]; y = p[2]
        r[1] = (x^4 + y^4 - 1) * (x^2 + y^2 - 2) + x^5 * y
        r[2] = x^2 + 2x*y^2 - 2y^2 - 1/2
        return r
    end

    # Real solutions from HC.jl docs (used as starting points)
    starts = [
        [-1.67142,  0.655205],
        [-0.936898, 0.312284],
        [ 0.820979, -0.697133],
        [ 0.899918, -1.24418],
    ]

    println("\n==== LM refinement comparison (custom LM vs LsqFit.lmfit) ====\n")
    for (i, p0) in enumerate(starts)
        p0 = collect(p0)
        r0   = residual(p0)
        rms0 = sqrt(mean(abs2, r0))

        # Your custom LM
        p_lm, info_lm = levenberg_marquardt(residual, p0)

        # LsqFit.lmfit: use weights = ones(m), finite-diff Jacobian (no Duals)
        m   = 2
        wt  = ones(m)
        p_ls = copy(p0)
        rms_ls = NaN
        try
            # Non-mutating residual API
            fit = LsqFit.lmfit(residual, p0, wt; autodiff = :finite, maxIter = 200)
            p_ls   = coef(fit)
            rms_ls = sqrt(mean(abs2, residuals(fit)))
        catch
            # Mutating residual API (some LsqFit versions prefer this path)
            rbuf = zeros(m)
            fit = LsqFit.lmfit(residual!, rbuf, p0, wt; autodiff = :finite, maxIter = 200)
            p_ls   = coef(fit)
            rms_ls = sqrt(mean(abs2, residuals(fit)))
        end

        println("Root #$i")
        println("  start  p0 = $(round.(p0, sigdigits=6))   RMS = $(round(rms0,      sigdigits=6))")
        println("  LM(custom) → p* = $(round.(p_lm, sigdigits=6))  RMS = $(round(info_lm.rms, sigdigits=6))  iters=$(info_lm.iters) reason=$(info_lm.reason)")
        println("  LM(LsqFit) → p* = $(round.(p_ls, sigdigits=6))  RMS = $(round(rms_ls,      sigdigits=6))")
        println()
    end
end
