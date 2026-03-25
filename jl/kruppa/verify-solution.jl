using LinearAlgebra
using Random
using Test

########################
# Reprojection utilities
########################

"""
Compute average reprojection error from F12/F13 given a candidate K_est.
Also returns average rotation/translation angle errors and the recovered relative poses.
Requires: decomposeEssentialMatrix, chooseRealizableSolution, AngError, ReprError.
"""
function compute_repro_error(K_est::AbstractMatrix{<:Real},
                             F12::AbstractMatrix{<:Real}, F13::AbstractMatrix{<:Real},
                             p1::AbstractMatrix{<:Real}, p2::AbstractMatrix{<:Real}, p3::AbstractMatrix{<:Real},
                             R2::AbstractMatrix{<:Real}, t2::AbstractVector{<:Real},
                             R3::AbstractMatrix{<:Real}, t3::AbstractVector{<:Real};
                             K_cheirality::AbstractMatrix{<:Real}=K_est)

    # Essential matrices from current K_est
    E12 = K_est' * F12 * K_est
    E13 = K_est' * F13 * K_est

    # Decompose and choose realizable solutions (uses your library functions)
    Rs, Ts = decomposeEssentialMatrix(E12)
    R12_est, T12_est, _ = chooseRealizableSolution(Rs, Ts, K_est, K_est, p1', p2')
    nT = norm(T12_est)
    if nT > 0
        T12_est = T12_est / nT * norm(t2)
    end

    Rs, Ts = decomposeEssentialMatrix(E13)
    R13_est, T13_est, _ = chooseRealizableSolution(Rs, Ts, K_est, K_est, p1', p3')
    nT = norm(T13_est)
    if nT > 0
        T13_est = T13_est / nT * norm(t3)
    end

    # Pose angle errors (degrees) using your AngError on [R|t]
    R_err_xy, T_err_xy = AngError(hcat(R2, t2), hcat(R12_est, T12_est))
    R_err_xz, T_err_xz = AngError(hcat(R3, t3), hcat(R13_est, T13_est))
    e_rot = (R_err_xy + R_err_xz) / 2.0
    e_t   = (T_err_xy + T_err_xz) / 2.0

    # Reprojection error across (1–2) and (1–3) pairs using your ReprError
    I3 = Matrix{Float64}(I, 3, 3)
    P1 = K_est * hcat(I3, zeros(3))
    P2 = K_est * hcat(R12_est, T12_est)
    P3 = K_est * hcat(R13_est, T13_est)

    reproj_err = 0.5 * (
        ReprError([P1, P2], vcat(p1[1:2, :], p2[1:2, :])) +
        ReprError([P1, P3], vcat(p1[1:2, :], p3[1:2, :]))
    )

    return reproj_err, e_rot, e_t, (R12_est=R12_est, T12_est=T12_est, R13_est=R13_est, T13_est=T13_est)
end

# --------------------------------------------------------------------
# Verifier (now uses compute_repro_error for mode="repro")
# --------------------------------------------------------------------
function verify_solution(real_sols; mode::AbstractString="kruppa", fguvs::Bool=false,
                         scale_img_coords::Bool=false, N=I(3),
                         K_gt=nothing, F12=nothing, F13=nothing, F23=nothing,
                         p1=nothing, p2=nothing, p3=nothing, R2=nothing, t2=nothing, R3=nothing, t3=nothing,
                         Eqs_full=nothing, parameterMatrix=nothing, z0=nothing)

    best_error = Inf
    best_K = nothing
    best_index = -1
    mode_lc = lowercase(mode)

    # Checks per mode
    if mode_lc == "gtnorm"
        isnothing(K_gt) && error("mode=\"GTnorm\" requires K_gt.")
        K_gt = Matrix{Float64}(K_gt)
    elseif mode_lc == "repro"
        any(isnothing, (p1,p2,p3,R2,t2,R3,t3,F12,F13)) && error("mode=\"repro\" requires p1,p2,p3,R2,t2,R3,t3,F12,F13.")
    elseif mode_lc == "constraints"
        any(isnothing, (Eqs_full, parameterMatrix, z0)) && error("mode=\"constraints\" requires Eqs_full, parameterMatrix, z0.")
    else
        error("Unsupported mode: $mode")
    end

    if scale_img_coords
        Nmat = Matrix(N)
    end

    for i in 1:length(real_sols)
        c = real_sols[i]
        K_est = nothing
        err = Inf

        if fguvs
            c = collect(Float64, c)
            @assert length(c) >= 5 "fguvs=true expects 5 parameters"
            K_est = [c[1] c[5] c[3];
                     0.0  c[2] c[4];
                     0.0  0.0  1.0]
        else
            diac = [[c[1], c[2], c[3]] [c[2], c[4], c[5]] [c[3], c[5], 1.0]]  # K K^T
            iac = Symmetric(inv(diac))
            if isposdef(iac)
                U = cholesky(iac).U
                K_est = inv(U')'
                if scale_img_coords
                    K_est = inv(Nmat) * K_est
                end
            else
                # @warn "Skipping candidate with non-PD IAC."
                continue
            end
        end

        K_est === nothing && continue

        if mode_lc == "repro"
            reproj_err, _, _, _ = compute_repro_error(
                K_est, F12, F13,
                p1, p2, p3,
                R2, t2, R3, t3
            )
            err = reproj_err
        elseif mode_lc == "gtnorm"
            err = norm(K_est - K_gt)
        elseif mode_lc == "constraints"
            F_all = fix_parameters(System(Eqs_full, parameters=parameterMatrix), z0)
            vals = evaluate(F_all, c)
            err = norm(vals)
        end

        if isfinite(err) && err < best_error
            best_error = err
            best_K = K_est
            best_index = i
        end
    end

    return best_K, best_error, best_index
end

# ---------------------------------------------------------
# Example usage / quick test (load saved scene)
# ---------------------------------------------------------
using JLD2  # pkg> add JLD2

if abspath(PROGRAM_FILE) == @__FILE__
    include("../kruppa/toolbox/pose.jl")
    include("../solver/lib/geometry.jl")
    include("../kruppa/lib/kruppa-ours.jl")

    using Random
    using LinearAlgebra

    # ---------- Load pre-saved scene ----------
    scene_file = joinpath("../debug_scene.jld2")
    if !isfile(scene_file)
        # error("debug_scene.jld2 not found. Please run the scene generator first.")
        scene_file = joinpath("debug_scene.jld2")
    end

    println("Loading pre-saved scene from $(scene_file)...")
    @load scene_file K_gt x0 p1 p2 p3 R2 t2 R3 t3 F12 F13 F23 e12 e13 e23 z0
    K_gt = Matrix(K_gt)
    fx_gt, fy_gt, cx_gt, cy_gt, s_gt = x0
    println("✅ Scene loaded successfully!")

    # # ===== Consensus check =====
    # F_all = fix_parameters(System(eqs, parameters=parameterMatrix), z0)
    # vals = evaluate(F_all, x0)
    # residuals = norm(vals)
    # println(residuals)
    # # ===== Consensus check =====

    # ---------- Build DIAC-5 candidates around K_gt ----------
    C = K_gt * K_gt'                           # DIAC = K K'
    diac5 = [C[1,1], C[1,2], C[1,3], C[2,2], C[2,3]]
    diac5_near = diac5 .+ 0.01 .* randn!(similar(diac5))
    diac5_far  = diac5 .+ 10.0  .* randn!(similar(diac5))

    real_sols    = [diac5, diac5_near, diac5_far]
    println("Number of candidate DIAC-5 vectors = ", length(real_sols))

    # ---------- verify_solution: GTnorm ----------
    K_best_gtn, best_err_gtn, best_index_gtn = verify_solution(real_sols; mode="gtnorm", K_gt=K_gt)
    println("\n[GTnorm] best_err_gtn = ", best_err_gtn)
    println("[GTnorm] ‖K_best - K_gt‖_F = ", norm(K_best_gtn - K_gt))
    @assert isfinite(best_err_gtn)

    # ---------- verify_solution: REPRO (uses compute_repro_error internally) ----------
    K_best_rep, best_err_rep, best_index_rep = verify_solution(
        real_sols;
        mode = "repro",
        p1   = p1, p2 = p2, p3 = p3,
        R2   = R2, t2 = t2,
        R3   = R3, t3 = t3,
        F12  = F12, F13 = F13
    )
    println("\n[REPRO] mean reprojection error (pixels, averaged over 1–2 and 1–3) = ", best_err_rep)
    @assert isfinite(best_err_rep)

    # ---------- Reference repro error at ground-truth K ----------
    ref_reproj, ref_e_rot, ref_e_t, _ = compute_repro_error(
        K_gt, F12, F13, p1, p2, p3, R2, t2, R3, t3; K_cheirality=K_gt
    )
    println("[REPRO] reference with K_gt: repro = ", ref_reproj,
            ", rot_err(deg) ≈ ", ref_e_rot, ", t_err(deg) ≈ ", ref_e_t)

    println("\nAll saved-scene tests passed ✅")
end
