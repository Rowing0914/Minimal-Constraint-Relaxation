# include("../../kruppa/toolbox/pose.jl")
# include("../../solver/lib/geometry.jl")


function evaluate_calibration(
    K_best::Union{Nothing, AbstractMatrix{<:Real}},
    F12::AbstractMatrix{<:Real},
    F13::AbstractMatrix{<:Real},
    K_gt::AbstractMatrix{<:Real},
    fx_gt::Real,
    fy_gt::Real,
    cx_gt::Real,
    cy_gt::Real,
    s_gt::Real,
    p1::AbstractMatrix{<:Real},
    p2::AbstractMatrix{<:Real},
    p3::AbstractMatrix{<:Real},
    R2::AbstractMatrix{<:Real},
    R3::AbstractMatrix{<:Real},
    t2::AbstractVector{<:Real},
    t3::AbstractVector{<:Real}
)
    # ============================================= Final Evaluation
    if K_best === nothing
        return nothing
    end

    K_est = K_best

    mpe_fx = abs(K_est[1, 1] - fx_gt) / fx_gt
    mpe_fy = abs(K_est[2, 2] - fy_gt) / fy_gt
    mpe_cx = abs(K_est[1, 3] - cx_gt) / cx_gt
    mpe_cy = abs(K_est[2, 3] - cy_gt) / cy_gt
    mpe_s = s_gt != 0 ? abs(K_est[1, 2] - s_gt) / s_gt : abs(K_est[1, 2] - s_gt)
    mpe_s *= 2 * 10 / (fx_gt + fy_gt)  # Andrea's normalization

    # ======== Pose errors
    E12 = K_est' * F12 * K_est
    Rs, Ts = decomposeEssentialMatrix(E12)
    R12_est, T12_est, _ = chooseRealizableSolution(Rs, Ts, K_gt, K_gt, p1', p2')
    T12_est = T12_est / norm(T12_est) * norm(t2)

    E13 = K_est' * F13 * K_est
    Rs, Ts = decomposeEssentialMatrix(E13)
    R13_est, T13_est, _ = chooseRealizableSolution(Rs, Ts, K_gt, K_gt, p1', p3')
    T13_est = T13_est / norm(T13_est) * norm(t3)

    R_err_xy, T_err_xy = AngError(hcat(R2, t2), hcat(R12_est, T12_est))
    R_err_xz, T_err_xz = AngError(hcat(R3, t3), hcat(R13_est, T13_est))

    e_rot = (R_err_xy + R_err_xz) / 2.0
    e_t = (T_err_xy + T_err_xz) / 2.0

    reproj_err = 0.5 * (
        ReprError([K_est * hcat(I, [0, 0, 0]), K_est * hcat(R12_est, T12_est)], [p1[1:2, :]; p2[1:2, :]]) +
        ReprError([K_est * hcat(I, [0, 0, 0]), K_est * hcat(R13_est, T13_est)], [p1[1:2, :]; p3[1:2, :]])
    )

    sum_mpe = mpe_fx + mpe_fy + mpe_cx + mpe_cy + mpe_s

    return (
        K_est = K_est,
        mpe = (fx = mpe_fx, fy = mpe_fy, cx = mpe_cx, cy = mpe_cy, s = mpe_s, sum = sum_mpe),
        e_rot = e_rot,
        e_t = e_t,
        reproj_err = reproj_err
    )
end


# ---------------------------------------------------------
# Example usage / quick test (load saved scene)
# ---------------------------------------------------------
using JLD2   # pkg> add JLD2

if abspath(PROGRAM_FILE) == @__FILE__
    include("../kruppa/toolbox/pose.jl")
    include("../solver/lib/geometry.jl")

    using Random
    using LinearAlgebra

    # ---------- Image size ----------
    img_w = 640
    img_h = 480

    # ---------- Load pre-saved scene ----------
    scene_file = joinpath("../debug_scene.jld2")
    if !isfile(scene_file)
        error("debug_scene.jld2 not found. Please run the scene generator first.")
    end

    println("Loading pre-saved scene from $(scene_file)...")
    @load scene_file K_gt x0 p1 p2 p3 R2 t2 R3 t3 F12 F13 F23 e12 e13 e23 z0
    K_gt = Matrix(K_gt)
    fx_gt, fy_gt, cx_gt, cy_gt, s_gt = x0
    println("✅ Scene loaded successfully!")

    println("p1 size: ", size(p1))
    println("p2 size: ", size(p2))
    println("p3 size: ", size(p3))
    println("K_gt =\n", K_gt)
    println("fx_gt = $fx_gt, fy_gt = $fy_gt, cx_gt = $cx_gt, cy_gt = $cy_gt, s_gt = $s_gt")
    println("F12 =\n", F12)
    println("F13 =\n", F13)
    println("F23 =\n", F23)
    println("e12 = $e12")
    println("e13 = $e13")
    println("e23 = $e23")

    # ---------- Quick evaluation ----------
    K_best = K_gt  # sanity check (ideal case)

    result = evaluate_calibration(
        K_best,
        F12, F13,
        K_gt,
        fx_gt, fy_gt, cx_gt, cy_gt, s_gt,
        p1, p2, p3,
        R2, R3, t2, t3
    )

    println("\n=== Evaluation summary ===")
    if result === nothing
        println("No K_best provided; evaluation skipped.")
    else
        println("K_est =\n", result.K_est)
        println("MPEs   : fx=$(result.mpe.fx), fy=$(result.mpe.fy), cx=$(result.mpe.cx), cy=$(result.mpe.cy), s=$(result.mpe.s)")
        println("sum MPE: ", result.mpe.sum)
        println("e_rot  : ", result.e_rot)
        println("e_t    : ", result.e_t)
        println("reproj : ", result.reproj_err)
    end
end
