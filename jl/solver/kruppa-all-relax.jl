using HDF5
using HomotopyContinuation
using LinearAlgebra
using CSV
using DataFrames
using Polynomials
using Logging, Dates
using ImageProjectiveGeometry
using ArgParse
using Statistics
using Random
using StatsBase


function parse_commandline()
    s = ArgParseSettings()

    @add_arg_table s begin
        "--num-evals"
            help = "Number of synthetic scenes to generate"
            arg_type = Int
            default = 3
        "--seed"
            help = "Number of synthetic scenes to generate"
            arg_type = Int
            default = 2025
        "--data-path"
            help = "Dataset name (e.g. 'fountain-P11')"
            arg_type = String
            required = true
        "--algo"
            help = "Algorithm: one of '6-points', '7-points', or '8-points'"
            arg_type = String
            default = "6-points"
        "--ours"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = true
        "--if-fguvs"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--in-path"
            arg_type = String
            default = "./data/full_jl_sampled/1-2-2-sampled.jl"
        "--out-path"
            arg_type = String
            default = "./results/test.csv"
        "--if-paramHC-wh-monoHC"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--if-scale-img-coords"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--if-sampleK"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
    end

    return parse_args(s)
end

# --- Parse args
args = parse_commandline()

# Split the path and extract parts
parts = split(args["data-path"], '/')
dataset = parts[end-1]                 # "SfM-eval"
scene = replace(basename(parts[end]), r"_(processed|bundle)\.h5" => "")

println("dataset = $dataset, scene = $scene")
if dataset == "colmap-public"
    if scene == "gerrard-hall"
        img_w, img_h = 5616, 3744
    elseif scene == "south-building"
        img_w, img_h = 3072, 2304
    end
elseif dataset == "SfM-eval"
    img_w, img_h = 3072, 2048
elseif dataset == "strecha08"
    if scene == "brussel"
        img_w, img_h = 2048, 1360
    elseif scene == "rathaus"
        img_w, img_h = 3072, 2048
    elseif scene == "semper"
        img_w, img_h = 3072, 2048
    end
end

num_evals = args["num-evals"]
algo = args["algo"]
if_ours = args["ours"]
if_fguvs = args["if-fguvs"]
mkpath(dirname(args["out-path"]))

# Get combs data
include(args["in-path"])

# Determine number of points
npoints = if algo == "6-points"
    6
elseif algo == "7-points"
    7
elseif algo == "8-points"
    8
else
    error("Unsupported algorithm: $algo. Use '6-points', '7-points', or '8-points'.")
end

# ====== Kruppa-related ======
include("../solver/lib/synthetic.jl");
include("../solver/lib/utils.jl");
include("../solver/lib/geometry.jl");
include("../solver/lib/rpac.jl");
include("../SZHT/SZHT.jl");
include("../kruppa/toolbox/pose.jl")

# #######################################################
include("../kruppa/lib/random.jl")
include("../kruppa/lib/utils.jl")
if if_ours
    if if_fguvs
        include("../kruppa/lib/kruppa-fguvs.jl")
    else
        include("../kruppa/lib/kruppa-ours.jl")
    end
else
    include("../kruppa/lib/kruppa.jl")
    error("Not supported yet.")
end
include("../kruppa/lib/fundamental.jl")
include("../kruppa/toolbox/fund.jl")
include("../synthetic/lib/sample-scene.jl")


# ------------------------------------------------------------------------------------------
# 1. Load data from file.

h5open(args["data-path"], "r") do f
    global names    = read(f["names"])      :: Vector{String}
    global K_gt     = read(f["K"])          :: Matrix{Float64}
    global R_cw     = read(f["R_cw"])       :: Array{Float64,3}  # 3x3xV
    global t_cw     = read(f["t_cw"])       :: Matrix{Float64}   # 3xV
    global points3D = read(f["points3D"])   :: Matrix{Float64}   # 3xN

    println("views = ", length(names))
    println("K =\n", K_gt)
    println(size(K_gt))
    println(size(R_cw))
    println(size(t_cw))
    println("points3D size = ", size(points3D))
    # max and min of points3D
    println("points3D x in [", minimum(points3D[1, :]), ", ", maximum(points3D[1, :]), "]")
    println("points3D y in [", minimum(points3D[2, :]), ", ", maximum(points3D[2, :]), "]")
    println("points3D z in [", minimum(points3D[3, :]), ", ", maximum(points3D[3, :]), "]")
end

# GT intrinsics
K_gt = transpose(K_gt)
fx_gt, fy_gt = K_gt[1, 1], K_gt[2, 2]
cx_gt, cy_gt = K_gt[1, 3], K_gt[2, 3]
s_gt = K_gt[1, 2]

R1, R2, R3 = R_cw[:, :, 1], R_cw[:, :, 2], R_cw[:, :, 3]
t1, t2, t3 = t_cw[:, 1], t_cw[:, 2], t_cw[:, 3]
println(size(R1), size(R2), size(R3))
println(size(t1), size(t2), size(t3))

Random.seed!(args["seed"])

if args["if-scale-img-coords"]
    global N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)

    # scale image points
    Kndc = N * K_gt
    P1 = Kndc * hcat(R1, t1)
    P2 = Kndc * hcat(R2, t2)
    P3 = Kndc * hcat(R3, t3)
    pts2D_1 = P1 * vcat(points3D, ones(1, size(points3D, 2)))
    pts2D_1 = (pts2D_1 / pts2D_1[3])[1:2, :]
    pts2D_2 = P2 * vcat(points3D, ones(1, size(points3D, 2)))
    pts2D_2 = (pts2D_2 / pts2D_2[3])[1:2, :]
    pts2D_3 = P3 * vcat(points3D, ones(1, size(points3D, 2)))
    pts2D_3 = (pts2D_3 / pts2D_3[3])[1:2, :]
    println("Image 1 coords: x in [", minimum(pts2D_1[1, :]), ", ", maximum(pts2D_1[1, :]), "], y in [", minimum(pts2D_1[2, :]), ", ", maximum(pts2D_1[2, :]), "]")
    println("Image 2 coords: x in [", minimum(pts2D_2[1, :]), ", ", maximum(pts2D_2[1, :]), "], y in [", minimum(pts2D_2[2, :]), ", ", maximum(pts2D_2[2, :]), "]")
    println("Image 3 coords: x in [", minimum(pts2D_3[1, :]), ", ", maximum(pts2D_3[1, :]), "], y in [", minimum(pts2D_3[2, :]), ", ", maximum(pts2D_3[2, :]), "]")
else
    P1 = K_gt * hcat(R1, t1)
    P2 = K_gt * hcat(R2, t2)
    P3 = K_gt * hcat(R3, t3)
    println(size(P1), size(P2), size(P3))

    pts2D_1 = P1 * vcat(points3D, ones(1, size(points3D, 2)))
    pts2D_1 = (pts2D_1 / pts2D_1[3])[1:2, :]
    pts2D_2 = P2 * vcat(points3D, ones(1, size(points3D, 2)))
    pts2D_2 = (pts2D_2 / pts2D_2[3])[1:2, :]
    pts2D_3 = P3 * vcat(points3D, ones(1, size(points3D, 2)))
    pts2D_3 = (pts2D_3 / pts2D_3[3])[1:2, :]
    println(size(pts2D_1), size(pts2D_2), size(pts2D_3))
    # show max and min of img coords
    println("Image 1 coords: x in [", minimum(pts2D_1[1, :]), ", ", maximum(pts2D_1[1, :]), "], y in [", minimum(pts2D_1[2, :]), ", ", maximum(pts2D_1[2, :]), "]")
    println("Image 2 coords: x in [", minimum(pts2D_2[1, :]), ", ", maximum(pts2D_2[1, :]), "], y in [", minimum(pts2D_2[2, :]), ", ", maximum(pts2D_2[2, :]), "]")
    println("Image 3 coords: x in [", minimum(pts2D_3[1, :]), ", ", maximum(pts2D_3[1, :]), "], y in [", minimum(pts2D_3[2, :]), ", ", maximum(pts2D_3[2, :]), "]")
end

nsamples = size(pts2D_1, 2)
# ------------------------------------------------------------------------------------------


function generate_synthetic_batch(num_evals, algo, npoints, if_ours, sampled_eqs, parameterMatrix, unknownMatrix)
    global failures = 0
    l_num_realSols = Int[]
    l_mpe_fx = Float64[]
    l_mpe_fy = Float64[]
    l_mpe_cx = Float64[]
    l_mpe_cy = Float64[]
    l_mpe_s  = Float64[]
    l_sum_mpe = Float64[]
    l_e_rot  = Float64[]
    l_e_t    = Float64[]
    l_e_repr = Float64[]
    failures = 0
    # --- Jacobian metrics (new) ---
    l_jac_rank   = Int[]
    l_condJx      = Float64[]
    l_best_error = Float64[]

    Random.seed!(args["seed"])  # Reset the random seed for reproducibility!

    for j in 1:num_evals
    
        # ============================================= Sample a new scene
        if args["if-scale-img-coords"]
            Kndc = N * K_gt
            C = Kndc * Kndc'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
        else
            C = K_gt * K_gt'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
        end

        # sample_indices = randperm(size(pts2D_1, 2))[1:npoints]
        sample_indices = sample(1:nsamples, npoints, replace=false)

        p1 = pts2D_1[:, sample_indices]'
        p2 = pts2D_2[:, sample_indices]'
        p3 = pts2D_3[:, sample_indices]'

        F12, F13, F23 = compute_fundamentals(p1, p2, p3, algo, npoints; verbose=false)

        # --- minimal kernel check: resample if any F has empty nullspace(Fᵀ) or fails SVD rank-2 heuristic ---
        if F12 === nothing || F13 === nothing || F23 === nothing
            if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Missing fundamental matrix. Resampling ..."; end
            continue
        end
        # --- minimal kernel check: resample if any F has empty nullspace(Fᵀ) ---
        if size(nullspace(transpose(F12)), 2) == 0 ||
            size(nullspace(transpose(F13)), 2) == 0 ||
            size(nullspace(transpose(F23)), 2) == 0
            if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Kernel empty (full-rank F). Resampling ..."; end
            continue
        end

        global e12, e13, e23 = nullspace(transpose(F12)), nullspace(transpose(F13)), nullspace(transpose(F23))

        if if_ours
            global z0 = [
                # Epipoles
                e12[1:3]; e13[1:3]; e23[1:3];
                # F matrices
                (F12...); (F13...); (F23...);
            ]
        else
            global S1, U1, V1 = get_params(F12)
            global S2, U2, V2 = get_params(F13)
            global S3, U3, V3 = get_params(F23)

            global z0 = [
                # r[1:3]
                S1[1]; S2[1]; S3[1];
                # s[1:3]
                S1[2]; S2[2]; S3[2];
                # U matrices
                (U1...); (U2...); (U3...);
                # V matrices
                (V1...); (V2...); (V3...);
            ]
        end
        # ============================================= Sample a new scene
    
        F = System(sampled_eqs, parameters=parameterMatrix)
        
        J = jacobian(F, x0, z0)
        n = rank(J)
        # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] rank(J) = $n"

        # ---- NEW: record Jacobian metrics every trial ----
        push!(l_jac_rank, n)
        svals = svdvals(J)
        σmax = svals[1]
        σmin = svals[end]
        κ2 = σmin == 0 ? Inf : σmax / σmin
        push!(l_condJx, κ2)

        if n == 5
            # _vec = subs(sampled_eqs, vcat(unknownMatrix, parameterMatrix) => vcat(x0, z0))
            # _norm = norm(_vec)
            # println("Substituted System: $_vec")
            # println("Norm: $_norm")
        
            if args["if-paramHC-wh-monoHC"]
                target_parameters = z0
                all_sols = solve(F, start_solutions; start_parameters, target_parameters, show_progress = false)
            else
                F0 = fix_parameters(F,z0)
                all_sols = solve(F0)
            end
            
            num_realSols = length(real_solutions(all_sols))
            real_sols = real_solutions(all_sols)
            # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Solver returned $(length(real_sols)) real solutions."
        
            best_error = 1e12
            best_sol = []
            
            for c in real_sols
                if if_fguvs
                    K_est = [[c[1], c[5], c[3]] [0, c[2], c[4]] [0, 0, 1]]
                else
                    diac = [[c[1], c[2], c[3]] [c[2], c[4], c[5]] [c[3], c[5], 1]]  # K K^T
                    iac = Symmetric(inv(diac))
                    if !isposdef(iac)
                        # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Skipping non-positive-definite K."
                        continue
                    end
                    U = cholesky(iac).U
                    K_est = inv(U')'
                    if args["if-scale-img-coords"]  # rescale back to pixel coords
                        K_est = inv(N) * K_est
                    end
                end

                # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] $(norm(K_est - K_gt))"
                if norm(K_est - K_gt) < best_error
                    best_error = norm(K_est - K_gt)
                    best_sol = K_est
                    global best_real_sol = c
                end
            end
        
            if length(best_sol) > 0
                push!(l_best_error, best_error)
                push!(l_num_realSols, length(real_solutions(all_sols)))
        
                K_est = best_sol
                # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Found best solution with error = $best_error"
        
                mpe_fx = abs(best_sol[1, 1] - fx_gt) / fx_gt
                mpe_fy = abs(best_sol[2, 2] - fy_gt) / fy_gt
                mpe_cx = abs(best_sol[1, 3] - cx_gt) / cx_gt
                mpe_cy = abs(best_sol[2, 3] - cy_gt) / cy_gt
                mpe_s = s_gt != 0 ? abs(best_sol[1, 2] - s_gt) / s_gt : abs(best_sol[1, 2] - s_gt)
                mpe_s = mpe_s * 2 * 10 / (fx_gt + fy_gt)  # Andrea's normalization
        
                push!(l_mpe_fx, mpe_fx)
                push!(l_mpe_fy, mpe_fy)
                push!(l_mpe_cx, mpe_cx)
                push!(l_mpe_cy, mpe_cy)
                push!(l_mpe_s, mpe_s)
                push!(l_sum_mpe, mpe_fx + mpe_fy + mpe_cx + mpe_cy + mpe_s)
        
                # F12 to E12
                E12 = K_est' * F12 * K_est
                Rs, Ts = decomposeEssentialMatrix(E12)
                R12_est, T12_est, _ = chooseRealizableSolution(Rs, Ts, K_gt, K_gt, p1', p2')
                T12_est = T12_est / norm(T12_est) * norm(t2)
                # F13 to E13
                E13 = K_est' * F13 * K_est
                Rs, Ts = decomposeEssentialMatrix(E13)
                R13_est, T13_est, _ = chooseRealizableSolution(Rs, Ts, K_gt, K_gt, p1', p3')
                T13_est = T13_est / norm(T13_est) * norm(t3)
        
                R_err_xy, T_err_xy = AngError(hcat(R2, t2), hcat(R12_est, T12_est))
                R_err_xz, T_err_xz = AngError(hcat(R3, t3), hcat(R13_est, T13_est))
                # println("Rt error: ", R_err_xy, ", ", R_err_xz, ", ", T_err_xy, ", ", T_err_xz)
        
                e_rot = (R_err_xy + R_err_xz) / 2.0
                e_t = (T_err_xy + T_err_xz) / 2.0

                # P_cal = [K_est * hcat(I, [0, 0, 0]), K_est * hcat(R12_est, T12_est), K_est * hcat(R13_est, T13_est)]
                reproj_err = 0.5 * (ReprError([K_est * hcat(I, [0, 0, 0]), K_est * hcat(R12_est, T12_est)], [p1[1:2,:]; p2[1:2,:]]) + ReprError([K_est * hcat(I, [0, 0, 0]), K_est * hcat(R13_est, T13_est)], [p1[1:2,:]; p3[1:2,:]]))
                
                push!(l_e_rot, e_rot)
                push!(l_e_t, e_t)
                # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] reproj_err = $reproj_err"
                push!(l_e_repr, reproj_err)
            else
                global failures = failures + 1
                # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] No valid (positive-definite) K found among real solutions, skipping solver."
            end
        else
            global failures = failures + 1
            # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Rank deficient Jacobian, skipping solver."
        end
    end

    return (
        l_jac_rank, l_condJx, l_num_realSols,
        l_mpe_fx, l_mpe_fy, l_mpe_cx, l_mpe_cy, l_mpe_s, l_sum_mpe,
        l_e_rot, l_e_t, l_e_repr, l_best_error, failures
    )

end

finmean(v) = begin
    w = filter(isfinite, v)
    isempty(w) ? NaN : mean(w)
end


# ======== Miminal Relaxations
csv_file = args["out-path"]

# Define column names and types
df_empty = DataFrame(
    eqs      = String[],
    jac_rank  = Int[],
    condJx     = Float64[],
    num_realSols = Int[],
    failures = Int[],
    mpe_fx   = Float64[],
    mpe_fy   = Float64[],
    mpe_cx   = Float64[],
    mpe_cy   = Float64[],
    mpe_s    = Float64[],
    e_rot    = Float64[],
    e_t      = Float64[],
    reproj   = Float64[],
    best_error = Float64[],
    sum_mpe = Float64[],
)

# Save it to CSV (no rows, just headers)
CSV.write(csv_file, df_empty)

# # # For debugging
# combs = [
#     ([11], [4, 11], [12, 13])
# ]

for (i, c) in enumerate(combs)
    timestamp = Dates.format(now(), "yyyy-mm-dd HH:MM:SS")
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] >>> [$i/$(length(combs))] $c"

    inds = vcat([i + 1 for i in c[1]], [i + 1 + 15 for i in c[2]], [i + 1 + 30 for i in c[3]])
    sampled_eqs = eqs[inds]

    result = generate_synthetic_batch(num_evals, algo, npoints, if_ours, sampled_eqs, parameterMatrix, unknownMatrix)

    l_jac_rank, l_condJx, l_num_realSols,
    l_mpe_fx, l_mpe_fy, l_mpe_cx, l_mpe_cy, l_mpe_s, l_sum_mpe,
    l_e_rot, l_e_t, l_e_repr, l_best_error, failures = result

    row = DataFrame((
        eqs = [string(c)],
        jac_rank  = [round(Int, finmean(l_jac_rank))], condJx = [finmean(l_condJx)],
        num_realSols = [finmean(l_num_realSols)], failures = [failures],
        mpe_fx = [finmean(l_mpe_fx)], mpe_fy = [finmean(l_mpe_fy)],
        mpe_cx = [finmean(l_mpe_cx)], mpe_cy = [finmean(l_mpe_cy)],
        mpe_s = [finmean(l_mpe_s)], e_rot = [finmean(l_e_rot)], e_t = [finmean(l_e_t)],
        reproj = [finmean(l_e_repr)], best_error = [finmean(l_best_error)], sum_mpe = [finmean(l_sum_mpe)]
    ))

    open(csv_file, "a") do io
        CSV.write(io, row, append=true)
    end
end
