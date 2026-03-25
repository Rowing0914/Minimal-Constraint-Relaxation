# === CLI Argument Parsing (ArgParse.jl) ===
using HDF5
using ArgParse
using HomotopyContinuation
using LinearAlgebra
using CSV
using Statistics
using DataFrames
using Combinatorics
using Random
using MAT
using StatsBase
using Polynomials
using ImageProjectiveGeometry
using Logging, Dates


function parse_commandline()
    s = ArgParseSettings(; prog = "kruppa_runner.jl", description =
        "Relative-Pose AutoCalibration: run voting/RANSAC.")

    @add_arg_table s begin
        "--seed"
            help = "Random seed for reproducibility"
            arg_type = Int
            default = 1
        "--solver"
            help = "kruppa / single-best / ours"
            arg_type = String
            default = "kruppa"
        "--data-path"
            help = "Dataset name (e.g. 'fountain-P11')"
            arg_type = String
            required = true
        "--epipolar-algo"
            help = "Algorithm: one of '6-points', '7-points', or '8-points'"
            arg_type = String
            default = "6-points"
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
        "--dir-monoHC-sols"
            arg_type = String
            default = "../synthetic/results/monoSols"
        "--if-scale-img-coords"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--ransac-iters"
            help = "Maximum RANSAC iterations"
            arg_type = Int
            default = 300
            default = 1
        "--vote"
            help = "Voting method over candidate K: one of 'none', 'mean', or 'median'"
            arg_type = String
            default = "none"
        "--sol-verify-type"
            help = "gtnorm, repro"
            arg_type = String
            default = "gtnorm"
    end

    return parse_args(s)
end

# --- Parse args & map to your original variable names ---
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

algo = args["epipolar-algo"]
if_ours = args["solver"] != "kruppa"
vote_method = args["vote"]   # <— new
ransac_maximum_iters = args["ransac-iters"]
mkpath(dirname(args["out-path"]))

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

if vote_method != "none"
    include("../kruppa/voting-algos.jl")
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
include("../kruppa/verify-solution.jl")
include("../kruppa/evaluate_calibration.jl")

if if_ours
    include("../kruppa/lib/kruppa-ours.jl")

    # === Read eq-sets from CSV ===
    df_in = CSV.read(args["in-path"], DataFrame)

    function parse_eqs(eqs_str::AbstractString)
        tup = Meta.parse(eqs_str) |> eval
        # convert (g1,g2,g3) 0-based -> 1-based, plus group offsets 0,15,30
        return vcat([i + 1 for i in tup[1]], [i + 15 + 1 for i in tup[2]], [i + 30 + 1 for i in tup[3]])
    end

    df_in.eqs_parsed = [parse_eqs(s) for s in df_in.eqs_str]
    # `eqs` here is the global vector of all equations included earlier
    relaxations = [eqs[df_in.eqs_parsed[i]] for i in 1:length(df_in.eqs_parsed)]
    @info "Parsed $(length(relaxations)) equation sets."
else
    include("../kruppa/lib/kruppa.jl")
end
include("../kruppa/lib/fundamental.jl")
include("../kruppa/toolbox/fund.jl")
include("../synthetic/lib/sample-scene.jl")
include("../synthetic/lib/synthetic-sample-scene.jl")
include("../solver/lib/load_dataset.jl")


finmean(v) = begin
    w = filter(isfinite, v)
    isempty(w) ? NaN : mean(w)
end

# ======== Miminal Relaxations
csv_file = args["out-path"]

# Define column names and types
df_empty = DataFrame(
    num_realSols = Int[], sum_mpe  = Float64[], 
    mpe_fx   = Float64[], mpe_fy   = Float64[], mpe_cx   = Float64[], mpe_cy   = Float64[],
    mpe_s    = Float64[], e_rot    = Float64[], e_t      = Float64[], reproj   = Float64[],
    fx_gt = Float64[], fy_gt = Float64[], cx_gt = Float64[], cy_gt = Float64[], s_gt = Float64[],
    fx_best = Float64[], fy_best = Float64[], cx_best = Float64[], cy_best = Float64[], s_best = Float64[],
)


# Save it to CSV (no rows, just headers)
CSV.write(csv_file, df_empty)

# ------------------------------------------------------------------------------------------
global failures = 0
Random.seed!(args["seed"])

# 1. Load data from file.
data_path = args["data-path"]
if_NDC = args["if-scale-img-coords"]

parts = split(data_path, '/')
dataset = String(parts[end-1])
scene = replace(basename(parts[end]), r"_(processed|bundle)\.h5" => "")

img_w, img_h = get_img_size(dataset, scene)

K_gt, pts2D_1, pts2D_2, pts2D_3, R1, t1, R2, t2, R3, t3, nsamples, N = load_data(data_path, if_NDC, img_w, img_h)
fx_gt, fy_gt, cx_gt, cy_gt, s_gt = K_gt[1,1], K_gt[2,2], K_gt[1,3], K_gt[2,3], K_gt[1,2]
# ------------------------------------------------------------------------------------------


# ----------------------- ADDED: trackers for the best (min reprojection error) over all iters
best_reproj_err = Inf
best_num_realSols = 0
best_mpe_fx, best_mpe_fy = NaN, NaN
best_mpe_cx, best_mpe_cy = NaN, NaN
best_mpe_s = NaN
best_e_rot, best_e_t = Inf, Inf
best_sum_mpe = Inf

best_fx, best_fy = NaN, NaN
best_cx, best_cy = NaN, NaN
best_s = NaN
# --------------------------------------------------------------------

for i in 1:ransac_maximum_iters
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] >>> Eval: $i / $ransac_maximum_iters"

    # Refresh errors
    mpe_fx, mpe_fy, mpe_cx, mpe_cy, mpe_s = Inf, Inf, Inf, Inf, Inf
    e_rot, e_t, reproj_err = Inf, Inf, Inf

    if args["solver"] == "kruppa"
        sampled_eqs = eqs
    else
        # Todo: does this sample the scene works for all other relaxations?
        sampled_eqs = relaxations[1]  # o/w use the first relaxation to sample the scene
    end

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

    # ============================================= Run solver
    num_realSols = NaN
    real_sols = []
    if args["solver"] in ["kruppa", "single-best"]  # single-best / kruppa-baseline
        F = System(sampled_eqs, parameters=parameterMatrix)
        J = jacobian(F, x0, z0)
        n = rank(J)
        # _vec = subs(sampled_eqs, vcat(unknownMatrix, parameterMatrix) => vcat(x0, z0))
        # _norm = norm(_vec)
        # println("Norm: $_norm")
        # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] rank(J) = $n"
        if n == 5
            if args["if-paramHC-wh-monoHC"]
                solver_tag = if if_ours "ours" else "kruppa" end
                scale_tag = args["if-scale-img-coords"] ? "scaled" : "unscaled"
                out_base = joinpath(args["dir-monoHC-sols"], solver_tag * "-" * scale_tag)
                if if_ours
                    eqsid = string(df_in.eqs_parsed[1])
                else
                    eqsid = "a"
                end
                _out_base = joinpath(out_base, eqsid)
                println("Reading from: ", _out_base)
                start_solutions = read_solutions(_out_base * "-sols.txt")
                start_parameters = read_parameters(_out_base * "-params.txt")

                target_parameters = z0
                all_sols = solve(F, start_solutions; start_parameters, target_parameters, show_progress = false)
            else
                F0 = fix_parameters(F,z0)
                all_sols = solve(F0)
            end
            real_sols = real_solutions(all_sols)
            num_realSols = length(real_sols)

            # # === debug
            # num_realSols = 4
            # a = [9.9272279465e6, 1.5310458989e6, 1520.69, 8.654246881699998e6, 1006.81]
            # real_sols = [a, a, a, a]
            # # === debug
        end
    else  # ours or RANSAC
        # Collect N predictions
        predictions = []  # Vector of vectors
        for j in 1:length(relaxations)
            relax = relaxations[j]
            F = System(relax, parameters=parameterMatrix)
            J = jacobian(F, x0, z0)
            n = rank(J)

            if n == 5
                if args["if-paramHC-wh-monoHC"]
                    solver_tag = if if_ours "ours" else "kruppa" end
                    scale_tag = args["if-scale-img-coords"] ? "scaled" : "unscaled"
                    out_base = joinpath(args["dir-monoHC-sols"], solver_tag * "-" * scale_tag)
                    if if_ours
                        eqsid = string(df_in.eqs_parsed[j])
                    else
                        eqsid = "a"
                    end
                    _out_base = joinpath(out_base, eqsid)
                    println("Reading from: ", _out_base)
                    start_solutions = read_solutions(_out_base * "-sols.txt")
                    start_parameters = read_parameters(_out_base * "-params.txt")

                    target_parameters = z0
                    all_sols = solve(F, start_solutions; start_parameters, target_parameters, show_progress = false)
                else
                    F0 = fix_parameters(F,z0)
                    all_sols = solve(F0)
                end
                real_sols = real_solutions(all_sols)  # N x 5 matrix
                num_realSols = length(real_sols)

                # # === Debug
                # num_realSols = 4
                # a = [9.9272279465e6, 1.5310458989e6, 1520.69, 8.654246881699998e6, 1006.81]
                # real_sols = [a, a, a, a]
                # # === Debug

                predictions = push!(predictions, real_sols)
            end
        end
        println("Collected $(length(predictions)) predictions from relaxations.")
    end
    # ============================================= Run solver

    # ============================================= Solution verification
    K_best = nothing
    if length(real_sols) > 0
        if args["solver"] in ["kruppa", "single-best"]
            if args["if-scale-img-coords"]
                K_best, best_error = verify_solution(
                    real_sols;
                    scale_img_coords = true,
                    N = N,
                    mode=args["sol-verify-type"], K_gt=K_gt,
                    F12 = F12, F13 = F13,
                    p1 = p1, p2 = p2, p3 = p3,
                    R2 = R2, t2 = t2,
                    R3 = R3, t3 = t3
                )
            else
                K_best, best_error = verify_solution(
                    real_sols;
                    scale_img_coords = false,
                    mode=args["sol-verify-type"], K_gt=K_gt,
                    F12 = F12, F13 = F13,
                    p1 = p1, p2 = p2, p3 = p3,
                    R2 = R2, t2 = t2,
                    R3 = R3, t3 = t3
                )
            end
        else
            # K_best is Vector{Matrix{Float64}}
            K_best = Matrix{Float64}[]
            best_error = []
            # Find best among predictions
            for real_sols in predictions
                if args["if-scale-img-coords"]
                    _K_best, _best_error = verify_solution(real_sols; scale_img_coords=args["if-scale-img-coords"], N=N, mode=args["sol-verify-type"], K_gt=K_gt)
                else
                    _K_best, _best_error = verify_solution(real_sols; mode=args["sol-verify-type"], K_gt=K_gt)
                end
                if !(_K_best === nothing)
                    K_best = push!(K_best, _K_best)
                    best_error = push!(best_error, _best_error)
                end
            end

            if length(K_best) == 0
                K_best = nothing
            else
                if vote_method != "none"
                    if vote_method == "mean"
                        K_best = vote_meanOrMedian(K_best, :mean)
                    elseif vote_method == "median"
                        K_best = vote_meanOrMedian(K_best, :median)
                    else
                        error("Unsupported --vote=$(vote_method). Use 'none', 'mean', or 'median'.")
                    end
                else
                    min_error_ind = argmin(best_error)
                    K_best = K_best[min_error_ind]
                end
            end
        end
    end
    # ============================================= Solution verification

    # ============================================= Final Evaluation
    result = nothing  # ------------------- ADDED: guard variable
    if !(K_best === nothing)
        result = evaluate_calibration(
            K_best,
            F12, F13,
            K_gt,
            fx_gt, fy_gt, cx_gt, cy_gt, s_gt,
            p1, p2, p3,
            R2, R3, t2, t3
        )

        mpe_fx = result.mpe.fx
        mpe_fy = result.mpe.fy
        mpe_cx = result.mpe.cx
        mpe_cy = result.mpe.cy
        mpe_s = result.mpe.s
        e_rot = result.e_rot
        e_t = result.e_t
        reproj_err = result.reproj_err
        sum_mpe = result.mpe.sum
    else
        continue
    end

    # ----------------------- ADDED: keep the best (min reprojection error)
    if isfinite(reproj_err) && (reproj_err < best_reproj_err)
        global best_reproj_err = reproj_err
        global best_num_realSols = isnothing(num_realSols) ? 0 : num_realSols
        global best_mpe_fx, best_mpe_fy = mpe_fx, mpe_fy
        global best_mpe_cx, best_mpe_cy = mpe_cx, mpe_cy
        global best_mpe_s = mpe_s
        global best_e_rot, best_e_t = e_rot, e_t
        global best_sum_mpe = sum_mpe

        # --- NEW: record K_best entries
        fx_hat = K_best[1, 1]
        fy_hat = K_best[2, 2]
        cx_hat = K_best[1, 3]
        cy_hat = K_best[2, 3]
        s_hat  = K_best[1, 2]

        global best_fx, best_fy = fx_hat, fy_hat
        global best_cx, best_cy = cx_hat, cy_hat
        global best_s = s_hat
    end
    # --------------------------------------------------------------------

    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Current reproj error = $reproj_err, pose error (rot) = $e_rot, (trans) = $e_t, K error sum = $sum_mpe"
end

# log only the best error out of all RANSAC iters w/h dataset-name and triplet in CSV
dataset = split(basename(args["data-path"]), ".")[1]
output_dir = args["out-path"]
output_dir = dirname(output_dir)

# ----------------------- CHANGED: write best_* values found across the loop
row = DataFrame((
    num_realSols = [best_num_realSols], sum_mpe = [best_sum_mpe], 
    mpe_fx = [best_mpe_fx], mpe_fy = [best_mpe_fy], mpe_cx = [best_mpe_cx], mpe_cy = [best_mpe_cy],
    mpe_s = [best_mpe_s], e_rot = [best_e_rot], e_t = [best_e_t], reproj = [best_reproj_err],        
    fx_gt = [fx_gt], fy_gt = [fy_gt], cx_gt = [cx_gt], cy_gt = [cy_gt], s_gt = [s_gt],
    fx_best = [best_fx], fy_best = [best_fy], cx_best = [best_cx], cy_best = [best_cy], s_best = [best_s],
))

open(csv_file, "a") do io
    CSV.write(io, row, append=true)
end
