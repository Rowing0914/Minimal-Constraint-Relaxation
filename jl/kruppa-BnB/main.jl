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
    s = ArgParseSettings()

    @add_arg_table s begin
        "--stddev"
            help = "Standard deviation of Gaussian noise to add"
            arg_type = Float64
            default = 0.0
        "--num-evals"
            help = "Number of synthetic scenes to generate"
            arg_type = Int
            default = 3
        "--epipolar-algo"
            help = "Algorithm: one of '6-points', '7-points', or '8-points'"
            arg_type = String
            default = "6-points"
        "--out-path"
            arg_type = String
            default = "./results/test.csv"
        "--if-scale-img-coords"
            help = "Scale image coordinates before processing"
            arg_type = Bool
            default = false
        "--if-sampleK"
            help = "Randomly sample intrinsic K"
            arg_type = Bool
            default = false
        "--seed"
            help = "Random seed for reproducibility"
            arg_type = Int
            default = 1
        "--data-path"
            help = "Dataset name (e.g. 'fountain-P11')"
            arg_type = String
            default = ""

        # ----- Hyper-params for BnB -----
        "--refine-algo"
            help = "Dataset name (e.g. 'fountain-P11')"
            arg_type = String
            default = "none"
        "--maxiter"
            help = "Maximum iterations for refinement"
            arg_type = Int
            default = 10  # default=10 (Fig.1 of Paudel et al. ECCV'18)
        "--tol"
            help = "Tolerance for refinement convergence"
            arg_type = Float64
            default = 1e-5
    end

    return parse_args(s)
end

# --- Parse args
args = parse_commandline()

randn_stddev = args["stddev"]
num_evals = args["num-evals"]
algo = args["epipolar-algo"]
if_NDC = args["if-scale-img-coords"]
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


include("breakBounds.jl")
include("processNode.jl")
include("findPessimisticInliers.jl")
include("computeVolumeRemaining.jl")
include("utils.jl")
include("PriorOnBounds.jl")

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
include("../kruppa/lib/kruppa.jl")
include("../kruppa/lib/fundamental.jl")
include("../kruppa/toolbox/fund.jl")
include("../synthetic/lib/sample-scene.jl")
include("../solver/lib/load_dataset.jl")


# ------------------------------------------------------------------------------------------
global failures = 0
Random.seed!(args["seed"])
data_path = args["data-path"]

if data_path == ""
    # Scene params
    rot_range = π / 4
    trl_range = 0.5
    trl_min_norm = 0.1
    num_points = 1000

    # Camera params
    img_w = 640
    img_h = 480
else
    # 1. Load data from file.
    parts = split(data_path, '/')
    dataset = String(parts[end-1])
    scene = replace(basename(parts[end]), r"_(processed|bundle)\.h5" => "")

    img_w, img_h = get_img_size(dataset, scene)

    global K_gt, pts2D_1, pts2D_2, pts2D_3, R1, t1, R2, t2, R3, t3, nsamples, N = load_data(data_path, if_NDC, img_w, img_h)
end
# ------------------------------------------------------------------------------------------

finmean(v) = begin
    w = filter(isfinite, v)
    isempty(w) ? NaN : mean(w)
end


# ======== Miminal Relaxations
csv_file = args["out-path"]

# Define column names and types
df_empty = DataFrame(
    sum_mpe  = Float64[], 
    mpe_fx   = Float64[], mpe_fy   = Float64[], mpe_cx   = Float64[], mpe_cy   = Float64[],
    mpe_s    = Float64[], e_rot    = Float64[], e_t      = Float64[], reproj   = Float64[],
    fx_gt = Float64[], fy_gt = Float64[], cx_gt = Float64[], cy_gt = Float64[], s_gt = Float64[],
    num_nonPD_best = Int[], num_no_bestV = Int[],
    fx_best = Float64[], fy_best = Float64[], cx_best = Float64[], cy_best = Float64[], s_best = Float64[],
)

# Save it to CSV (no rows, just headers)
CSV.write(csv_file, df_empty)

Random.seed!(args["seed"])

num_nonPD_best = 0
num_no_bestV = 0

for i in 1:num_evals
    println("\n============================================================")
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] >>> Eval: $i / $num_evals"


    # ============================================= Sample a new scene
    if data_path == ""
        # ==== if sample a new K, refresh all relevant vars
        if args["if-sampleK"]
            @info "Sampling K for $img_w x $img_h image"
            global K_gt = sample_K(img_w, img_h)
            @info "K = /n", K_gt
        else
            global K_gt = transpose([[330, 10, 300] [0, 310, 250] [0, 0, 1]])
        end
        # Hate this but no choice, it's fucking julia's rule
        global fx_gt, fy_gt, cx_gt, cy_gt, s_gt = K_gt[1,1], K_gt[2,2], K_gt[1,3], K_gt[2,3], K_gt[1,2]
        
        # Refresh errors
        mpe_fx, mpe_fy, mpe_cx, mpe_cy, mpe_s = Inf, Inf, Inf, Inf, Inf
        e_rot, e_t, reproj_err = Inf, Inf, Inf
        # ==== if sample a new K, refresh all relevant vars

        if args["if-scale-img-coords"]
            global N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)
            Kndc = N * K_gt
            C = Kndc * Kndc'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
            global p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(eqs, x0, Kndc, rot_range, trl_range, npoints, algo, false, randn_stddev, num_points, img_w, img_h; coord_space=:ndc, pixel_centres=false)
        else
            C = K_gt * K_gt'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
            global p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(eqs, x0, K_gt, rot_range, trl_range, npoints, algo, false, randn_stddev, num_points, img_w, img_h)
        end
    else        
        # Hate this but no choice, it's fucking julia's rule
        global fx_gt, fy_gt, cx_gt, cy_gt, s_gt = K_gt[1,1], K_gt[2,2], K_gt[1,3], K_gt[2,3], K_gt[1,2]

        if args["if-scale-img-coords"]
            Kndc = N * K_gt
            C = Kndc * Kndc'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
        else
            C = K_gt * K_gt'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
        end

        sample_indices = sample(1:nsamples, npoints, replace=false)

        p1 = pts2D_1[:, sample_indices]'
        p2 = pts2D_2[:, sample_indices]'
        p3 = pts2D_3[:, sample_indices]'

        global F12, F13, F23 = compute_fundamentals(p1, p2, p3, algo, npoints; verbose=false)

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
    end
    # ============================================= Sample a new scene

    
    
    
    # ============================================= Run solver
    # ------------- BnB params
    
    # === My tuned hyper-params
    # dx = [0.2, 0.01, 0.01, 0.2, 0.01]
    # xl = x0 .- dx; xu = x0 .+ dx
    # w = xu .- xl; wmax = maximum(w)
    # errDist = 1e-3 * wmax
    # startGap = 0.20 * wmax
    # gap = 0.02 * wmax
    
    # === Orignial
    # ---- Original: kruppa_prior_box
    xl, xu, x0_prior = kruppa_prior_box(
        img_w, img_h,
        if_NDC=args["if-scale-img-coords"], N=N,
        fx_rng=(500.0, 15000.0),
        fy_rng=(500.0, 15000.0),
        cx_rng=(100.0, 6000.0),
        cy_rng=(100.0, 4000.0),
        s_rng=(-200.0, 200.0)
    )
    println("Kruppa prior box:")
    println("xl = ", xl)
    println("xu = ", xu)
    println("x0_prior = ", x0_prior)
    
    # # ---- Alternative: guess_K_prior
    # dx = [5.0, 0.01, 0.1, 5.0, 0.15]
    # dx = [0.3, 0.3, 0.3, 0.3, 0.3]
    # xl, xu, x0_prior = guess_K_prior(dx, img_w, img_h; f_factor=1.2, skew=0.0)
    # println("Kruppa prior box:")
    # println("xl = ", xl)
    # println("xu = ", xu)
    # println("x0_prior = ", x0_prior)
    
    errDist = 1e-2
    startGap = Inf
    gap = 0.25
    minInMaxOut = [1, 2]
    # ------------- BnB params

    Fs_all = [Matrix(F12), Matrix(F13), Matrix(F23)]
    allData = Sample[]
    for F in Fs_all
        push!(allData, Sample(randn(5, 60), F))
    end
    numMeasur = length(allData)

    scaleLU = hcat(xl, xu)
    allBounds = reshape(copy(scaleLU), 5, 2, 1)
    iter = 1; brkIdx = 1
    numInliner = Int[]; optiInliersAll = [numMeasur]
    bestV = Float64[]; maxNumInliear = -1
    allNodes = Vector{Vector{Sample}}(undef, 1)
    allNodes[1] = allData

    t_start = time()
    while size(allBounds,3) > 0 && iter < 1000
        B1, B2, mV = breakBounds(allBounds, brkIdx)
        curData = allNodes[brkIdx]

        if (maxNumInliear == numMeasur) || (maxNumInliear == maximum(optiInliersAll))
            break
        end

        flag1, data1, opti1 = processNode(B1, curData, maxNumInliear, errDist, mV;
            startGap=startGap, minInMaxOut=(minInMaxOut[1], minInMaxOut[2]))
        flag2, data2, opti2 = processNode(B2, curData, maxNumInliear, errDist, mV;
            startGap=startGap, minInMaxOut=(minInMaxOut[1], minInMaxOut[2]))

        if flag1
            allBounds = _append_slice(allBounds, B1)
            push!(allNodes, data1)
            num_1, vF_1 = findPessimisticInliers(B1, [s.Fn for s in data1], errDist; maxiter=args["maxiter"], tol=args["tol"], refine_algo=args["refine-algo"])
            push!(optiInliersAll, opti1)
            if maxNumInliear < num_1
                bestV = vF_1; maxNumInliear = num_1
            end
        end
        if flag2
            allBounds = _append_slice(allBounds, B2)
            push!(allNodes, data2)
            num_2, vF_2 = findPessimisticInliers(B2, [s.Fn for s in data2], errDist; maxiter=args["maxiter"], tol=args["tol"], refine_algo=args["refine-algo"])
            push!(optiInliersAll, opti2)
            if maxNumInliear < num_2
                bestV = vF_2; maxNumInliear = num_2
            end
        end

        allBounds = _remove_slice(allBounds, brkIdx)
        deleteat!(allNodes, brkIdx)
        deleteat!(optiInliersAll, brkIdx)
        brkIdx = isempty(optiInliersAll) ? 1 : argmax(optiInliersAll)
        iter += 1
    end

    elapsed = time() - t_start
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] >>> Elapsed time : $elapsed seconds"
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] >>> Best num inliers : $maxNumInliear / $numMeasur"
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] >>> Best solution : ", bestV
    # ============================================= Run solver

    
    # ---- Error computations ----
    mpe_fx = NaN; mpe_fy = NaN; mpe_cx = NaN; mpe_cy = NaN; mpe_s = NaN
    e_rot  = NaN; e_t = NaN; reproj_err = NaN; sum_mpe = NaN
    fx_best = NaN; fy_best = NaN; cx_best = NaN; cy_best = NaN; s_best = NaN

    if length(bestV) > 0
        diac = [[bestV[1], bestV[2], bestV[3]] [bestV[2], bestV[4], bestV[5]] [bestV[3], bestV[5], 1]]
        iac = Symmetric(inv(diac))
        if isposdef(iac)
            U = cholesky(iac).U
            K_est = inv(U')'
            if args["if-scale-img-coords"]
                K_est = inv(N) * K_est
            end

            # --- NEW: pull K_est entries
            fx_best = K_est[1, 1]
            fy_best = K_est[2, 2]
            cx_best = K_est[1, 3]
            cy_best = K_est[2, 3]
            s_best  = K_est[1, 2]

            result = evaluate_calibration(
                K_est,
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
            global num_nonPD_best += 1
            @warn "[ $(Dates.format(now(), "HH:MM:SS")) ] bestV leads to non-PD iac."
        end
    else
        global num_no_bestV += 1
        @warn "[ $(Dates.format(now(), "HH:MM:SS")) ] No bestV found for this eval."
    end

    row = DataFrame((
        sum_mpe = [sum_mpe],
        mpe_fx = [mpe_fx], mpe_fy = [mpe_fy], mpe_cx = [mpe_cx], mpe_cy = [mpe_cy], mpe_s = [mpe_s],
        e_rot = [e_rot], e_t = [e_t], reproj = [reproj_err],
        fx_gt = [fx_gt], fy_gt = [fy_gt], cx_gt = [cx_gt], cy_gt = [cy_gt], s_gt = [s_gt],
        num_nonPD_best = [num_nonPD_best], num_no_bestV = [num_no_bestV],
        fx_best = [fx_best], fy_best = [fy_best], cx_best = [cx_best], cy_best = [cy_best], s_best = [s_best],
    ))

    open(csv_file, "a") do io
        CSV.write(io, row, append=true)
    end
end
