using HomotopyContinuation
using LinearAlgebra
using CSV
using DataFrames
using Polynomials
using Logging, Dates
using ImageProjectiveGeometry
using ArgParse
using Statistics
using LsqFit
using DynamicPolynomials: coefficient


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
        "--solver"
            help = "kruppa / single-best / ours"
            arg_type = String
            default = "kruppa"
        "--sol-verify-type"
            help = "gtnorm, repro"
            arg_type = String
            default = "gtnorm"
        "--if-fguvs"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--in-path"
            arg_type = String
            default = "results/subsets/6pts-NDC-polyhedral/top5/ranked-top.csv"
        "--out-path"
            arg_type = String
            default = "./results/test.csv"
        "--if-paramHC-wh-monoHC"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--dir-monoHC-sols"
            arg_type = String
            default = "results/monoSols"
        "--if-scale-img-coords"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--if-sampleK"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--seed"
            help = "Random seed for reproducibility"
            arg_type = Int
            default = 1
        
        # ==== Refinement params
        "--if-refine"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--if-refine-best-only"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--if-LM-refine-in-K-space"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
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
if_ours = args["solver"] != "kruppa"
if_fguvs = args["if-fguvs"]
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

# Scene params
rot_range = π / 4
trl_range = 0.5
trl_min_norm = 0.1
num_points = 1000

# Camera params
img_w = 640
img_h = 480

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
    if if_fguvs
        include("../kruppa/lib/kruppa-fguvs.jl")
    else
        include("../kruppa/lib/kruppa-ours.jl")
    end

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

include("../kruppa/refine.jl")   # assumes refine.jl is in the working dir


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
)

# Save it to CSV (no rows, just headers)
CSV.write(csv_file, df_empty)

Random.seed!(args["seed"])

if args["if-scale-img-coords"]
    global N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)
end

for i in 1:num_evals
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] >>> Eval: $i / $num_evals"


    # ============================================= Sample a new scene
    if args["solver"] == "kruppa"
        sampled_eqs = eqs
    else
        # Todo: does this sample the scene works for all other relaxations?
        sampled_eqs = relaxations[1]  # o/w use the first relaxation to sample the scene
    end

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
        Kndc = N * K_gt
        C = Kndc * Kndc'
        global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
        p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(sampled_eqs, x0, Kndc, rot_range, trl_range, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h; coord_space=:ndc, pixel_centres=false)
    else
        C = K_gt * K_gt'
        global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
        p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(sampled_eqs, x0, K_gt, rot_range, trl_range, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h)
    end

    if !if_ours
        global S1, U1, V1 = get_params(F12)
        global S2, U2, V2 = get_params(F13)
        global S3, U3, V3 = get_params(F23)
        global z0 = [
            # r[1:3]
            S1[1]; S2[1]; S3[1];
            # s[1:3]
            S1[2]; S2[2]; S3[2];
            # u[1:3, 1:3, 1:3]
            (U1...); (U2...); (U3...);
            # v[1:3, 1:3, 1:3]
            (V1...); (V2...); (V3...);
        ]
    end
    # ============================================= Sample a new scene
    
    
    

    # ============================================= Run solver
    num_realSols = NaN
    real_sols = []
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
            t_start = time()
            all_sols = solve(F, start_solutions; start_parameters, target_parameters, show_progress = true)
            t_end = time()
            @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Elapsed time: $(t_end - t_start) seconds"
        else
            F0 = fix_parameters(F,z0)
            t_start = time()
            all_sols = solve(F0)
            t_end = time()
            @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Elapsed time: $(t_end - t_start) seconds"
        end
        real_sols = real_solutions(all_sols)
        num_realSols = length(real_sols)

        # # === debug
        # num_realSols = 4
        # a = [199000.0, 78100.0, 300.0, 158600.0, 250.0]
        # real_sols = [a, a, a, a]
        # # === debug
    end
    # ============================================= Run solver


    # ============================================= Solution verification
    K_best = nothing
    if if_ours
        Eqs_full = eqs
    else
        Eqs_full = vcat(eq11, eq12, eq21, eq22, eq31, eq32)
    end
    if length(real_sols) > 0
        if args["if-scale-img-coords"]
            K_best, best_error, best_index = verify_solution(
                real_sols;
                scale_img_coords = true,
                N = N,
                mode=args["sol-verify-type"], K_gt=K_gt,
                F12 = F12, F13 = F13,
                p1 = p1, p2 = p2, p3 = p3,
                R2 = R2, t2 = t2,
                R3 = R3, t3 = t3,
                Eqs_full=Eqs_full, parameterMatrix=parameterMatrix, z0=z0
            )
        else
            K_best, best_error, best_index = verify_solution(
                real_sols;
                scale_img_coords = false,
                mode=args["sol-verify-type"], K_gt=K_gt,
                F12 = F12, F13 = F13,
                p1 = p1, p2 = p2, p3 = p3,
                R2 = R2, t2 = t2,
                R3 = R3, t3 = t3,
                Eqs_full=Eqs_full, parameterMatrix=parameterMatrix, z0=z0
            )
        end
    end
    # ============================================= Solution verification

    
    # ============================================= Local Refinement
    if args["if-refine"] && length(real_sols) > 0 && !(K_best === nothing)
        if args["if-LM-refine-in-K-space"]
            global residuals_eqs(x) = begin
                K_local = [[x[1], x[2], x[3]] [0, x[4], x[5]] [0, 0, 1]]
                if args["if-scale-img-coords"]
                    K_local = inv(N) * K_local
                end
                C = K_local * K_local'
                x_vec = [C[1,1], C[1,2], C[1,3], C[2,2], C[2,3]]
                vals = subs(Eqs_full, vcat(unknownMatrix, parameterMatrix) => vcat(collect(x_vec), z0))

                # Convert constant polynomials (incl. zero polys) -> Float64, and assert constancy
                return [v isa Number ? Float64(v) : begin
                    cs = coefficients(v)              # DynamicPolynomials.coefficients
                    if isempty(cs)
                        0.0                           # zero polynomial
                    elseif length(cs) == 1
                        Float64(cs[1])                # constant polynomial
                    else
                        error("Residual not constant after substitution.")
                    end
                end for v in vals]
            end
        else
            global residuals_eqs(x) = begin
                vals = subs(Eqs_full, vcat(unknownMatrix, parameterMatrix) => vcat(collect(x), z0))
                # Convert constant polynomials (incl. zero polys) -> Float64, and assert constancy
                return [v isa Number ? Float64(v) : begin
                    cs = coefficients(v)              # DynamicPolynomials.coefficients
                    if isempty(cs)
                        0.0                           # zero polynomial
                    elseif length(cs) == 1
                        Float64(cs[1])                # constant polynomial
                    else
                        error("Residual not constant after substitution.")
                    end
                end for v in vals]
            end
        end
        
        if args["if-refine-best-only"]
            #  Local Refinement w/h Best only -> not working well
            @info "LM Refinement (best only)..."

            if args["if-LM-refine-in-K-space"]
                x_init = [K_best[1,1], K_best[1,2], K_best[1,3], K_best[2,2], K_best[2,3]]  # fsugv
            else
                # Refine x = [C11, C12, C13, C22, C23] by LM on the full equations Eqs_full, fixing parameters at z0.
                # --- initial guess from the HC-best solution
                x_init = real.(Vector{Float64}(real_sols[best_index]))
            end

            # # --- Run our LM (finite-diff J inside; no autodiff/Duals)
            # x_hat, info = levenberg_marquardt(residuals_eqs, x_init; maxiter=10, λ0=1e-5)

            # --- LM Local Refinement ---
            p0 = x_init
            y0 = zeros(length(residuals_eqs(p0)))
            fit = LsqFit.lmfit(residuals_eqs, p0, y0; maxIter=args["maxiter"], x_tol=args["tol"], g_tol=args["tol"])
            x_hat = coef(fit)
            
            if args["if-LM-refine-in-K-space"]
                # intrinsic matrix
                K_best = [[x_hat[1], x_hat[2], x_hat[3]] [0, x_hat[4], x_hat[5]] [0, 0, 1]]
            else
                # --- Rebuild C from x_hat (C33 fixed to 1) and recover K via Cholesky
                # Safeguard: project to nearest SPD if noise makes C_hat not PD
                function nearest_spd(M::AbstractMatrix{<:Real})
                    S = (M + M') / 2
                    evals, evecs = eigen(S)
                    Λ = Diagonal(map(λ -> max(λ, 1e-12), evals))
                    return Symmetric(evecs * Λ * evecs')
                end

                diac = [[x_hat[1], x_hat[2], x_hat[3]] [x_hat[2], x_hat[4], x_hat[5]] [x_hat[3], x_hat[5], 1.0]]  # K K^T
                iac = Symmetric(inv(diac))
                if !isposdef(iac)
                    iac = nearest_spd(iac)
                end

                U = cholesky(iac).U
                K_best = inv(U')'
                
                # ==== Note: Scaling has been done when K_best found already!!
                # if args["if-scale-img-coords"]
                #     K_best = inv(N) * K_best
                # end
            end

            # @info "LM refinement: RMS(algebraic)=$(round(info.rms, sigdigits=6))"
            @info "LM refinement: Residuals=$(fit.resid)"
        else
            @info "LM Refinement (all candidates)..."
            candidates = []
            for j in 1:length(real_sols)
                if args["if-LM-refine-in-K-space"]
                    c = real_sols[j]
                    diac = [[c[1], c[2], c[3]] [c[2], c[4], c[5]] [c[3], c[5], 1.0]]  # K K^T
                    iac = Symmetric(inv(diac))
                    if isposdef(iac)
                        U = cholesky(iac).U
                        K_est = inv(U')'
                        if args["if-scale-img-coords"]
                            K_est = inv(N) * K_est
                        end
                    else
                        # @warn "Skipping candidate with non-PD IAC."
                        continue
                    end
                    x_init = [K_est[1,1], K_est[1,2], K_est[1,3], K_est[2,2], K_est[2,3]]  # fsugv
                else
                    x_init = real.(Vector{Float64}(real_sols[j]))
                end

                # --- LM Local Refinement ---
                p0 = x_init
                y0 = zeros(length(residuals_eqs(p0)))
                fit = LsqFit.lmfit(residuals_eqs, p0, y0; maxIter=args["maxiter"], x_tol=args["tol"], g_tol=args["tol"])
                x_hat = coef(fit)

                # Rebuild Omega from K (ie., x_hat) if needed
                if args["if-LM-refine-in-K-space"]
                    K_hat = [[x_hat[1], x_hat[2], x_hat[3]] [0, x_hat[4], x_hat[5]] [0, 0, 1]]
                    if args["if-scale-img-coords"]
                        K_hat = inv(N) * K_hat
                    end
                    omega = K_hat * K_hat'
                    x_hat = [omega[1,1], omega[1,2], omega[1,3], omega[2,2], omega[2,3]]
                end
                
                candidates = push!(candidates, x_hat)
                @info "[LM refinement] Candidate $j: Residuals=$(fit.resid)"
            end

            if args["if-scale-img-coords"]
                K_best, best_error, best_index = verify_solution(
                    candidates;
                    scale_img_coords = true,
                    N = N,
                    mode=args["sol-verify-type"], K_gt=K_gt,
                    F12 = F12, F13 = F13,
                    p1 = p1, p2 = p2, p3 = p3,
                    R2 = R2, t2 = t2,
                    R3 = R3, t3 = t3,
                    Eqs_full=Eqs_full, parameterMatrix=parameterMatrix, z0=z0
                )
            else
                K_best, best_error, best_index = verify_solution(
                    candidates;
                    scale_img_coords = false,
                    mode=args["sol-verify-type"], K_gt=K_gt,
                    F12 = F12, F13 = F13,
                    p1 = p1, p2 = p2, p3 = p3,
                    R2 = R2, t2 = t2,
                    R3 = R3, t3 = t3,
                    Eqs_full=Eqs_full, parameterMatrix=parameterMatrix, z0=z0
                )
            end
        end
    end
    # ============================================= Local Refinement


    # ============================================= Final Evaluation
    mpe_fx, mpe_fy, mpe_cx, mpe_cy, mpe_s = NaN, NaN, NaN, NaN, NaN
    e_rot, e_t, reproj_err, sum_mpe = NaN, NaN, NaN, NaN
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
    end
    
    # Create summary row (e.g., mean errors)
    row = DataFrame((
        num_realSols = [num_realSols], sum_mpe = [sum_mpe], 
        mpe_fx = [mpe_fx], mpe_fy = [mpe_fy], mpe_cx = [mpe_cx], mpe_cy = [mpe_cy],
        mpe_s = [mpe_s], e_rot = [e_rot], e_t = [e_t], reproj = [reproj_err],        
        fx_gt = [fx_gt], fy_gt = [fy_gt], cx_gt = [cx_gt], cy_gt = [cy_gt], s_gt = [s_gt],
    ))

    open(csv_file, "a") do io
        CSV.write(io, row, append=true)
    end
end
