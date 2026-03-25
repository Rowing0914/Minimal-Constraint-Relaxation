using HomotopyContinuation
using LinearAlgebra
using CSV
using DataFrames
using Polynomials
using Logging, Dates
using ImageProjectiveGeometry
using ArgParse
using Statistics


function parse_commandline()
    s = ArgParseSettings()

    @add_arg_table s begin
        "--stddev"
            help = "Standard deviation of Gaussian noise to add"
            arg_type = Float64
            required = true
        "--num-evals"
            help = "Number of synthetic scenes to generate"
            arg_type = Int
            required = true
        "--seed"
            help = "Number of synthetic scenes to generate"
            arg_type = Int
            default = 2025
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
        "--if-canonical-tripletFs-online"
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

randn_stddev = args["stddev"]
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

# Scene params
rot_range = π / 4
trl_range = 0.5
trl_min_norm = 0.1
num_points = 1000

# Camera params
img_w = 640
img_h = 480
K_gt = transpose([[330, 10, 300] [0, 310, 250] [0, 0, 1]])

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
include("../synthetic/lib/synthetic-sample-scene.jl")

Random.seed!(args["seed"])

if args["if-scale-img-coords"]
    global N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)
end
fx_gt, fy_gt, cx_gt, cy_gt, s_gt = K_gt[1,1], K_gt[2,2], K_gt[1,3], K_gt[2,3], K_gt[1,2]

if if_fguvs
    x0 = [fx_gt, fy_gt, cx_gt, cy_gt, s_gt]
else
    C = K_gt * K_gt'
    x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
end

if args["if-paramHC-wh-monoHC"]
    Rs, Ts = random_rotation_translation()
    if args["if-scale-img-coords"]
        Kndc = N * K_gt
        global off_F12, off_F13, off_F23, off_e12, off_e13, off_e23 = build_F_e_triplet(Kndc, Rs, Ts)
    else
        global off_F12, off_F13, off_F23, off_e12, off_e13, off_e23 = build_F_e_triplet(K_gt, Rs, Ts)
    end
end

function generate_synthetic_batch(num_evals, algo, npoints, if_ours, sampled_eqs, parameterMatrix, unknownMatrix, x0)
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
    if args["if-paramHC-wh-monoHC"]
        global off_z0 = [
            # Epipoles
            off_e12[1:3]; off_e13[1:3]; off_e23[1:3];
            # F[1:3, 1:3, 1:3]
            (off_F12...); (off_F13...); (off_F23...); 
        ]
        mono_all_sols = monodromy_solve(sampled_eqs, x0, off_z0; parameters = parameterMatrix, max_loops_no_progress = 2)
        # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] MonoHC: $(length(solutions(mono_all_sols))) solutions"
        start_solutions = solutions(mono_all_sols)
        start_parameters = parameters(mono_all_sols)
    end
    
    for j in 1:num_evals
    
        if args["if-sampleK"]  # if sample a new K, refresh all relevant vars
            @info "Sampling K for $img_w x $img_h image"
            K_gt = sample_K(img_w, img_h)
            @info "K = \n", K_gt
        else
            K_gt = transpose([[330, 10, 300] [0, 310, 250] [0, 0, 1]])
        end
        # Hate this but no choice, it's fucking julia's rule
        fx_gt, fy_gt, cx_gt, cy_gt, s_gt = K_gt[1,1], K_gt[2,2], K_gt[1,3], K_gt[2,3], K_gt[1,2]
        
        if args["if-scale-img-coords"]
            Kndc = N * K_gt
            C = Kndc * Kndc'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
            
            if args["if-canonical-tripletFs-online"]
                Rs, Ts = random_rotation_translation()
                F12, F13, F23, e12, e13, e23 = build_F_e_triplet(Kndc, Rs, Ts)
                p1, p2, p3 = false, false, false  # unused
                R1, R2, R3 = Rs[1], Rs[2], Rs[3]
                t1, t2, t3 = Ts[1], Ts[2], Ts[3]
                z0 = [
                    # Epipoles
                    e12[1:3]; e13[1:3]; e23[1:3];
                    # F[1:3, 1:3, 1:3]
                    (F12...); (F13...); (F23...); 
                ]
            else
                p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(sampled_eqs, x0, Kndc, rot_range, trl_range, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h; coord_space=:ndc, pixel_centres=false)
            end
        else
            C = K_gt * K_gt'
            global x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]

            if args["if-canonical-tripletFs-online"]
                Rs, Ts = random_rotation_translation()
                F12, F13, F23, e12, e13, e23 = build_F_e_triplet(K_gt, Rs, Ts)
                p1, p2, p3 = false, false, false  # unused
                R1, R2, R3 = Rs[1], Rs[2], Rs[3]
                t1, t2, t3 = Ts[1], Ts[2], Ts[3]
                z0 = [
                    # Epipoles
                    e12[1:3]; e13[1:3]; e23[1:3];
                    # F[1:3, 1:3, 1:3]
                    (F12...); (F13...); (F23...); 
                ]
            else
                p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(sampled_eqs, x0, K_gt, rot_range, trl_range, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h)
            end
        end

        # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Synthetic data generated."
    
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
        
                if args["if-canonical-tripletFs-online"]
                    e_rot = -1.0
                    e_t = -1.0
                    reproj_err = -1.0
                else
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
                end
                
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

    result = generate_synthetic_batch(num_evals, algo, npoints, if_ours, sampled_eqs, parameterMatrix, unknownMatrix, x0)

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
