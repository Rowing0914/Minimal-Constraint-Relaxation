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
        "--if-ours"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--in-path"
            arg_type = String
            default = "results/subsets/6pts-NDC-polyhedral/top5/ranked-top.csv"
        "--if-scale-img-coords"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--if-random-RT"
            help = "Use our solver if true, else use original"
            arg_type = Bool
            default = false
        "--seed"
            help = "Random seed for reproducibility"
            arg_type = Int
            default = 1
        "--out-dir"
            help = "Base output directory for saving solutions/parameters"
            arg_type = String
            default = "results/monoSols"
    end

    return parse_args(s)
end

# --- Parse args
args = parse_commandline()

if_ours = args["if-ours"]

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
    relaxations = [eqs]
end

include("../kruppa/lib/fundamental.jl")
include("../kruppa/toolbox/fund.jl")
include("../synthetic/lib/sample-scene.jl")
include("../synthetic/lib/synthetic-sample-scene.jl")


Random.seed!(args["seed"])

# relaxations = [relaxations[1]]

# ==== Setup output directory ===
solver_tag = if if_ours "ours" else "kruppa" end
scale_tag = args["if-scale-img-coords"] ? "scaled" : "unscaled"
out_base = joinpath(args["out-dir"], solver_tag * "-" * scale_tag)
mkpath(out_base)
# ==== Setup output directory ===

# =========== Synthetic data generation =============
K_gt = transpose([[330, 10, 300] [0, 310, 250] [0, 0, 1]])

if args["if-scale-img-coords"]
    global N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)
end

if args["if-random-RT"]
    Rs, Ts = random_rotation_translation()
else
    Ts = [[0; 0; 1;;], [1; 0; 0;;], [0; 1; 0;;]]
    Rs = [C2R([1, 1, 1]), C2R([1, 2, 3]), C2R([3, 1, 2])]
end

if args["if-scale-img-coords"]
    Kndc = N * K_gt
    C = Kndc * Kndc'
    x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
    global off_F12, off_F13, off_F23, off_e12, off_e13, off_e23 = build_F_e_triplet(Kndc, Rs, Ts)
else
    C = K_gt * K_gt'
    x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
    global off_F12, off_F13, off_F23, off_e12, off_e13, off_e23 = build_F_e_triplet(K_gt, Rs, Ts)
end

if if_ours
    global off_z0 = [
        # Epipoles
        off_e12[1:3]; off_e13[1:3]; off_e23[1:3];
        # F[1:3, 1:3, 1:3]
        (off_F12...); (off_F13...); (off_F23...); 
    ]
else
    global S1, U1, V1 = get_params(off_F12)
    global S2, U2, V2 = get_params(off_F13)
    global S3, U3, V3 = get_params(off_F23)
    global off_z0 = [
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
# =========== Synthetic data generation =============


for j in 1:length(relaxations)
    # Build tags from hyper-params
    if if_ours
        eqsid = string(df_in.eqs_parsed[j])
    else
        eqsid = "a"
    end
    _out_base = joinpath(out_base, eqsid)
    println("Saving to: ", _out_base)
    
    sampled_eqs = relaxations[j]
    
    F = System(sampled_eqs, parameters=parameterMatrix)
    J = jacobian(F, x0, off_z0)
    n = rank(J)
    @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Jacobian rank: $n"

    _vec = subs(sampled_eqs, vcat(unknownMatrix, parameterMatrix) => vcat(x0, off_z0))
    _norm = norm(_vec)
    println("Norm: $_norm")

    mono_all_sols = monodromy_solve(sampled_eqs, x0, off_z0; parameters = parameterMatrix, max_loops_no_progress = 2)
    # @info "[ $(Dates.format(now(), "HH:MM:SS")) ] MonoHC: $(length(solutions(mono_all_sols))) solutions"
    start_solutions = solutions(mono_all_sols)
    start_parameters = parameters(mono_all_sols)

    # === save solutions (FLEXIBLE; minimal change elsewhere) ===
    write_solutions(_out_base * "-sols.txt", start_solutions)
    write_parameters(_out_base * "-params.txt", start_parameters)
end
