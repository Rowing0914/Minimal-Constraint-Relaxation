# === CLI Argument Parsing ===
if length(ARGS) < 2
    println("Usage: julia my_program.jl <stddev> <num_evals> [algo]")
    exit(1)
end

# Parse arguments
algo = length(ARGS) >= 1 ? ARGS[1] : "6-points"
if_ours = length(ARGS) >= 2 ? lowercase(ARGS[2]) == "true" : false

# Determine number of points based on algo
if algo == "6-points"
    npoints = 6
elseif algo == "7-points"
    npoints = 7
elseif algo == "8-points"
    npoints = 8
else
    println("Unsupported algorithm: $algo. Use '6-points', '7-points', or '8-points'.")
    exit(1)
end

using HomotopyContinuation
using LinearAlgebra
using CSV
using DataFrames
using Polynomials
using Logging, Dates
using ImageProjectiveGeometry

include("../solver/lib/synthetic.jl");
include("../solver/lib/utils.jl");
include("../solver/lib/geometry.jl");
include("../solver/lib/rpac.jl");
include("../SZHT/SZHT.jl");
include("../kruppa/toolbox/pose.jl")

# Scene params
rot_range = π / 4
trl_range = 0.5
trl_min_norm = 0.1
num_points = 1000
randn_stddev = 0.0

# Camera params
img_w = 640
img_h = 480
K_gt = transpose([[325, 5, 305] [0, 315, 245] [0, 0, 1]])

# #######################################################
include("../kruppa/lib/random.jl")
include("../kruppa/lib/utils.jl")
if if_ours
    include("../kruppa/lib/kruppa-ours.jl")
    # eqs = eqs[[5, 17, 28, 36, 37]]
    # eqs = eqs[[6, 20, 21, 36, 40]]
    eqs = eqs[[6, 22, 29, 43, 45]]  # best for sigma=0.0
else
    include("../kruppa/lib/kruppa.jl")
end
include("../kruppa/lib/fundamental.jl")
include("../kruppa/toolbox/fund.jl")
include("../synthetic/lib/sample-scene.jl")

Random.seed!(10)

C = K_gt * K_gt'
x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]


p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(eqs, x0, K_gt, rot_range, trl_range, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h)
@info "[ $(Dates.format(now(), "HH:MM:SS")) ] Synthetic data generated."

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

println(z0)

# === validation
@info "[ $(Dates.format(now(), "HH:MM:SS")) ] Running solver..."
F = System(eqs, parameters=parameterMatrix)
J = jacobian(F, x0, z0)
n = rank(J)
@info "[ $(Dates.format(now(), "HH:MM:SS")) ] Jacobian rank: $n"

_vec = subs(eqs, vcat(unknownMatrix, parameterMatrix) => vcat(x0, z0))
_norm = norm(_vec)
println("Substituted System: $_vec")
println("Norm: $_norm")
# === validation

# === monoHC
mono_all_sols = monodromy_solve(eqs, x0, z0; parameters = parameterMatrix, max_loops_no_progress = 2)
@info "[ $(Dates.format(now(), "HH:MM:SS")) ] MonoHC: $(length(solutions(mono_all_sols))) solutions"
# === monoHC

# === onlineHC using monoHC solutions as start
target_parameters = z0
start_solutions = solutions(mono_all_sols)
start_parameters = parameters(mono_all_sols)
all_sols = solve(F, start_solutions; start_parameters, target_parameters, show_progress = true)
real_sols = real_solutions(all_sols)
@info "[ $(Dates.format(now(), "HH:MM:SS")) ] Online HC: $(length(all_sols)) complex roots, $(length(real_sols)) real roots"
# === onlineHC using monoHC solutions as start

# === onlineHC (polyhedral) w/o start solutions
F0 = fix_parameters(F, z0)
all_sols = solve(F0)
real_sols = real_solutions(all_sols)
println(real_sols)
@info "[ $(Dates.format(now(), "HH:MM:SS")) ] Online HC: $(length(all_sols)) complex roots, $(length(real_sols)) real roots"
# === onlineHC (polyhedral)

# === save solutions
mkpath(dirname("kruppa/offline-HC/ours-6-22-29-43-45/$(npoints)-pts-solutions.txt"))
write_solutions("kruppa/offline-HC/ours-6-22-29-43-45/$(npoints)-pts-solutions.txt", solutions(all_sols))
write_parameters("kruppa/offline-HC/ours-6-22-29-43-45/$(npoints)-pts-parameters.txt", z0)

if length(solutions(mono_all_sols)) > 0
    if if_ours
        # write_solutions("kruppa/monodromy/ours/$(npoints)-pts-solutions.txt", solutions(mono_all_sols))
        # write_parameters("kruppa/monodromy/ours/$(npoints)-pts-parameters.txt", parameters(mono_all_sols))

        mkpath(dirname("kruppa/monodromy/ours-6-22-29-43-45-diff-v2/$(npoints)-pts-solutions.txt"))
        write_solutions("kruppa/monodromy/ours-6-22-29-43-45-diff-v2/$(npoints)-pts-solutions.txt", solutions(mono_all_sols))
        write_parameters("kruppa/monodromy/ours-6-22-29-43-45-diff-v2/$(npoints)-pts-parameters.txt", parameters(mono_all_sols))
    else
        write_solutions("kruppa/monodromy/org/$(npoints)-pts-solutions.txt", solutions(mono_all_sols))
        write_parameters("kruppa/monodromy/org/$(npoints)-pts-parameters.txt", parameters(mono_all_sols))
    end
end
