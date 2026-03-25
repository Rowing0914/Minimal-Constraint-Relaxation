module colmap_calib
# provides methods to perform autocalibration given a set of 5 point triplets.

using HomotopyContinuation
using LinearAlgebra
using Combinatorics
using Random
using MAT
using StatsBase

include("utils.jl");
include("rpac.jl");
include("geometry.jl");

E = Dict(
    Symbol("fxi") => Symbol("fxi"),
    Symbol("fyi") => Symbol("fyi"),
    Symbol("cx")  => Symbol("cx"),
    Symbol("cy")  => Symbol("cy"),
    Symbol("s")   => Symbol("zer0"),
)

graph_configs = [[0,1,2,3,4,5,6,7,8,10,11,12,13,14,15,16,17,18],[0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18],[0,1,2,3,5,6,7,8,9,10,11,12,13,14,15,16,17,18]]

# ------------------------------------------------------------------------------------------
# 0. Constants + Functions
zer0 = ComplexF64(0)
one  = ComplexF64(1)

# ------------------------------------------------------------------------------------------
# 1. Encode a substitution for intrinsic parameters
params = sort(collect(values(E)))
remove!(params, Symbol("one"))
remove!(params, Symbol("zer0"))
nparams = length(params)
# n_points depends on the n_params
npoints = nparams <= 1 ? (4) : (nparams <= 4 ? 5 : 6)

@polyvar cx cy fxi fyi s a[2:npoints] b[1:npoints] c[1:npoints] x[1:2,1:npoints] y[1:2,1:npoints] z[1:2,1:npoints]

# ------------------------------------------------------------------------------------------
# 3. Build polynomial system of equations
parameterMatrix = [
    # 1st image coordinates
    (x[1:2,1:npoints]...);
    # 2nd image coordinates
    (y[1:2,1:npoints]...);
    # 3rd image coordinates
    (z[1:2,1:npoints]...);
]
unknownMatrix = vcat(
    # Intrinsic parameters
    map(x -> eval(x), params),
    # 1st view projective depths
    (a[1:npoints-1]...), 
    # 2nd view projective depths
    (b[1:npoints]...), 
    # 3rd view projective depths
    (c[1:npoints]...) 
)

xPointsSymbolic = transpose([x[1,1:npoints] x[2,1:npoints] repeat([1], npoints)])
yPointsSymbolic = transpose([y[1,1:npoints] y[2,1:npoints] repeat([1], npoints)])
zPointsSymbolic = transpose([z[1,1:npoints] z[2,1:npoints] repeat([1], npoints)])

efx = eval(E[Symbol("fxi")])
efy = eval(E[Symbol("fyi")])
ecx = eval(E[Symbol("cx")])
ecy = eval(E[Symbol("cy")])
es  = eval(E[Symbol("s")])
diac = [[efx, -efx * es, -ecx * efx + ecy * efx * es] [-efx * es, es^2 * efx + efy, ecx*efx*es - ecy*efx*es^2 - ecy*efy] [-ecx*efx + ecy*efx*es, ecx*efx*es - ecy*efx*es^2 - ecy*efy, ecx^2*efx + ecy^2*efx*es^2 - 2*ecx*ecy*efx*es + ecy^2*efy + 1]]

function nsq(x)
    return transpose(x) * diac * x
end

eqsXY = [nsq((i>1 ? a[i-1] : 1) * xPointsSymbolic[:,i] - a[j-1] * xPointsSymbolic[:,j]) - nsq(b[i] * yPointsSymbolic[:,i] - b[j] * yPointsSymbolic[:,j]) for (i,j) in subsets(npoints,2)]
eqsXZ = [nsq((i>1 ? a[i-1] : 1) * xPointsSymbolic[:,i] - a[j-1] * xPointsSymbolic[:,j]) - nsq(c[i] * zPointsSymbolic[:,i] - c[j] * zPointsSymbolic[:,j]) for (i,j) in subsets(npoints,2)]
eqs   = vcat(eqsXY, eqsXZ)
eqs  = eqs[[c + 1 for c in graph_configs[1]]]

start_solutions = read_solutions("/Users/andreadalcin/Documents/GitHub/Relative-Pose-AutoCalibration-1/solver/v2/solutions.txt")
start_parameters = read_parameters("/Users/andreadalcin/Documents/GitHub/Relative-Pose-AutoCalibration-1/solver/v2/parameters.txt")
F = System(eqs, parameters = parameterMatrix)

# target_parameters is a list of [x1 y1 x2 y2 ...]
function calibrate(params, scale_f=1)
    # Track homotopy using pre-computed solutions with monodromy
    # target_parameters = vcat(xPoints[1:2,:][:], yPoints[1:2,:][:], zPoints[1:2,:][:])
    target_parameters = [elem / scale_f for elem in params]
    sols = solve(F, start_solutions; start_parameters, target_parameters, show_progress = false)
    
    # Filter real solutions that are valid (only positive values in the solution)
    real_sols = real_solutions(sols)
    real_sols = filter(sol -> all([e > 0 for e in sol]), real_sols)

    # Convert solutions into intrinsic parameters
    Ks = []
    for sol in real_sols
        fx = (1.0 / sqrt(sol[3])) * scale_f    # qfxi = 1.0 / fx.^2
        fy = (1.0 / sqrt(sol[4])) * scale_f    # qfyi = 1.0 / fy.^2
        cx = sol[1] * scale_f
        cy = sol[2] * scale_f
        append!(Ks, [fx, fy, cx, cy])
    end

    return Ks
end

function ransac(samples, scale_f=2048.0)
    # samples: 6 x n array

    # ------------------------------------------------------------------------------------------
    # RANSAC loop
    global nsamples = size(samples)[2]
    global ransac_maximum_iters = 100;
    global overall_error = 1e12;
    global overall_sol = [];

    for i in 1:ransac_maximum_iters
        # Get a random minimal sample set
        indices = sample(1:nsamples, npoints, replace=false)
        indices = [260, 163, 178, 334, 166]
        mss = samples[:, indices]
        xPoints, yPoints, zPoints = mss[1:2,:], mss[3:4,:], mss[5:6,:]
        println(indices)
        
        # Track homotopy using pre-computed solutions with monodromy
        target_parameters = vcat(xPoints[1:2,:][:], yPoints[1:2,:][:], zPoints[1:2,:][:])
        target_parameters = [elem / scale_f for elem in target_parameters]   # normalize image coordinates for numerical stability
        sols = solve(F, start_solutions; start_parameters, target_parameters, show_progress = false)
        real_sols = real_solutions(sols)

        # Get best solution among those computed using homotopy continuation
        best_error = 1e12;
        best_sol = [];

        # ------------------------------------------------------------------------------------------
        count = 0;
        for sol in real_sols
            # TODO: skew can be negative, adapt when testing without known skew.
            if all([s > 0 for s in sol])
                count = count + 1;

                # Calibration
                local cx = sol[1] * scale_f
                local cy = sol[2] * scale_f
                local fx = (1.0 / sqrt(sol[3])) * scale_f    # qfxi = 1.0 / fx.^2
                local fy = (1.0 / sqrt(sol[4])) * scale_f    # qfyi = 1.0 / fy.^2
                local K_est = transpose([[fx, 0, cx] [0, fy, cy] [0, 0, 1]])

                # Reconstruction
                local depths = sol[(nparams+1):end]
                local xDepths = vcat(1.0, depths[1:npoints-1])
                local yDepths = depths[npoints:2*npoints-1]
                local zDepths = depths[2*npoints:end]

                local xPointsWorld = inv(K_est) * vcat(xPoints, [1 1 1 1 1]) .* reshape(xDepths, (1, size(xDepths)...))
                local yPointsWorld = inv(K_est) * vcat(yPoints, [1 1 1 1 1]) .* reshape(yDepths, (1, size(yDepths)...))
                local zPointsWorld = inv(K_est) * vcat(zPoints, [1 1 1 1 1]) .* reshape(zDepths, (1, size(zDepths)...))

                Rxy, Txy, Rxz, Txz = WorldPoints2Rt(xPointsWorld, yPointsWorld, zPointsWorld)
                
                # Errors
                # R_err_xy, T_err_xy = AngError(R_t0[1], hcat(Rxy, Txy))
                # R_err_xz, T_err_xz = AngError(R_t0[2], hcat(Rxz, Txz))
                # println("Rt error: ", R_err_xy, ", ", T_err_xy, ", ", R_err_xz, ", ", T_err_xz)

                # Get errors for K
                P_cal = [K_est * hcat(I, [0, 0, 0]), K_est * hcat(Rxy, Txy), K_est * hcat(Rxz, Txz)]        # K, R, t
                reproj_err = ReprError(P_cal, samples)
                println("Reproj: ", reproj_err)

                if reproj_err < best_error
                    best_error = reproj_err
                    best_sol = sol
                end
            end
        end

        if length(best_sol) > 0
            println(best_error)
        end

        if best_error < overall_error
            global overall_error = best_error
            global overall_sol = best_sol

            println("New best norm: ", overall_error)
            println("[fx]:", (1.0 / sqrt(overall_sol[3])) * scale_f)
            println("[fy]:", (1.0 / sqrt(overall_sol[4])) * scale_f)
            println("[cx]: ", overall_sol[1] * scale_f)
            println("[cy]: ", overall_sol[2] * scale_f)
        end
    end
end

end