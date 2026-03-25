using HomotopyContinuation
using LinearAlgebra
using Logging, Dates
using ImageProjectiveGeometry
using Statistics

include("../../solver/lib/synthetic.jl");
include("../../SZHT/SZHT.jl");

function generate(eqs, x0, K_gt, rot_range, trl_range, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h; 
    coord_space::Symbol=:pixel,       # :pixel for raw K; :ndc for precomposed get_NDC_mat
    pixel_centres::Bool=false,         # if coord_space=:ndc and get_NDC_mat was built with pixel_centres=true
    verbose::Bool=true
    )

    # Numerically robust right-nullspace existence check (rank-2 fundamental matrix)
    has_right_null = F -> begin
        s = svd(F).S
        # Treat as rank-2 if smallest singular value is tiny relative to largest.
        # Tune the threshold for your data scale if needed.
        s[end] ≤ 1e-10 * s[1]
    end

    success = false
    while !success
        num_samples = 0
        while num_samples < npoints
            global p1, p2, p3, R2, t2, R3, t3 = generate_synthetic(
                K_gt, rot_range, trl_range, num_points, img_w, img_h;
                coord_space=coord_space, pixel_centres=pixel_centres
            )
            num_samples = size(p1, 1)
        end
        if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Generating synthetic scene: num_samples = $num_samples"; end

        # Initial F and kernel check
        global F12, F13, F23 = compute_fundamentals(p1, p2, p3, algo, npoints; verbose=verbose)

        # --- minimal kernel check: resample if any F has empty nullspace(Fᵀ) or fails SVD rank-2 heuristic ---
        if F12 === nothing || F13 === nothing || F23 === nothing
            if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Missing fundamental matrix. Resampling ..."; end
            continue
        end
        if size(nullspace(transpose(F12)), 2) == 0 ||
           size(nullspace(transpose(F13)), 2) == 0 ||
           size(nullspace(transpose(F23)), 2) == 0 ||
           !(has_right_null(F12) && has_right_null(F13) && has_right_null(F23))
            if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Kernel empty (or numerically full-rank F). Resampling ..."; end
            continue
        end
        # ----------------------------------------------------------------------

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

        # Check polynomial constraints
        _norm = norm(subs(eqs, vcat(unknownMatrix, parameterMatrix) => vcat(x0, z0)))
        if _norm > 1e-5
            if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Constraint norm too large: $(_norm). Resampling ..."; end
            continue
        end

        # ---------------------------------------------------------
        # Add positional noise (consistent between pixel/NDC coords)
        # ---------------------------------------------------------
        if coord_space == :ndc
            # Scale σ_px → σ_ndc (pixel_centres=false convention)
            σx_ndc = (2 / (img_w - 1)) * randn_stddev
            σy_ndc = (2 / (img_h - 1)) * randn_stddev
            global p1 = p1 .+ hcat(σx_ndc .* randn(size(p1, 1)), σy_ndc .* randn(size(p1, 1)))
            global p2 = p2 .+ hcat(σx_ndc .* randn(size(p2, 1)), σy_ndc .* randn(size(p2, 1)))
            global p3 = p3 .+ hcat(σx_ndc .* randn(size(p3, 1)), σy_ndc .* randn(size(p3, 1)))
        else
            # Regular pixel-domain noise
            global p1 = p1 .+ randn_stddev .* randn(size(p1))
            global p2 = p2 .+ randn_stddev .* randn(size(p2))
            global p3 = p3 .+ randn_stddev .* randn(size(p3))
        end

        if randn_stddev > 0.0  # Recompute F, e, z0 if noise was added
            global F12, F13, F23 = compute_fundamentals(p1, p2, p3, algo, npoints)

            # --- minimal kernel check: resample if any F has empty nullspace(Fᵀ) or fails SVD rank-2 heuristic ---
            if F12 === nothing || F13 === nothing || F23 === nothing
                if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Missing fundamental matrix. Resampling ..."; end
                success = false
                continue
            end
            # --- minimal kernel check *after noise*: resample if any F has empty nullspace(Fᵀ) or fails SVD rank-2 ---
            if size(nullspace(transpose(F12)), 2) == 0 ||
               size(nullspace(transpose(F13)), 2) == 0 ||
               size(nullspace(transpose(F23)), 2) == 0 ||
               !(has_right_null(F12) && has_right_null(F13) && has_right_null(F23))
                if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Kernel empty after noise (or numerically full-rank F). Resampling ..."; end
                success = false
                continue  # retry from the top of the outer loop
            end
            # ----------------------------------------------------------------------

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
        end

        # If everything succeeds
        success = true
        if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Valid configuration generated."; end
    end

    return p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0
end


function compute_fundamentals(p1, p2, p3, algo::String, npoints::Int; verbose::Bool=true)
    # homogenise points
    hp1 = copy(hcat(p1, ones(size(p1, 1)))')
    hp2 = copy(hcat(p2, ones(size(p2, 1)))')
    hp3 = copy(hcat(p3, ones(size(p3, 1)))')

    hp1 = hp1[:, 1:npoints]
    hp2 = hp2[:, 1:npoints]
    hp3 = hp3[:, 1:npoints]

    local F12, F13, F23

    if algo == "6-points"
        xs = [hp1, hp2, hp3]
        (x1, Tx1) = normalise2dpts(xs[1])
        (x2, Tx2) = normalise2dpts(xs[2])
        (x3, Tx3) = normalise2dpts(xs[3])
        xs_norm = [x1, x2, x3]
        worlds, cameras = sixpoint_SZHT(xs_norm)
        _, cams_best = best_solution(xs_norm, worlds, cameras)

        F12 = fundfromcameras(copy(cams_best[1]), copy(cams_best[2]))
        F13 = fundfromcameras(copy(cams_best[1]), copy(cams_best[3]))
        F23 = fundfromcameras(copy(cams_best[2]), copy(cams_best[3]))

        F12 = F12 / norm(F12); F12 = Tx2' * F12 * Tx1
        F13 = F13 / norm(F13); F13 = Tx3' * F13 * Tx1
        F23 = F23 / norm(F23); F23 = Tx3' * F23 * Tx2

        if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Fundamental matrices computed using 6-point method."; end

    elseif algo == "7-points"
        xs = [hp1[:,1:npoints], hp2[:,1:npoints], hp3[:,1:npoints]]
        x1 = xs[1]
        x2 = xs[2]
        x3 = xs[3]
        
        # ==== Andrea didn't do this for unknown reasons
        # (x1, Tx1) = normalise2dpts(xs[1])
        # (x2, Tx2) = normalise2dpts(xs[2])
        # (x3, Tx3) = normalise2dpts(xs[3])

        F12 = fund_seven_pts(x1, x2)
        F13 = fund_seven_pts(x1, x3)
        F23 = fund_seven_pts(x2, x3)

        if F12 === nothing || F13 === nothing || F23 === nothing
            if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Skipping due to missing fundamental matrix."; end
            return (nothing, nothing, nothing)
        end

        # ==== Andrea didn't do this for unknown reasons
        # F12 = F12 / norm(F12); F12 = Tx2' * F12 * Tx1
        # F13 = F13 / norm(F13); F13 = Tx3' * F13 * Tx1
        # F23 = F23 / norm(F23); F23 = Tx3' * F23 * Tx2

        if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Fundamental matrices computed using 7-point method."; end

    elseif algo == "8-points"
        xs = [hp1[:,1:npoints], hp2[:,1:npoints], hp3[:,1:npoints]]

        x1 = xs[1]
        x2 = xs[2]
        x3 = xs[3]
        # ==== Andrea didn't do this for unknown reasons
        # (x1, Tx1) = normalise2dpts(xs[1])
        # (x2, Tx2) = normalise2dpts(xs[2])
        # (x3, Tx3) = normalise2dpts(xs[3])
        
        F12 = fundmatrix(x1, x2)
        F13 = fundmatrix(x1, x3)
        F23 = fundmatrix(x2, x3)

        # ==== Andrea didn't do this for unknown reasons
        # F12 = F12 / norm(F12); F12 = Tx2' * F12 * Tx1
        # F13 = F13 / norm(F13); F13 = Tx3' * F13 * Tx1
        # F23 = F23 / norm(F23); F23 = Tx3' * F23 * Tx2

        if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Fundamental matrices computed using 8-point method."; end

    else
        error("Unsupported algo: $algo")
    end

    if F12 === nothing || F13 === nothing || F23 === nothing
        if verbose; @info "[ $(Dates.format(now(), "HH:MM:SS")) ] Skipping due to missing fundamental matrix."; end
        return nothing
    end

    return (F12 = F12, F13 = F13, F23 = F23)
end

# Scene params
rot_range = π / 4
trl_range = 0.5
trl_min_norm = 0.1
num_points = 1000


using JLD2  # for test data file saving/loading
# ---------------------------------------------------------
# Example usage / quick test
# ---------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    img_w = 640
    img_h = 480

    # Simple camera intrinsics    
    fx_gt, fy_gt = 330.0, 310.0
    cx_gt, cy_gt = 300.0, 250.0
    s_gt = 10.0
    K_gt = transpose([[fx_gt, s_gt, cx_gt] [0.0, fy_gt, cy_gt] [0.0, 0.0, 1.0]])

    npoints = 6
    algo = "6-points"
    if_ours = true
    randn_stddev = 0.2

    # ==== Prep Kruppa equations ====
    if if_ours
        include("../../kruppa/lib/kruppa-ours.jl")
    else
        include("../../kruppa/lib/kruppa.jl")
    end
    eqs = eqs[[6, 22, 29, 43, 45]]
    C = K_gt * K_gt'
    x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]
    # ==== Prep Kruppa equations ====
    
    println("Running example generate() with algo = $algo ...")
    Random.seed!(2025)  # For reproducibility
    p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(eqs, x0, K_gt, rot_range, trl_range, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h)
    
    # @save "debug_scene.jld2" K_gt x0 p1 p2 p3 R2 t2 R3 t3 F12 F13 F23 e12 e13 e23 z0
    # println("Saved debug variables to debug_scene.jld2 ✅")

    println("=== Before scaling ===")
    println("p1 size: ", size(p1))
    println("p2 size: ", size(p2))
    println("p3 size: ", size(p3))

    # println("max: ", maximum(p1, dims=1), " min: ", minimum(p1, dims=1))
    # println("max: ", maximum(p2, dims=1), " min: ", minimum(p2, dims=1))
    # println("max: ", maximum(p3, dims=1), " min: ", minimum(p3, dims=1))
    # println("F12: ", F12); println("F13: ", F13); println("F23: ", F23);
    # println("e12: ", e12); println("e13: ", e13); println("e23: ", e23);

    # # # Scaled img coords
    # println("=== After scaling ===")
    # N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)
    # Kndc = N * K_gt
    # C = Kndc * Kndc'
    # x0 = [C[1, 1], C[1, 2], C[1, 3], C[2, 2], C[2, 3]]

    # Random.seed!(2025)  # For reproducibility
    # p1, p2, p3, R2, t2, R3, t3, F12, F13, F23, e12, e13, e23, z0 = generate(eqs, x0, Kndc, npoints, algo, if_ours, randn_stddev, num_points, img_w, img_h; coord_space=:ndc, pixel_centres=false)

    # println("max: ", maximum(p1, dims=1), " min: ", minimum(p1, dims=1))
    # println("max: ", maximum(p2, dims=1), " min: ", minimum(p2, dims=1))
    # println("max: ", maximum(p3, dims=1), " min: ", minimum(p3, dims=1))
    # println("F12: ", F12); println("F13: ", F13); println("F23: ", F23);
    # println("e12: ", e12); println("e13: ", e13); println("e23: ", e23);

    # ==== Sensitivity analysis of F12 ====
    include("../../SZHT/SZHT.jl");

    # Fs from 2D coords (uses first 6)
    F12, F13, F23 = Fs_from_points(p1, p2, p3)
    println("F12=\n", F12, "\nF13=\n", F13, "\nF23=\n", F23)

    # Jacobian-based sensitivity (2D inputs)
    for (name, fmap) in [("F12", F12_from_p), ("F13", F13_from_p), ("F23", F23_from_p)]
        Fhat, stds, Σf = sensitivity_p(fmap, [p1,p2,p3]; h=1e-6)
        println("\n=== $(name) sensitivity (2D inputs) ===")
        println("Fhat=\n", Fhat)
        println("√diag(Σ_f)=\n", stds)
        maxval, idx = findmax(abs.(stds))
        rc = Tuple(idx)
        println("Largest-noise entry: (row=$(rc[1]), col=$(rc[2]), std=$(stds[rc...]))")
    end
end
