using LinearAlgebra

function decomposeEssentialMatrix(E::AbstractMatrix{<:Real})
    U, _, V = svd(E)
    W = [0 -1 0; 1 0 0; 0 0 1]

    R1 = U * W * V'
    R2 = U * W' * V'

    if det(R1) < 0; R1 = -R1; end
    if det(R2) < 0; R2 = -R2; end

    R = Array{Float64}(undef, 3, 3, 2)
    R[:, :, 1] = R1
    R[:, :, 2] = R2
    u3 = vec(U[:, 3])
    return R, u3
end

function cameraMatrix(K, R, t)
    return K * hcat(R, t)
end

function triangulateMidPoint(p1s::Matrix, p2s::Matrix, P1::Matrix, P2::Matrix)
    n = size(p1s, 2)
    points3D = zeros(3, n)
    M1, M2 = P1[:, 1:3], P2[:, 1:3]
    c1, c2 = -M1 \ P1[:, 4], -M2 \ P2[:, 4]
    for i in 1:n
        u1, u2 = [p1s[1,i], p1s[2,i], 1.0], [p2s[1,i], p2s[2,i], 1.0]
        a1, a2 = M1 \ u1, M2 \ u2
        A, y = hcat(a1, -a2), c2 - c1
        α = (A' * A) \ (A' * y)
        p = (c1 + α[1]*a1 + c2 + α[2]*a2) / 2
        points3D[:, i] = p
    end
    return points3D
end

function chooseRealizableSolution(Rs::Array{Float64, 3}, Ts_raw::AbstractVector{<:Real},
                                   K1::AbstractMatrix{<:Real}, K2::AbstractMatrix{<:Real},
                                   p1_raw::AbstractMatrix{<:Real}, p2_raw::AbstractMatrix{<:Real})

    # Ensure Ts is 4×3 for four hypotheses (t, -t) × 2 rotations
    t = collect(Ts_raw) ./ norm(Ts_raw)
    Ts = vcat(t', -t', t', -t')  # 4×3

    # Expand Rs into 4 rotation matrices
    R1, R2 = Rs[:, :, 1], Rs[:, :, 2]
    Rs_expanded = Array{Float64}(undef, 3, 3, 4)
    Rs_expanded[:, :, 1] = R1
    Rs_expanded[:, :, 2] = R1
    Rs_expanded[:, :, 3] = R2
    Rs_expanded[:, :, 4] = R2

    # Extract x, y from N×3 homogeneous points
    p1 = Matrix(p1_raw[:, 1:2]')
    p2 = Matrix(p2_raw[:, 1:2]')

    n = size(p1, 2)
    cam1 = cameraMatrix(K1, I(3), zeros(3))

    minNeg, bestIdx, validFraction = Inf, 0, 0.0

    for i in 1:4
        R = Rs_expanded[:, :, i]
        t = Ts[i, :]
        cam2 = cameraMatrix(K2, R, t)
        X = triangulateMidPoint(p1, p2, cam1, cam2)
        X2 = R * X .+ t
        bothFront = (X[3, :] .> 0) .& (X2[3, :] .> 0)
        numNeg = sum(.!bothFront)

        if numNeg < minNeg
            minNeg = numNeg
            bestIdx = i
            validFraction = sum(bothFront) / n
        end
    end

    R_best = Rs_expanded[:, :, bestIdx]
    t_best = Ts[bestIdx, :] ./ norm(Ts[bestIdx, :])
    return R_best, t_best, validFraction
end

# === Script section ===
if abspath(PROGRAM_FILE) == @__FILE__
    println("Running test...")

    # Intrinsics
    K = [800.0 0 320.0; 0 800.0 240.0; 0 0 1]
    t_true = [1.0, 0.0, 0.0]
    R_true = I(3)

    # Generate 3D points
    X = [rand(3) .* [1,1,3] .+ [0,0,5] for _ in 1:20]
    X = hcat(X...)
    println("X size: ", size(X))  # 3×20

    # Project into two views
    P1 = cameraMatrix(K, I(3), zeros(3))
    P2 = cameraMatrix(K, R_true, t_true)
    p1_h = P1 * vcat(X, ones(1, size(X,2)))
    p2_h = P2 * vcat(X, ones(1, size(X,2)))
    println("p1_h size: ", size(p1_h))  # 3×20
    println("p2_h size: ", size(p2_h))  # 3×20

    p1 = (p1_h[1:2, :] ./ reshape(p1_h[3, :], 1, :))'
    p2 = (p2_h[1:2, :] ./ reshape(p2_h[3, :], 1, :))'
    println("p1 size (after division and transpose): ", size(p1))  # 20×2
    println("p2 size (after division and transpose): ", size(p2))  # 20×2

    # Convert to homogeneous 2D
    p1_homo = hcat(p1, ones(size(p1, 1)))
    p2_homo = hcat(p2, ones(size(p2, 1)))
    println("p1_homo size: ", size(p1_homo))  # 20×3
    println("p2_homo size: ", size(p2_homo))  # 20×3

    # E = [t]_x R
    t_x = [0 -t_true[3] t_true[2]; t_true[3] 0 -t_true[1]; -t_true[2] t_true[1] 0]
    E = t_x * R_true
    println("Essential matrix E size: ", size(E))  # 3×3

    # Decompose and choose best
    Rs, u3 = decomposeEssentialMatrix(E)
    println("Rs size: ", size(Rs))  # 3×3×2
    println("u3 size: ", size(u3))  # 3

    R_est, t_est, frac = chooseRealizableSolution(Rs, u3, K, K, p1_homo, p2_homo)

    println("Got 2 rotation candidates and translation direction u3 with norm = ", norm(u3))
    println("Best R:\n", R_est)
    println("Best t (unit norm): ", t_est)
    println("Fraction of points in front of both cameras: ", frac)
end
