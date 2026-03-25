function fund_seven_pts(x1, x2, if_return_all = false)
    # Ref: https://imkaywu.github.io/blog/2017/06/fundamental-matrix/
    # x1: 3x7 2d points
    # x2: 3x7 2d points
    # return: 3x3 fundamental matrix F

    if size(x1)[2] != 7 || size(x2)[2] != 7
        println("Wrong size of input points.")
        return
    end
    
    A = zeros(9, 7)
    A[1,:] = x2[1, :] .* x1[1, :]
    A[2,:] = x2[1, :] .* x1[2, :]
    A[3,:] = x2[1, :]
    A[4,:] = x2[2, :] .* x1[1, :]
    A[5,:] = x2[2, :] .* x1[2, :]
    A[6,:] = x2[2, :]
    A[7,:] = x1[1, :]
    A[8,:] = x1[2, :]
    A[9,:] = ones(7,1)
    A = transpose(A)
    
    amatrix_svd = svd(A; full = true)
    fvec1 = amatrix_svd.V[:, 8]
    fvec2 = amatrix_svd.V[:, 9]
    
    Fmat = [zeros(3, 3) for _ in 1:2]
    Fmat[1] = hcat(fvec1[1:3], fvec1[4:6], fvec1[7:9])
    Fmat[2] = hcat(fvec2[1:3], fvec2[4:6], fvec2[7:9])
    
    # Precompute determinants made from columns of F{1}, F{2}
    D = zeros(2, 2, 2)
    for i1 = 1:2
        for i2 = 1:2
            for i3 = 1:2
                Dtmp = zeros(3, 3)
                Dtmp[:, 1] = Fmat[i1][:, 1]
                Dtmp[:, 2] = Fmat[i2][:, 2]
                Dtmp[:, 3] = Fmat[i3][:, 3]
                D[i1, i2, i3] = det(Dtmp)
            end
        end
    end

    # Solve the cubic equation for a
    coefficients = [-D[2, 1, 1] + D[1, 2, 2] + D[1, 1, 1] + D[2, 2, 1] + D[2, 1, 2] - D[1, 2, 1] - D[1, 1, 2] - D[2, 2, 2],
                    D[1, 1, 2] - 2 * D[1, 2, 2] - 2 * D[2, 1, 2] + D[2, 1, 1] - 2 * D[2, 2, 1] + D[1, 2, 1] + 3 * D[2, 2, 2],
                    D[2, 2, 1] + D[1, 2, 2] + D[2, 1, 2] - 3 * D[2, 2, 2],
                    D[2, 2, 2]]
    
    a = reverse(roots(Polynomial(reverse(coefficients))))
    a = filter(x -> isapprox(imag(x), 0, atol=10 * eps()), a)
    a = [real(x) for x in a]

    Fs = []
    for i = 1:length(a)
        Fi = a[i] * Fmat[1] + (1 - a[i]) * Fmat[2]
        if signs_OK(Fi,x1,x2)
            push!(Fs, Fi)
        end
    end

    if length(Fs) > 0
        if if_return_all
            return Fs
        else
            return Fs[1]
        end
    end
    
    return nothing
end

function signs_OK(F, x1, x2)
    mat_svd = svd(transpose(F), full = true)
    e1 = mat_svd.V[:,3]
    l1 = vgg_contreps(e1) * x1
    s = sum((F * x2) .* l1, dims=1)
    s = reinterpret(Float64, s)
    return all(x -> x > 0, s) || all(x -> x < 0, s)
end

function vgg_contreps(X)
    if prod(size(X)) == 3  # Get [X]_×
        Y = [0 X[3] -X[2];
             -X[3] 0 X[1];
             X[2] -X[1] 0]
    elseif all(size(X) == (1, 2))
        Y = [0 1; -1 0] * X'
    elseif all(size(X) == (2, 1))
        Y = X' * [0 1; -1 0]
    elseif all(size(X) == (3, 3))  # Get X from [X]_×
        Y = [X[2, 3], X[3, 1], X[1, 2]]
    elseif all(size(X) == (4, 4))  # Pluecker matrix dual
        Y = [0 X[3, 4] X[4, 2] X[2, 3];
             X[4, 3] 0 X[1, 4] X[3, 1];
             X[2, 4] X[4, 1] 0 X[1, 2];
             X[3, 2] X[1, 3] X[2, 1] 0]
    else
        error("Wrong matrix size.")
    end
    return Y'
end

function xx(v::AbstractVector{T}) where T
    @assert length(v) == 3 "Input must be a 3-element vector"
    return [
        0     -v[3]   v[2];
        v[3]   0     -v[1];
       -v[2]  v[1]    0
    ]
end

if abspath(PROGRAM_FILE) == @__FILE__
    using LinearAlgebra
    using ImageProjectiveGeometry
    using Polynomials
    include("../../solver/lib/synthetic.jl");
    Random.seed!(1)

    # ======= Prep: 7-pts Est =======
    rot_range = π / 4
    trl_range = 0.5
    num_points = 1000
    img_w = 640
    img_h = 480
    npoints = 7    

    K_gt = transpose([[330, 10, 300] [0, 310, 250] [0, 0, 1]])
    p1, p2, p3, R2, t2, R3, t3 = generate_synthetic(K_gt, rot_range, trl_range)
    
    K_inv = inv(K_gt)
    R1 = I
    t1 = [0, 0, 0]
    F1 = K_inv' * inv(R2)' * xx(t2-t1) * inv(R1) * K_inv
    F2 = K_inv' * inv(R3)' * xx(t3-t1) * inv(R1) * K_inv
    F3 = K_inv' * inv(R3)' * xx(t3-t2) * inv(R2) * K_inv

    display(F1)
    display(F2)
    display(F3)

    hp1 = copy(hcat(p1, repeat([1], size(p1)[1]))')
    hp2 = copy(hcat(p2, repeat([1], size(p2)[1]))')
    hp3 = copy(hcat(p3, repeat([1], size(p3)[1]))')

    hp1 = hp1[:,1:npoints]
    hp2 = hp2[:,1:npoints]
    hp3 = hp3[:,1:npoints]

    # ======= 7-pts Est =======
    xs = [hp1[:,1:npoints], hp1[:,1:npoints], hp1[:,1:npoints]]
    (x1, Tx1) = normalise2dpts(xs[1])
    (x2, Tx2) = normalise2dpts(xs[2])
    (x3, Tx3) = normalise2dpts(xs[3])

    F12 = fund_seven_pts(x1, x2)
    F13 = fund_seven_pts(x1, x3)
    F23 = fund_seven_pts(x2, x3)
end