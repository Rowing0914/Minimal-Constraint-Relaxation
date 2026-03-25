# solver described here: https://www.robots.ox.ac.uk/~vgg/publications/2000/Schaffalitzky00/schaffalitzky00.pdf
using Random, LinearAlgebra
using ImageProjectiveGeometry: normalise2dpts  # use library version

function skew(p::Vector{Float64}) # skew symmetric matrix from an image point
    [0 -p[3] p[2]; p[3] 0 -p[1]; -p[2] p[1] 0]
end

function hyp(p::Vector{Float64}) # "hypercamera" matrix from a world point
    [p[1] p[2] p[3] p[4] 0 0 0 0 0 0 0 0;
     0 0 0 0 p[1] p[2] p[3] p[4] 0 0 0 0;
     0 0 0 0 0 0 0 0 p[1] p[2] p[3] p[4]]
end

function hyp(p::Matrix{Float64})
    [p[1] p[2] p[3] p[4] 0 0 0 0 0 0 0 0;
     0 0 0 0 p[1] p[2] p[3] p[4] 0 0 0 0;
     0 0 0 0 0 0 0 0 p[1] p[2] p[3] p[4]]
end

# accept AbstractMatrix (handles Adjoint from transposes)
function nullvectors(k::Int, M::AbstractMatrix{<:Real})
    F = svd(Matrix{Float64}(M), full=true)
    n = size(F.V, 2)
    F.V[:, (n - k + 1):n]
end

function sixpoint_SZHT(xs::Vector{Matrix{Float64}})
    # input: a vector of 3x6 matrices
    # output: (Xs, Ps): (at most 3) sets of 6 world pts, (at most 3) sets of 3 cameras
    # note: solution is valid up to world homography
    # first five world points are columns of matrix E below
    E = hcat(I(4), ones(4));
    # step 0: extract camera pencils
    pencil_matrices = [vcat([skew(x[:,i]) * hyp(E[:,i]) for i=1:5]...) for x in xs];
    pencils = [nullvectors(2, pm) for pm in pencil_matrices];
    As = [reshape(pencil[:,1], 4, 3)' for pencil in pencils];
    Bs = [reshape(pencil[:,2], 4, 3)' for pencil in pencils];
    # step 1: write down 3x5 homogeneous system W * chi = 0
    Qs = [As[i]' * skew(xs[i][:, 6]) * Bs[i] - Bs[i]' * skew(xs[i][:, 6]) * As[i]  for i=1:3];
    W = vcat([[Q[1,2] Q[1,3] Q[2,3] Q[2,4] Q[3,4]] for Q in Qs]...);
    # step 2: extract nullspace of W.
    chi = nullvectors(2, W);
    # step 3: plug into cubic and solve
    lc_inverse = 1/(chi[1,1]*chi[2,1]*chi[4,1]-chi[2,1]*chi[3,1]*chi[4,1]-chi[1,1]*chi[2,1]*chi[5,1]+chi[1,1]*chi[3,1]*chi[5,1]-chi[1,1]*chi[4,1]*chi[5,1]+chi[2,1]*chi[4,1]*chi[5,1]);
    coeff_0 = lc_inverse * (chi[1,2]*chi[2,2]*chi[4,2]-chi[2,2]*chi[3,2]*chi[4,2]-chi[1,2]*chi[2,2]*chi[5,2]+chi[1,2]*chi[3,2]*chi[5,2]-chi[1,2]*chi[4,2]*chi[5,2]+chi[2,2]*chi[4,2]*chi[5,2]);
    coeff_1 = lc_inverse * (chi[4,1]*chi[1,2]*chi[2,2]-chi[5,1]*chi[1,2]*chi[2,2]+chi[5,1]*chi[1,2]*chi[3,2]-chi[4,1]*chi[2,2]*chi[3,2]+chi[2,1]*chi[1,2]*chi[4,2]-chi[5,1]*chi[1,2]*chi[4,2]+chi[1,1]*chi[2,2]*chi[4,2]-chi[3,1]*chi[2,2]*chi[4,2]+chi[5,1]*chi[2,2]*chi[4,2]-chi[2,1]*chi[3,2]*chi[4,2]-chi[2,1]*chi[1,2]*chi[5,2]+chi[3,1]*chi[1,2]*chi[5,2]-chi[4,1]*chi[1,2]*chi[5,2]-chi[1,1]*chi[2,2]*chi[5,2]+chi[4,1]*chi[2,2]*chi[5,2]+chi[1,1]*chi[3,2]*chi[5,2]-chi[1,1]*chi[4,2]*chi[5,2]+chi[2,1]*chi[4,2]*chi[5,2]);
    coeff_2 = lc_inverse * ((chi[2,1]*chi[4,1]*chi[1,2]-chi[2,1]*chi[5,1]*chi[1,2]+chi[3,1]*chi[5,1]*chi[1,2]-chi[4,1]*chi[5,1]*chi[1,2]+chi[1,1]*chi[4,1]*chi[2,2]-chi[3,1]*chi[4,1]*chi[2,2]-chi[1,1]*chi[5,1]*chi[2,2]+chi[4,1]*chi[5,1]*chi[2,2]-chi[2,1]*chi[4,1]*chi[3,2]+chi[1,1]*chi[5,1]*chi[3,2]+chi[1,1]*chi[2,1]*chi[4,2]-chi[2,1]*chi[3,1]*chi[4,2]-chi[1,1]*chi[5,1]*chi[4,2]+chi[2,1]*chi[5,1]*chi[4,2]-chi[1,1]*chi[2,1]*chi[5,2]+chi[1,1]*chi[3,1]*chi[5,2]-chi[1,1]*chi[4,1]*chi[5,2]+chi[2,1]*chi[4,1]*chi[5,2]));
    companion_matrix = [0 0 -coeff_0; 1 0 -coeff_1; 0 1 -coeff_2];
    # note: arbitrary tolerance for imaginary parts used below
    e_values = real.(filter(x -> abs(imag(x)) < 1e-6, eigvals(companion_matrix)));
    est_chis = [chi * [t; 1] for t in e_values];
    # step 4: recover world point with
    design_matrices = [
        [c[5]-c[4]         0           0 c[1]-c[2];
         c[5]-c[3]         0        c[1]         0;
         c[4]-c[3]      c[2]           0         0;
                 0 c[5]-c[2] c[1] - c[4]         0;
                 0      c[5]           0 c[1]-c[3];
                 0         0        c[4] c[2]-c[3]]
        for c in est_chis];
    recovered_X6s = [nullvectors(1, design_matrix) for design_matrix in design_matrices];
    # ... and the forgotten step 5... recover cameras
    cameras = [[reshape(nullvectors(1, vcat(pencil_matrices[i], skew(xs[i][:,6]) * hyp(rec))), 4, 3)' for i=1:3] for rec in recovered_X6s]
    # FIXED: use E we defined above (the previous literal was an invalid comprehension)
    worlds = [hcat(E, rec) for rec in recovered_X6s]
    (worlds, cameras)
end

function reproj(xs, X_est, cams_est)
    ps = [c * X_est for c in cams_est];
    ps_affine = [p[1:2,:] * inv(diagm(p[3,:])) for p in ps];
    xs_affine = [x[1:2,:] * inv(diagm(x[3,:])) for x in xs];
    norm(xs_affine - ps_affine)
end

function best_solution(xs, worlds, cameras)
    nsols = length(worlds);
    i_opt = findmin(i -> reproj(xs, worlds[i], cameras[i]), 1:nsols)[2];
    (worlds[i_opt], cameras[i_opt])
end

# =========================================================
# Appended utilities (triplet-from-2D + Jacobian sensitivity)
# =========================================================

# F from two cameras (||F||=1)
fundamental_from_cameras(P1::AbstractMatrix, P2::AbstractMatrix) = begin
    C1 = nullvectors(1, P1)[:, 1]           # P1 centre
    e2 = P2 * C1                            # epipole in view 2
    F = skew(vec(e2)) * Matrix(P2) * pinv(Matrix(P1))  # [e2]_x P2 pinv(P1)
    F ./ max(norm(F), eps())
end

# Accept p as 2×N or N×2; return 2×N
to_2xN(M::AbstractMatrix{<:Real}) = size(M,1) == 2 ? Matrix{Float64}(M) :
                                    size(M,2) == 2 ? Matrix{Float64}(M') :
                                    error("Each p must be 2×N or N×2; got $(size(M)).")

# Triplet F from 2D image coordinates; uses first 6 points
function Fs_from_points(p1::AbstractMatrix{<:Real},
                        p2::AbstractMatrix{<:Real},
                        p3::AbstractMatrix{<:Real})
    P1 = to_2xN(p1); P2 = to_2xN(p2); P3 = to_2xN(p3)
    @assert size(P1,2) ≥ 6 && size(P2,2) ≥ 6 && size(P3,2) ≥ 6 "Need ≥6 points/view."

    P1 = P1[:,1:6]; P2 = P2[:,1:6]; P3 = P3[:,1:6]
    hp1, hp2, hp3 = vcat(P1, ones(1,6)), vcat(P2, ones(1,6)), vcat(P3, ones(1,6))

    # Hartley-normalise each view
    (x1, Tx1) = normalise2dpts(hp1)
    (x2, Tx2) = normalise2dpts(hp2)
    (x3, Tx3) = normalise2dpts(hp3)
    xs_norm = [x1, x2, x3]

    worlds, cameras = sixpoint_SZHT(xs_norm)
    _, cams_best = best_solution(xs_norm, worlds, cameras)
    P1c, P2c, P3c = cams_best

    # Fs in normalised coords (scale fixed), then de-normalise
    F12n = fundamental_from_cameras(P1c, P2c)
    F13n = fundamental_from_cameras(P1c, P3c)
    F23n = fundamental_from_cameras(P2c, P3c)

    F12 = Tx2' * F12n * Tx1
    F13 = Tx3' * F13n * Tx1
    F23 = Tx3' * F23n * Tx2
    return F12, F13, F23
end

# wrappers mapping [p1,p2,p3] -> F**
F12_from_p(ps::Vector{<:AbstractMatrix}) = first(Fs_from_points(ps[1], ps[2], ps[3]))
F13_from_p(ps::Vector{<:AbstractMatrix}) = Fs_from_points(ps[1], ps[2], ps[3])[2]
F23_from_p(ps::Vector{<:AbstractMatrix}) = Fs_from_points(ps[1], ps[2], ps[3])[3]

# pack/unpack (x,y) for first 6 points of each view into/out of a 36-vector
function pack_xy_p(ps::Vector{<:AbstractMatrix})
    P1, P2, P3 = (to_2xN(ps[i])[:,1:6] for i in 1:3)
    v = Vector{Float64}(undef, 36)
    k = 1
    for P in (P1,P2,P3), j in 1:6
        v[k]   = P[1,j]
        v[k+1] = P[2,j]
        k += 2
    end
    v
end

function unpack_xy_p!(ps_template::Vector{<:AbstractMatrix}, v::Vector{Float64})
    Ps = [to_2xN(ps_template[i])[:,1:6] |> copy for i in 1:3]
    k = 1
    for i in 1:3, j in 1:6
        Ps[i][1,j] = v[k]
        Ps[i][2,j] = v[k+1]
        k += 2
    end
    Ps
end

# central-difference numerical Jacobian of vec(F) wrt 2D (x,y)
function jacobian_F_p(f_map::Function, ps::Vector{<:AbstractMatrix}; h::Float64=1e-6)
    f0 = vec(f_map(ps))
    m, n = length(f0), 36
    J = zeros(m, n)
    v = pack_xy_p(ps)
    for c in 1:n
        vp = copy(v); vm = copy(v)
        vp[c] += h; vm[c] -= h
        psp = unpack_xy_p!(ps, vp)
        psm = unpack_xy_p!(ps, vm)
        fp = vec(f_map(psp))
        fm = vec(f_map(psm))
        J[:,c] = (fp - fm) / (2h)
    end
    J
end

# sensitivity: returns (Fhat, per-entry stds (3×3), Σf (9×9))
function sensitivity_p(f_map::Function, ps::Vector{<:AbstractMatrix}; h::Float64=1e-6)
    J = jacobian_F_p(f_map, ps; h=h)  # 9×36
    Σf = J * transpose(J)             # 9x9
    stds = reshape(sqrt.(diag(Σf)), 3, 3)
    Fhat = f_map(ps)
    return Fhat, stds, Σf
end

# =========================================================
# Minimal example (runs only when this file is main)
# =========================================================
if abspath(PROGRAM_FILE) == @__FILE__
    Random.seed!(7)
    # build a tiny synthetic tri-view with >= 6 points
    N = 8
    X = [randn(3,N); ones(1,N)]  # 4×N
    Ps = [randn(3,4) for _ in 1:3]
    xs = [Ps[i] * X for i in 1:3]                 # 3×N homog
    dehomog_to_Nx2 = M -> hcat(M[1,:] ./ M[3,:], M[2,:] ./ M[3,:]) # N×2
    p1, p2, p3 = (dehomog_to_Nx2(xs[i]) for i in 1:3)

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
