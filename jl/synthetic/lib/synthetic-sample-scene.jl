using LinearAlgebra
using Random
using Combinatorics

# ================== Complex scene sampling: Consistent F from R, t (the one we've been using in M2)
function C2R(mat::Vector{T}) where T
    # Ref: https://en.wikipedia.org/wiki/Cayley_transform
    a, b, c = mat
    ret = [[a^2 - b^2 - c^2 + 1, 2*a*b + 2*c, 2*a*c - 2*b] [2*a*b - 2*c, -a^2 + b^2 - c^2 + 1, 2*b*c + 2*a] [2*a*c + 2*b, 2*b*c - 2*a, -a^2 - b^2 + c^2 + 1]]
    return transpose(Matrix(ret))
end

function c2R(c::Vector{T}) where T
    norm_factor = 1 / (1 + c[1]^2 + c[2]^2 + c[3]^2)
    return norm_factor * C2R(c)
end

function subsets(n, k)
    return collect(combinations(1:n, k))
end

function xx(v::AbstractVector{T}) where {T}
    z = zero(T)
    @inbounds [
        z     -v[3]   v[2];
        v[3]   z     -v[1];
       -v[2]   v[1]   z
    ]
end
xx(M::AbstractMatrix) = xx(vec(M))   # minimal adapter

function build_F_e_triplet(K, Rs, Ts)
    K_inv = inv(K)
    _sets = subsets(3, 2)

    F1 = transpose(K_inv) * transpose(inv(Rs[_sets[1][2]])) * xx(Ts[_sets[1][2]] - Ts[_sets[1][1]]) * inv(Rs[_sets[1][1]]) * K_inv
    F2 = transpose(K_inv) * transpose(inv(Rs[_sets[2][2]])) * xx(Ts[_sets[2][2]] - Ts[_sets[2][1]]) * inv(Rs[_sets[2][1]]) * K_inv
    F3 = transpose(K_inv) * transpose(inv(Rs[_sets[3][2]])) * xx(Ts[_sets[3][2]] - Ts[_sets[3][1]]) * inv(Rs[_sets[3][1]]) * K_inv

    e1 = nullspace(transpose(F1))
    e2 = nullspace(transpose(F2))
    e3 = nullspace(transpose(F3))

    # normalise epipoles (projective scale)
    e1 = e1 / e1[3]
    e2 = e2 / e2[3]
    e3 = e3 / e3[3]

    # scale to unit norms (your original scaling)
    F1 = F1 / norm(F1, 2)
    F2 = F2 / norm(F2, 2)
    F3 = F3 / norm(F3, 2)
    e1 = e1 / norm(e1, 2)
    e2 = e2 / norm(e2, 2)
    e3 = e3 / norm(e3, 2)

    return F1, F2, F3, e1, e2, e3
end

function random_rotation_translation()
    # make a vector of 3 rotation matrices
    Rs = [c2R([1, 1, 1]), (c2R(randn(3)) for _ in 1:2)...]
    # make a vector of 3 translation vectors
    Ts = [[0, 0, 1], (rand(ComplexF64, 3) for _ in 1:2)...]
    return Rs, Ts
end


# ---------------------------------------------------------
# Example usage / quick test
# ---------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    using Random
    Random.seed!(1)

    K_gt = transpose([[330, 10, 300] [0, 310, 250] [0, 0, 1]])
    C = K_gt * K_gt'

    Rs, Ts = random_rotation_translation()
    println(Rs)
    println(Ts)
    F12, F13, F23, e12, e13, e23 = build_F_e_triplet(K_gt, Rs, Ts)
    println("if F is complex?: ", (eltype(F12) <: Complex) && any(abs.(imag.(F12)) .> 1e-12))
end