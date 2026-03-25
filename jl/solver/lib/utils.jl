# function nsq(x)
#     transpose(x) * x
# end

function subsets(x, y)
    collect(combinations(1:x, y))
end

function rand_rot()
    tmp = rand(3, 3)
    S = tmp - transpose(tmp)
    return (Matrix{ComplexF64}(I, 3, 3) - S) * inv(Matrix{ComplexF64}(I, 3, 3) + S)
end

function rand_rot_float()
    tmp = rand(3, 3)
    S = tmp - transpose(tmp)
    return (Matrix{Float64}(I, 3, 3) - S) * inv(Matrix{Float64}(I, 3, 3) + S)
end

function normalizeDepths(solution)
    depths = solution[1:(size(solution)[1]-1)]
    depths = vcat(1 / depths[1] * depths, solution[size(solution)[1]])
end

function myshowall(io, x, limit=false)
    println(io, summary(x), ":")
    Base.print_matrix(IOContext(io, :limit => limit), x)
end

function remove!(a, item)
    deleteat!(a, findall(x -> x == item, a))
end

function split_vector(input_vector::Vector{T}, subvector_length::Int) where T
    if subvector_length <= 0
        throw(ArgumentError("subvector_length must be greater than 0"))
    end

    num_subvectors = div(length(input_vector), subvector_length)
    subvectors = Vector{Vector{T}}(undef, num_subvectors)

    for i in 1:num_subvectors
        start_idx = (i - 1) * subvector_length + 1
        end_idx = min(i * subvector_length, length(input_vector))
        subvectors[i] = input_vector[start_idx:end_idx]
    end

    return subvectors
end

function quaternion_to_rotation_matrix(q)
    w, x, y, z = q
    
    # Calculate common subexpressions
    w2 = w * w
    x2 = x * x
    y2 = y * y
    z2 = z * z
    xy = x * y
    xz = x * z
    yz = y * z
    wx = w * x
    wy = w * y
    wz = w * z
    
    # Calculate the elements of the rotation matrix
    r11 = 1.0 - 2.0 * (y2 + z2)
    r12 = 2.0 * (xy - wz)
    r13 = 2.0 * (xz + wy)
    
    r21 = 2.0 * (xy + wz)
    r22 = 1.0 - 2.0 * (x2 + z2)
    r23 = 2.0 * (yz - wx)
    
    r31 = 2.0 * (xz - wy)
    r32 = 2.0 * (yz + wx)
    r33 = 1.0 - 2.0 * (x2 + y2)
    
    # Construct and return the rotation matrix
    return [r11 r12 r13; r21 r22 r23; r31 r32 r33]
end