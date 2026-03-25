function random_essential_matrix()
    # Generate a random 3x3 matrix
    E = rand(3, 3)
    
    # Enforce the constraints for an essential matrix:
    # 1. It must be a rotation matrix (det(E) = 1).
    # 2. It should have one singular value equal to 1 and the other two singular values equal.
    U, S, V = svd(E)
    
    # Enforce determinant constraint
    det_UV = det(U) * det(V)
    U = U * diagm([1.0, 1.0, det_UV])
    V = V * diagm([1.0, 1.0, det_UV])
    
    # Enforce equal singular values
    S = diagm([1.0, 1.0, 0.0])
    
    # Recompose the essential matrix
    E = U * S * V'
    
    return E
end

function random_fundamental_matrix(K)
    E = random_essential_matrix()
    print(E)
    return inv(K)' * E * inv(K)
end