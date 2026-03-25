function fund(P1, P2)
    # Build fundamental matrix from camera matrices
    # With 2 output parameters it also returns the epipole
    
    Q = P2[:, 1:3] / P1[:, 1:3]
    e2 = P2[:, 4] - Q * P1[:, 4]
    
    function skew(v)
        # Skew-symmetric matrix construction from a vector
        S = [0 -v[3] v[2];
             v[3] 0 -v[1];
            -v[2] v[1] 0]
        return S
    end

    F = skew(e2) * Q
    
    return F
end
