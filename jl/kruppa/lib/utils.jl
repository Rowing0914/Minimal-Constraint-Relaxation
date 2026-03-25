function get_params(F)
    Fsvd = svd(F)
    U = Fsvd.U
    S = Fsvd.S
    Vt = Fsvd.Vt
    return S[1:2], U, Vt'
end

function closest_positive_semidefinite(X)
    # Step 1: Replace X with the closest symmetric matrix Y
    Y = 0.5 * (X + X')

    # Step 2: Take an eigendecomposition Y = QDQ'
    res = svd(Y)
    Q = res.U
    D = res.S .* I(3)

    # Step 3: Form the diagonal matrix D+ = max(D, 0) element-wise
    D_plus = max.(D, 0)

    # Step 4: The closest symmetric positive semidefinite matrix Z = Q * D+ * Q'
    Z = Q * D_plus * Q'

    return Z
end