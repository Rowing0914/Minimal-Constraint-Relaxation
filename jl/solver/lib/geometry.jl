using Flux, Statistics

function triangulation3D(Pcam, image_points)
    # Triangulation of N 3d points from their image projections
    # in M > 1 images. The triangulation is initially computed by the DLT algorithm.
    #
    # Input arguments:
    # Pcam         - M-cell of projection 3x4-matrices
    # image_points - 2MxN-matrix with the image points in each image OR
    #                3MxN-matrix with the image points in each image with
    #                homogeneous coord
    # Output arguments:
    # space_points - 4xN-array containing the 3d estimated positions (in
    #                homogeneous coordinates) of the image points.

    M = length(Pcam)  # number of images
    if M < 2
        return
    end

    N = size(image_points, 2)  # number of points

    case_size = size(image_points, 1)
    if case_size == 2 * M
        # euclidean coord
    elseif case_size == 3 * M
        # homogeneous coord
        aux = reshape(image_points, 3, N * M)
        aux = aux[1:2, :] ./ broadcast(/, aux[3, :], [2, 1])
        image_points = reshape(aux, 2 * M, N)
    else
        return
    end

    space_points = zeros(4, N)
    for n = 1:N
        corresp_n = image_points[:, n]

        # DLT solution
        ls_matrix = zeros(2 * M, 4)  # linear system matrix
        for i = 1:M
            point = corresp_n[2 * (i - 1) + 1:2 * (i - 1) + 2]
            ls_matrix[2 * (i - 1) + 1:2 * (i - 1) + 2, :] =
                [0 -1 point[2]; 1 0 -point[1]] * Pcam[i]
        end
        _, _, V = svd(ls_matrix)
        PointX = V[:, 4]
        space_points[:, n] = PointX
    end

    return space_points
end

function ReprError(ProjM, Corresp)
    # Computes the reprojection error of N points for M perspective cameras.
    # The error is computed by projecting the space points onto the M images
    # using their projective matrices and computing the RMS of the distances
    # from the reprojected point to the original image point.
    #
    # Input arguments:
    # ProjM      - 1xM-cell of 3x4 projection matrices.
    # Corresp    - 2MxN matrix with the image points in each image or
    #              3MxN matrix if homogeneous coordinates are used.
    #
    # Output arguments:
    # error      - reprojection error

    # computing dimensions
    N = size(Corresp, 2)
    M = length(ProjM)

    # compute 3D triangulation
    Points3D_est = triangulation3D(ProjM, Corresp)  # 4xN

    # convert to affine coordinates and adapt Corresp matrix
    if size(Corresp, 1) == 3 * M
        # Corresp = reshape(Corresp, 3, N * M)
        # Corresp = Corresp_est[1:2, :] ./ Corresp_est[3:3, :]
        @assert false
    else
        Corresp = reshape(Corresp, 2, N * M)  # 2MxN -> 2x(NM)
    end

    # reproject points
    P = vcat(ProjM...)  # 3Mx4
    Corresp_est = reshape(P * Points3D_est, 3, M * N)  # 3Mx4 * 4xN -> 3MxN -> 3x(MN)
    Corresp_est = Corresp_est[1:2, :] ./ Corresp_est[3:3, :]  # Dehomogenise: 2x(MN)
    
    # compute RMS of distances
    # error = sqrt(mean(sum((Corresp_est - Corresp).^2, dims=1)))
    error = Flux.huber_loss(Corresp_est, Corresp)
    return error
end

function ReprErrorMSE(ProjM, Corresp)
    # Computes the reprojection error of N points for M perspective cameras.
    # The error is computed by projecting the space points onto the M images
    # using their projective matrices and computing the RMS of the distances
    # from the reprojected point to the original image point.
    #
    # Input arguments:
    # ProjM      - 1xM-cell of 3x4 projection matrices.
    # Corresp    - 2MxN matrix with the image points in each image or
    #              3MxN matrix if homogeneous coordinates are used.
    #
    # Output arguments:
    # error      - reprojection error

    # computing dimensions
    N = size(Corresp, 2)
    M = length(ProjM)

    # compute 3D triangulation
    Points3D_est = triangulation3D(ProjM, Corresp)

    # convert to affine coordinates and adapt Corresp matrix
    if size(Corresp, 1) == 3 * M
        # Corresp = reshape(Corresp, 3, N * M)
        # Corresp = Corresp_est[1:2, :] ./ Corresp_est[3:3, :]
        @assert false
    else
        Corresp = reshape(Corresp, 2, N * M)
    end

    # reproject points
    P = vcat(ProjM...)
    Corresp_est = reshape(P * Points3D_est, 3, M * N)
    Corresp_est = Corresp_est[1:2, :] ./ Corresp_est[3:3, :]

    # compute RMS of distances
    error = sqrt(mean(sum((Corresp_est - Corresp).^2, dims=1)))
    # error = Flux.huber_loss(Corresp_est, Corresp)

    return error
end


function AngError(R_t_true, R_t_est)
    # Computation of rotation and translation errors.
    R_true = R_t_true[:, 1:3]
    t_true = R_t_true[:, 4]
    R_est = R_t_est[:, 1:3]
    t_est = R_t_est[:, 4]

    # Determine angle difference between rotations
    v = max(-1.0, min(1.0, (tr(R_true' * R_est) - 1) / 2))
    rot_err = abs(180 * acos(v) / π)

    # Determine angle difference between translations
    v = max(-1.0, min(1.0, dot(t_est / norm(t_est), t_true / norm(t_true))))
    t_err = abs(180 * acos(v) / π)

    return rot_err, t_err
end