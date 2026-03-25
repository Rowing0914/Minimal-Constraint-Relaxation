function generate_singularity(K, num_points)
    Ci = sample_points_on_unit_sphere(3)
    Ci = mapreduce(permutedims, vcat, Ci)

    # pygui(true)
    # fig = figure()
    # ax = fig.add_subplot(111, projection="3d")
    # ax.scatter(Ci[:,1], Ci[:,2], Ci[:,3])
    # ax.set_xlim([-1.5, 1.5])
    # ax.set_ylim([-1.5, 1.5])
    # ax.set_zlim([-1.5, 1.5])
    # ax.set_proj_type("ortho")
    # ax.axis("equal")
    # ax.set_xlabel("X")
    # ax.set_ylabel("Y")
    # ax.set_zlabel("Z")
    # # Define the 3D vector
    # for i in 1:size(Ci)[1]
    #     dir = normalize(-Ci[i,:])
    #     R = rotation_from_direction(dir)
    #     dir = R * [0, 0, 1]
    #     ax.quiver(Ci[i,1], Ci[i,2], Ci[i,3], dir[1], dir[2], dir[3])
    # end

    # # Create a scatter plot to visualize the 2D points
    # fig1 = figure()
    # ax1 = fig1.add_subplot(111)
    # ax1.scatter(p1[:,1], p1[:,2])
    # ax1.set_xlim([0, img_w])
    # ax1.set_ylim([0, img_h])
    # ax1.axis("equal")

    points3D = sample_points_within_unit_sphere(num_points)
    # points3D *= 0.5

    t1 = normalize(Ci[1,:])
    R1 = align(t1)
    t2 = normalize(Ci[2,:])
    R2 = align(t2)
    t3 = normalize(Ci[3,:])
    R3 = align(t3)

    points2D_1 = [perspective_proj(point, K_gt, R1, t1) for point in points3D]
    points2D_2 = [perspective_proj(point, K_gt, R2, t2) for point in points3D]
    points2D_3 = [perspective_proj(point, K_gt, R3, t3) for point in points3D]

    valid_indices = []
    for i in 1:num_points
        p1 = points2D_1[i]
        p2 = points2D_2[i]
        p3 = points2D_3[i]

        if all(p -> 0 <= p[1] <= img_w && 0 <= p[2] <= img_h, [p1, p2, p3])
            append!(valid_indices, i)
        end
    end

    p1 = points2D_1[valid_indices]
    p2 = points2D_2[valid_indices]
    p3 = points2D_3[valid_indices]

    if (length(valid_indices) > 0)
        p1 = mapreduce(permutedims, vcat, p1)
        p2 = mapreduce(permutedims, vcat, p2)
        p3 = mapreduce(permutedims, vcat, p3)
    end

    return p1, p2, p3, R2, t2, R3, t3
end


function sample_points_within_unit_sphere(num_points)
    points = []
    while length(points) < num_points
        x = 2 * rand() - 1  # Generate random x-coordinate in [-1, 1]
        y = 2 * rand() - 1  # Generate random y-coordinate in [-1, 1]
        z = 2 * rand() - 1  # Generate random z-coordinate in [-1, 1]
        
        # Check if the point is inside the unit sphere
        if x^2 + y^2 + z^2 <= 1
            push!(points, [x, y, z])
        end
    end
    return points
end

function sample_points_on_unit_sphere(num_points)
    points = []
    for _ in 1:num_points
        # Generate random spherical coordinates
        theta = 2π * rand()   # Azimuthal angle in [0, 2π]
        phi = acos(2rand() - 1)  # Polar angle in [0, π]
        
        # Convert spherical coordinates to Cartesian coordinates
        x = sin(phi) * cos(theta)
        y = sin(phi) * sin(theta)
        z = cos(phi)
        
        push!(points, [x, y, z])
    end
    return points
end


function rotation_from_direction(direction, up=[0, 1, 0])
    direction = normalize(direction)
    xaxis = cross(up, direction)
    xaxis /= norm(xaxis)
    yaxis = cross(direction, xaxis)
    yaxis /= norm(yaxis)
    return hcat(xaxis, yaxis, direction)
end

function perspective_proj(point3D, K, R, t)
    P = K * hcat(R, - R * t)
    point2D = P * vcat(point3D, [1])
    point2D = point2D / point2D[3]
    return point2D[1:2]
end

function rotation_matrix_look_at(direction, up=[0, 1, 0])
    forward = normalize(direction)
    
    right = cross(up, forward)
    right = normalize(right)
    
    new_up = cross(forward, right)
    new_up = normalize(new_up)

    R = zeros(Float64, 3, 3)
    R[:, 1] = right
    R[:, 2] = new_up
    R[:, 3] = -forward  # Negate forward to make it "look at" the point

    return R
end

function skew_matrix(vector)
    return [0.0 -vector[3] vector[2];
            vector[3] 0.0 -vector[1];
            -vector[2] vector[1] 0.0]
end

function align(b, a=[0, 0, -1])
    v = cross(b, a)
    s = norm(v)
    c = dot(b, a)
    R = I(3) + skew_matrix(v) + skew_matrix(v) * skew_matrix(v) * (1) / (1 + c)
    return R
end