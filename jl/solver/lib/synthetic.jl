using Random
using LinearAlgebra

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

function perspective_proj(point3D, K, R, t)
    P = K * hcat(R, t)
    point2D = P * vcat(point3D, [1])
    point2D = point2D / point2D[3]
    return point2D[1:2]
end

function sample_rotation(angle_range)
    rot_x_angle = rand(-angle_range:0.01:angle_range)
    rot_y_angle = rand(-angle_range:0.01:angle_range)
    rot_z_angle = rand(-angle_range:0.01:angle_range)

    rot_x = [1 0 0; 0 cos(rot_x_angle) -sin(rot_x_angle); 0 sin(rot_x_angle) cos(rot_x_angle)]
    rot_y = [cos(rot_y_angle) 0 sin(rot_y_angle); 0 1 0; -sin(rot_y_angle) 0 cos(rot_y_angle)]
    rot_z = [cos(rot_z_angle) -sin(rot_z_angle) 0; sin(rot_z_angle) cos(rot_z_angle) 0; 0 0 1]

    return rot_x * rot_y * rot_z
end

function sample_translation(trl_range)
    return ([rand(); rand(); rand()] .- 0.5) * trl_range;
end

function in_image_bounds(p; coord_space::Symbol=:pixel, W::Real=0, H::Real=0, pixel_centres::Bool=false, eps=1e-6)
    if coord_space == :pixel
        return 0.0 - eps <= p[1] <= W + eps && 0.0 - eps <= p[2] <= H + eps
    elseif coord_space == :ndc
        if pixel_centres
            # Centres map to ±(1 - 1/W, 1 - 1/H) when pixel_centres=true
            xu = 1 - 1/W
            yu = 1 - 1/H
            return -xu - eps <= p[1] <= xu + eps && -yu - eps <= p[2] <= yu + eps
        else
            return -1.0 - eps <= p[1] <= 1.0 + eps && -1.0 - eps <= p[2] <= 1.0 + eps
        end
    else
        error("coord_space must be :pixel or :ndc")
    end
end

function generate_synthetic(
    K, R_range, t_range, num_points, img_w, img_h;
    return_points3D::Bool=false,
    coord_space::Symbol=:pixel,       # :pixel for raw K; :ndc for precomposed get_NDC_mat
    pixel_centres::Bool=false         # if coord_space=:ndc and get_NDC_mat was built with pixel_centres=true
)
    # Sample points within unit sphere and shift in front of camera
    points3D = sample_points_within_unit_sphere(num_points)
    points3D = [point + [0; 0.0; 2.0] for point in points3D]

    # Sample R, t
    R1 = I(3); t1 = [0; 0; 0]
    R2 = sample_rotation(R_range); t2 = sample_translation(t_range)
    R3 = sample_rotation(R_range); t3 = sample_translation(t_range)

    # Project 3D points to 2D
    points2D_1 = [perspective_proj(point, K, R1, t1) for point in points3D]
    points2D_2 = [perspective_proj(point, K, R2, t2) for point in points3D]
    points2D_3 = [perspective_proj(point, K, R3, t3) for point in points3D]

    # Visibility gating in the correct coordinate space
    valid_indices = Int[]
    for i in 1:num_points
        p1 = points2D_1[i]; p2 = points2D_2[i]; p3 = points2D_3[i]
        if all(p -> in_image_bounds(p; coord_space=coord_space, W=img_w, H=img_h, pixel_centres=pixel_centres),
               (p1, p2, p3))
            push!(valid_indices, i)
        end
    end

    # Collect valid projections / 3D points
    p1 = points2D_1[valid_indices]
    p2 = points2D_2[valid_indices]
    p3 = points2D_3[valid_indices]
    P3D_valid = points3D[valid_indices]

    # Stack to N×2 arrays
    if !isempty(valid_indices)
        p1 = mapreduce(permutedims, vcat, p1)
        p2 = mapreduce(permutedims, vcat, p2)
        p3 = mapreduce(permutedims, vcat, p3)
    end

    return return_points3D ?
        (p1, p2, p3, R2, t2, R3, t3, P3D_valid) :
        (p1, p2, p3, R2, t2, R3, t3)
end



# ---------------------------------------------------------
# Min–max scaling
# ---------------------------------------------------------
"""
    scale_coords(points, W, H; a=-1.0f0, b=1.0f0)

Scale 2D pixel coordinates into [a,b] × [a,b] 
using the known image width W and height H.
"""
function scale_coords(points, W::Real, H::Real; a=-1.0f0, b=1.0f0)
    P = Float32.(points)
    x = P[:,1] ./ (W-1)   # normalise to [0,1]
    y = P[:,2] ./ (H-1)
    x_scaled = (b - a) .* x .+ a
    y_scaled = (b - a) .* y .+ a
    return hcat(x_scaled, y_scaled)
end

"""
    get_NDC_mat(K, W, H; pixel_centres=true, y_up=false)

Return a new intrinsic matrix that maps pixel coordinates
into Normalised Device Coordinates ([-1,1]×[-1,1]).

Arguments:
- W, H: image width and height (in pixels)
- pixel_centres: if true, treat pixels as centred at (x+0.5, y+0.5)
- y_up: if true, flip the vertical axis to Cartesian (+y up)
"""
function get_NDC_mat(W::Real, H::Real; pixel_centres::Bool=true, y_up::Bool=false)
    if pixel_centres
        # centres: (u+0.5,v+0.5) -> [-1,1]
        N = [ 2/W   0     (1/W - 1);
              0     2/H   (1/H - 1);
              0     0      1      ]
    else
        # edges/min–max: u∈[0,W-1], v∈[0,H-1] -> [-1,1]
        N = [ 2/(W-1)   0        -1;
              0         2/(H-1)  -1;
              0         0         1 ]
    end
    if y_up
        F = [1 0 0; 0 -1 0; 0 0 1]
        return F * N
    else
        return N
    end
end


"""
    sample_K(w, h; fov_deg_range=(40,90), rng=Random.GLOBAL_RNG)

Sample a physically meaningful intrinsic matrix K for an image of width `w` and height `h`.

- Horizontal FoV is drawn uniformly from `fov_deg_range` (default 40–90°).
- fx, fy are derived from FoV and image aspect ratio.
- Principal point is near the image centre, with small jitter (~±5%).
- Skew = 0.
"""
# function sample_K(
#     w::Int, h::Int;
#     fov_deg_range=(40.0,90.0),
#     skew_range_pixels=(-10.0, 10.0),
#     rng=Random.GLOBAL_RNG
# )
#     # Sample horizontal FoV
#     fov_h = rand(rng, fov_deg_range[1]:0.1:fov_deg_range[2])
#     fov_h_rad = deg2rad(fov_h)

#     # Compute fx and fy (square pixels assumed)
#     fx = w / (2 * tan(fov_h_rad / 2))
#     fy = fx

#     # Principal point near image centre
#     cx = w / 2 + rand(rng, -0.05:0.01:0.05) * w
#     cy = h / 2 + rand(rng, -0.05:0.01:0.05) * h

#     # Skew in PIXELS, in [-10, 10]
#     s = rand(rng) * (skew_range_pixels[2] - skew_range_pixels[1]) + skew_range_pixels[1]

#     # Construct K with non-zero skew
#     K = [fx  s   cx;
#          0.0 fy  cy;
#          0.0 0.0 1.0]

#     return K
# end

function sample_K(
    w::Int, h::Int;
    # fov_deg_range=(40.0,90.0),
    fov_deg_range=(70.0,90.0),
    rng=Random.GLOBAL_RNG
)
    # Sample horizontal FoV
    fov_h = rand(rng, fov_deg_range[1]:0.1:fov_deg_range[2])
    fov_h_rad = deg2rad(fov_h)

    # Compute fx and fy (square pixels assumed)
    fx = w / (2 * tan(fov_h_rad / 2))
    fy = fx

    # Principal point near image centre
    cx = w / 2 + rand(rng, -0.05:0.01:0.05) * w
    cy = h / 2 + rand(rng, -0.05:0.01:0.05) * h

    # Construct K with non-zero skew
    K = [fx  0.0   cx;
         0.0 fy  cy;
         0.0 0.0 1.0]

    return K
end


# ---------------------------------------------------------
# Example usage / quick test
# ---------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    Random.seed!(2025)  # For reproducibility

    # Scene params
    img_w = 640
    img_h = 480

    println("Sampling K for $img_w x $img_h image")
    K = sample_K(img_w, img_h)
    println("K = \n", K)

    rot_range = π / 4
    trl_range = 0.5
    trl_min_norm = 0.1
    num_points = 1000

    # Simple camera intrinsics
    fx_gt, fy_gt = 330.0, 310.0
    cx_gt, cy_gt = 300.0, 250.0
    s_gt = 10.0
    K_gt = transpose([[fx_gt, s_gt, cx_gt] [0.0, fy_gt, cy_gt] [0.0, 0.0, 1.0]])
    # ==== Prep Kruppa equations ====

    p1, p2, p3, R2, t2, R3, t3 = generate_synthetic(K_gt, rot_range, trl_range, num_points, img_w, img_h; coord_space=:pixel)
    Rs = [I(3), R2, R3]
    Ts = [[0; 0; 0], t2, t3]
    println(Rs)
    println(Ts)
    println(R2)
    println(t2)
    println(R3)
    println(t3)
    println(size(p1))
    println(size(p2))
    println(size(p3))

    println("=== Before scaling ===")
    println("p1 size: ", size(p1))
    println("p2 size: ", size(p2))
    println("p3 size: ", size(p3))

    println("max: ", maximum(p1, dims=1), " min: ", minimum(p1, dims=1))
    println("max: ", maximum(p2, dims=1), " min: ", minimum(p2, dims=1))
    println("max: ", maximum(p3, dims=1), " min: ", minimum(p3, dims=1))

    println("\n=== K to NDC ===")
    N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)
    Kndc = N * K_gt
    println("Original K:\n", K_gt)
    println("\nScaled K (NDC):\n", N * K_gt)
    println("\nRecovered K (NDC):\n", inv(N) * Kndc)
    p1, p2, p3, R2, t2, R3, t3 = generate_synthetic(Kndc, rot_range, trl_range, num_points, img_w, img_h; coord_space=:ndc, pixel_centres=false)

    println("=== After scaling ===")
    println("max: ", maximum(p1, dims=1), " min: ", minimum(p1, dims=1))
    println("max: ", maximum(p2, dims=1), " min: ", minimum(p2, dims=1))
    println("max: ", maximum(p3, dims=1), " min: ", minimum(p3, dims=1))

    println("\n=== K to NDC: pixel_centres=true ===")
    N = get_NDC_mat(img_w, img_h; pixel_centres=true, y_up=false)
    Kndc = N * K_gt
    println("Original K:\n", K_gt)
    println("\nScaled K (NDC):\n", N * K_gt)
    println("\nRecovered K (NDC):\n", inv(N) * Kndc)
    p1, p2, p3, R2, t2, R3, t3 = generate_synthetic(Kndc, rot_range, trl_range, num_points, img_w, img_h; coord_space=:ndc, pixel_centres=false)

    println("=== After scaling ===")
    println("max: ", maximum(p1, dims=1), " min: ", minimum(p1, dims=1))
    println("max: ", maximum(p2, dims=1), " min: ", minimum(p2, dims=1))
    println("max: ", maximum(p3, dims=1), " min: ", minimum(p3, dims=1))
end
