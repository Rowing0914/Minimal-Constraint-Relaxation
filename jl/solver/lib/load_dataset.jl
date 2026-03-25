# === CLI Argument Parsing (ArgParse.jl) ===
using HDF5
using MAT
using Random


function get_img_size(dataset::String, scene::String)
    println("dataset = $dataset, scene = $scene")
    if dataset == "colmap-public"
        if scene == "gerrard-hall"
            img_w, img_h = 5616, 3744
        elseif scene == "south-building"
            img_w, img_h = 3072, 2304
        end
    elseif dataset == "SfM-eval"
        img_w, img_h = 3072, 2048
    elseif dataset == "strecha08"
        if scene == "brussel"
            img_w, img_h = 2048, 1360
        elseif scene == "rathaus"
            img_w, img_h = 3072, 2048
        elseif scene == "semper"
            img_w, img_h = 3072, 2048
        end
    end
    return img_w, img_h
end


function load_data(data_path::String, if_NDC::Bool=false, img_w::Int=800, img_h::Int=600)
    h5open(data_path, "r") do f
        global names    = read(f["names"])      :: Vector{String}
        global K_gt     = read(f["K"])          :: Matrix{Float64}
        global R_cw     = read(f["R_cw"])       :: Array{Float64,3}  # 3x3xV
        global t_cw     = read(f["t_cw"])       :: Matrix{Float64}   # 3xV
        global points3D = read(f["points3D"])   :: Matrix{Float64}   # 3xN

        println("views = ", length(names))
        println("K =\n", K_gt)
        println(size(K_gt))
        println(size(R_cw))
        println(size(t_cw))
        println("points3D size = ", size(points3D))
        # max and min of points3D
        println("points3D x in [", minimum(points3D[1, :]), ", ", maximum(points3D[1, :]), "]")
        println("points3D y in [", minimum(points3D[2, :]), ", ", maximum(points3D[2, :]), "]")
        println("points3D z in [", minimum(points3D[3, :]), ", ", maximum(points3D[3, :]), "]")
    end

    # GT intrinsics
    global K_gt = transpose(K_gt)
    fx_gt, fy_gt = K_gt[1, 1], K_gt[2, 2]
    cx_gt, cy_gt = K_gt[1, 3], K_gt[2, 3]
    s_gt = K_gt[1, 2]

    R1, R2, R3 = R_cw[:, :, 1], R_cw[:, :, 2], R_cw[:, :, 3]
    t1, t2, t3 = t_cw[:, 1], t_cw[:, 2], t_cw[:, 3]
    println(size(R1), size(R2), size(R3))
    println(size(t1), size(t2), size(t3))

    N = nothing
    if if_NDC
        global N = get_NDC_mat(img_w, img_h; pixel_centres=false, y_up=false)

        # scale image points
        Kndc = N * K_gt
        P1 = Kndc * hcat(R1, t1)
        P2 = Kndc * hcat(R2, t2)
        P3 = Kndc * hcat(R3, t3)
        pts2D_1 = P1 * vcat(points3D, ones(1, size(points3D, 2)))
        pts2D_1 = (pts2D_1 / pts2D_1[3])[1:2, :]
        pts2D_2 = P2 * vcat(points3D, ones(1, size(points3D, 2)))
        pts2D_2 = (pts2D_2 / pts2D_2[3])[1:2, :]
        pts2D_3 = P3 * vcat(points3D, ones(1, size(points3D, 2)))
        pts2D_3 = (pts2D_3 / pts2D_3[3])[1:2, :]
        println("Image 1 coords: x in [", minimum(pts2D_1[1, :]), ", ", maximum(pts2D_1[1, :]), "], y in [", minimum(pts2D_1[2, :]), ", ", maximum(pts2D_1[2, :]), "]")
        println("Image 2 coords: x in [", minimum(pts2D_2[1, :]), ", ", maximum(pts2D_2[1, :]), "], y in [", minimum(pts2D_2[2, :]), ", ", maximum(pts2D_2[2, :]), "]")
        println("Image 3 coords: x in [", minimum(pts2D_3[1, :]), ", ", maximum(pts2D_3[1, :]), "], y in [", minimum(pts2D_3[2, :]), ", ", maximum(pts2D_3[2, :]), "]")
    else
        P1 = K_gt * hcat(R1, t1)
        P2 = K_gt * hcat(R2, t2)
        P3 = K_gt * hcat(R3, t3)
        println(size(P1), size(P2), size(P3))

        pts2D_1 = P1 * vcat(points3D, ones(1, size(points3D, 2)))
        pts2D_1 = (pts2D_1 / pts2D_1[3])[1:2, :]
        pts2D_2 = P2 * vcat(points3D, ones(1, size(points3D, 2)))
        pts2D_2 = (pts2D_2 / pts2D_2[3])[1:2, :]
        pts2D_3 = P3 * vcat(points3D, ones(1, size(points3D, 2)))
        pts2D_3 = (pts2D_3 / pts2D_3[3])[1:2, :]
        println(size(pts2D_1), size(pts2D_2), size(pts2D_3))
        # show max and min of img coords
        println("Image 1 coords: x in [", minimum(pts2D_1[1, :]), ", ", maximum(pts2D_1[1, :]), "], y in [", minimum(pts2D_1[2, :]), ", ", maximum(pts2D_1[2, :]), "]")
        println("Image 2 coords: x in [", minimum(pts2D_2[1, :]), ", ", maximum(pts2D_2[1, :]), "], y in [", minimum(pts2D_2[2, :]), ", ", maximum(pts2D_2[2, :]), "]")
        println("Image 3 coords: x in [", minimum(pts2D_3[1, :]), ", ", maximum(pts2D_3[1, :]), "], y in [", minimum(pts2D_3[2, :]), ", ", maximum(pts2D_3[2, :]), "]")
    end

    nsamples = size(pts2D_1, 2)
    return K_gt, pts2D_1, pts2D_2, pts2D_3, R1, t1, R2, t2, R3, t3, nsamples, N
end



# ---------------------------------------------------------
# Example usage / quick test
# ---------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    Random.seed!(2025)  # For reproducibility
    data_path = "../dataset/SfM-eval/castle-P19_processed.h5"
    if_NDC = true
    
    parts = split(data_path, '/')
    dataset = String(parts[end-1])
    scene = replace(basename(parts[end]), r"_(processed|bundle)\.h5" => "")
    println("dataset = $dataset, scene = $scene")
    println(typeof(dataset), typeof(scene))

    img_w, img_h = get_img_size(dataset, scene)

    K_gt, pts2D_1, pts2D_2, pts2D_3, R1, t1, R2, t2, R3, t3, nsamples = load_data(data_path, if_NDC, img_w, img_h)
    println("Loaded K_gt:\n", K_gt)
    println("Number of 2D points: ", nsamples)
    println("First 2D point in image 1: ", pts2D_1[:, 1])
    println("First 2D point in image 2: ", pts2D_2[:, 1])
    println("First 2D point in image 3: ", pts2D_3[:, 1])
    println("R2:\n", R2)
    println("t2:\n", t2)
    println("R3:\n", R3)
    println("t3:\n", t3)
end
