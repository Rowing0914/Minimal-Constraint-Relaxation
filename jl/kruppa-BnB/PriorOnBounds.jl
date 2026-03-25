using LinearAlgebra


# --- Build a K-space prior box and map it to a DIAC (v) box -------------------
# v = [w11, w12, w13, w22, w23] with w = K*K' and w33 fixed to 1 in your code path.
function kruppa_prior_box(img_w::Real, img_h::Real;
                          fx_rng=(100.0,1100.0), fy_rng=(100.0,1100.0),
                          cx_rng=(200.0,350.0),  cy_rng=(200.0,350.0),
                          s_rng =(-5.0,10.0),
                          if_NDC::Bool=false, N=I)
    # 32 corners
    fxs = (fx_rng[1], fx_rng[2]); fys = (fy_rng[1], fy_rng[2])
    cxs = (cx_rng[1], cx_rng[2]); cys = (cy_rng[1], cy_rng[2])
    ss  = (s_rng[1],  s_rng[2])

    Kmat(fx, fy, cx, cy, s) = [
        fx  s   cx;
        0   fy  cy;
        0   0   1
    ]

    xl = fill( Inf, 5)
    xu = fill(-Inf, 5)

    @inbounds for fx in fxs, fy in fys, cx in cxs, cy in cys, s in ss
        K  = Kmat(fx, fy, cx, cy, s)
        K̂  = if_NDC ? (N*K) : K
        w  = K̂*K̂'  # 3x3
        # directly update bounds without creating any new vector type
        v1, v2, v3, v4, v5 = w[1,1], w[1,2], w[1,3], w[2,2], w[2,3]
        if v1 < xl[1]; xl[1] = v1; end; if v1 > xu[1]; xu[1] = v1; end
        if v2 < xl[2]; xl[2] = v2; end; if v2 > xu[2]; xu[2] = v2; end
        if v3 < xl[3]; xl[3] = v3; end; if v3 > xu[3]; xu[3] = v3; end
        if v4 < xl[4]; xl[4] = v4; end; if v4 > xu[4]; xu[4] = v4; end
        if v5 < xl[5]; xl[5] = v5; end; if v5 > xu[5]; xu[5] = v5; end
    end

    # midpoint prior
    fxm = (fx_rng[1] + fx_rng[2]) / 2
    fym = (fy_rng[1] + fy_rng[2]) / 2
    cxm = (cx_rng[1] + cx_rng[2]) / 2
    cym = (cy_rng[1] + cy_rng[2]) / 2
    sm  = (s_rng[1]  + s_rng[2])  / 2
    Km  = Kmat(fxm, fym, cxm, cym, sm)
    K̂m = if_NDC ? (N*Km) : Km
    wm  = K̂m*K̂m'
    x0_prior = [wm[1,1], wm[1,2], wm[1,3], wm[2,2], wm[2,3]]

    return xl, xu, x0_prior
end


function guess_K_prior(dx, img_w, img_h; f_factor=1.2, skew=0.0)
    # focal ~ f_factor * max(img size)
    f = f_factor * max(img_w, img_h)
    cx, cy = (img_w-1)/2, (img_h-1)/2
    K = [f  skew  cx; 0  f     cy; 0  0      1]
    C_prior = K * K'
    x0_prior = [C_prior[1, 1], C_prior[1, 2], C_prior[1, 3], C_prior[2, 2], C_prior[2, 3]]
    xl = x0_prior .- dx; xu = x0_prior .+ dx
    return xl, xu, x0_prior
end



# ---------------------------------------------------------
# Example usage / quick test
# ---------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    img_w = 640
    img_h = 480

    xl, xu, x0_prior = kruppa_prior_box(img_w, img_h; fx_rng=(500.0,1500.0), fy_rng=(500.0,1500.0), cx_rng=(300.0,340.0),  cy_rng=(220.0,260.0), s_rng =(-2.0,5.0), if_NDC=false, N=I)
    println("Kruppa prior box:")
    println("xl = ", xl)
    println("xu = ", xu)
    println("x0_prior = ", x0_prior)

    dx = [0.3, 0.3, 0.3, 0.3, 0.3]
    xl, xu, x0_prior = guess_K_prior(dx, img_w, img_h; f_factor=1.2, skew=0.0)
    println("Kruppa prior box:")
    println("xl = ", xl)
    println("xu = ", xu)
    println("x0_prior = ", x0_prior)
end
