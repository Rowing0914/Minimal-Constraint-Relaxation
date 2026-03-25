-- sampleK: samples a 3x3 intrinsic matrix over QQ for FoV ∈ [70°, 90°]
sampleK = (FF) -> (
    w := 640;
    h := 480;

    -- fx, fy from FoV ∈ [70°,90°] → [w//2, (9*w)//10]
    fx := random(w//2, (9*w)//10);
    fy := fx;

    -- principal point around image centre ±5%
    cx := random(w//2 - w//20, w//2 + w//20);
    cy := random(h//2 - h//20, h//2 + h//20);

    -- zero skew
    K := matrix {
        {fx, 0, cx},
        {0,  fy, cy},
        {0,  0,  1}
    };

    sub(K, FF)  -- convert to rational numbers
);

-- -- Example:
-- K := sampleK(QQ);
-- print "K over QQ:";
-- print K;
-- print ring K;
-- sleep 1
-- K := sampleK(QQ);
-- print "K over QQ:";
-- print K;
-- print ring K;

-- exit;
