getK = pattern -> (
    w := 640;
    h := 480;

    -- fx, fy from FoV ∈ [70°,90°] → [w//2, (9*w)//10]
    f := random(w//2, (9*w)//10);
    g := f;

    -- principal point around image centre ±5%
    u := random(w//2 - w//20, w//2 + w//20);
    v := random(h//2 - h//20, h//2 + h//20);
    s := random(0, 10);

    -- -- Same as Julia experiments: 4.1. Synthetic Experiments of Andrew et al.
    -- f := 330;
    -- g := 310;
    -- u := 300;
    -- v := 250;
    -- s := 10;

    if pattern == "fguvs" then return matrix{{f, s, u}, {0, g, v}, {0, 0, 1}};
    if pattern == "fguv0" then return matrix{{f, 0, u}, {0, g, v}, {0, 0, 1}};
    if pattern == "fgu0s" then return matrix{{f, s, u}, {0, g, 0}, {0, 0, 1}};
    if pattern == "fgu00" then return matrix{{f, 0, u}, {0, g, 0}, {0, 0, 1}};
    if pattern == "fg0vs" then return matrix{{f, s, 0}, {0, g, v}, {0, 0, 1}};
    if pattern == "fg0v0" then return matrix{{f, 0, 0}, {0, g, v}, {0, 0, 1}};
    if pattern == "fg00s" then return matrix{{f, s, 0}, {0, g, 0}, {0, 0, 1}};
    if pattern == "fg000" then return matrix{{f, 0, 0}, {0, g, 0}, {0, 0, 1}};

    if pattern == "f1uvs" then return matrix{{f, s, u}, {0, 1, v}, {0, 0, 1}};
    if pattern == "f1uv0" then return matrix{{f, 0, u}, {0, 1, v}, {0, 0, 1}};
    if pattern == "f1u0s" then return matrix{{f, s, u}, {0, 1, 0}, {0, 0, 1}};
    if pattern == "f1u00" then return matrix{{f, 0, u}, {0, 1, 0}, {0, 0, 1}};
    if pattern == "f10vs" then return matrix{{f, s, 0}, {0, 1, v}, {0, 0, 1}};
    if pattern == "f10v0" then return matrix{{f, 0, 0}, {0, 1, v}, {0, 0, 1}};
    if pattern == "f100s" then return matrix{{f, s, 0}, {0, 1, 0}, {0, 0, 1}};
    if pattern == "f1000" then return matrix{{f, 0, 0}, {0, 1, 0}, {0, 0, 1}};

    if pattern == "1guvs" then return matrix{{1, 0, u}, {0, g, v}, {0, 0, 1}};
    if pattern == "1guv0" then return matrix{{1, 0, u}, {0, g, v}, {0, 0, 1}};
    if pattern == "1gu0s" then return matrix{{1, s, u}, {0, g, 0}, {0, 0, 1}};
    if pattern == "1gu00" then return matrix{{1, 0, u}, {0, g, 0}, {0, 0, 1}};
    if pattern == "1g0vs" then return matrix{{1, s, 0}, {0, g, v}, {0, 0, 1}};
    if pattern == "1g0v0" then return matrix{{1, 0, 0}, {0, g, v}, {0, 0, 1}};
    if pattern == "1g00s" then return matrix{{1, s, 0}, {0, g, 0}, {0, 0, 1}};
    if pattern == "1g000" then return matrix{{1, 0, 0}, {0, g, 0}, {0, 0, 1}};

    if pattern == "11uvs" then return matrix{{1, s, u}, {0, 1, v}, {0, 0, 1}};
    if pattern == "11uv0" then return matrix{{1, 0, u}, {0, 1, v}, {0, 0, 1}};
    if pattern == "11u0s" then return matrix{{1, s, u}, {0, 1, 0}, {0, 0, 1}};
    if pattern == "11u00" then return matrix{{1, 0, u}, {0, 1, 0}, {0, 0, 1}};
    if pattern == "110vs" then return matrix{{1, s, 0}, {0, 1, v}, {0, 0, 1}};
    if pattern == "110v0" then return matrix{{1, 0, 0}, {0, 1, v}, {0, 0, 1}};
    if pattern == "1100s" then return matrix{{1, s, 0}, {0, 1, 0}, {0, 0, 1}};
    if pattern == "11000" then return matrix{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

    if pattern == "ffuvs" then return matrix{{f, s, u}, {0, f, v}, {0, 0, 1}};
    if pattern == "ffuv0" then return matrix{{f, 0, u}, {0, f, v}, {0, 0, 1}};
    if pattern == "ffu0s" then return matrix{{f, s, u}, {0, f, 0}, {0, 0, 1}};
    if pattern == "ffu00" then return matrix{{f, 0, u}, {0, f, 0}, {0, 0, 1}};
    if pattern == "ff0vs" then return matrix{{f, s, 0}, {0, f, v}, {0, 0, 1}};
    if pattern == "ff0v0" then return matrix{{f, 0, 0}, {0, f, v}, {0, 0, 1}};
    if pattern == "ff00s" then return matrix{{f, s, 0}, {0, f, 0}, {0, 0, 1}};
    if pattern == "ff000" then return matrix{{f, 0, 0}, {0, f, 0}, {0, 0, 1}};

    error("Pattern not implemented: " | pattern);
);