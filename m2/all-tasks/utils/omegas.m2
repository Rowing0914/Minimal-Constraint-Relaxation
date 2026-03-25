getPolyRingandOmega = pattern -> (
-- 5 variables
if pattern == "fguvs" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
);
if pattern == "fguv0" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
);
if pattern == "f1uvs" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
);
if pattern == "f1uv0" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
);
if pattern == "1guvs" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
);
if pattern == "1guv0" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
);
if pattern == "11uvs" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
);
if pattern == "11uv0" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
);
if pattern == "ffuvs" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
);
if pattern == "ffuv0" then (
  R = QQ[w1,w2,w3,w4,w5];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
);



-- 4 variables
-- Cl1
if pattern == "fgu0s" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, 0},
    {w3, 0, 1}
    };
);
if pattern == "1gu0s" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, 0},
    {w3, 0, 1}};
);
if pattern == "ffu0s" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, 0},
    {w3, 0, 1}};
);

-- Cl2
if pattern == "fg0vs" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
);
if pattern == "f10vs" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
);
if pattern == "1g0vs" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
);
if pattern == "110vs" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
);
if pattern == "ff0vs" then (
  R = QQ[w1,w2,w3,w4];
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
);


-- 3 variables
-- Cl1
if pattern == "fgu00" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, 0, w2},
    {0, w3, 0},
    {w2, 0, 1}
    };
);
if pattern == "1gu00" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, 0, w2},
    {0, w3, 0},
    {w2, 0, 1}};
);
if pattern == "ffu00" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, 0, w2},
    {0, w3, 0},
    {w2, 0, 1}};
);

-- Cl2
if pattern == "fg00s" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, w2, 0}, 
    {w2, w3, 0}, 
    {0, 0, 1}};
);
if pattern == "1g00s" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, w2, 0}, 
    {w2, w3, 0}, 
    {0, 0, 1}};
);
if pattern == "ff00s" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, w2, 0}, 
    {w2, w3, 0}, 
    {0, 0, 1}};
);

-- Cl3
if pattern == "fg0v0" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, 0, 0},
    {0, w2, w3},
    {0, w3, 1}};
);
if pattern == "f10v0" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, 0, 0},
    {0, w2, w3},
    {0, w3, 1}};
);
if pattern == "ff0v0" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, 0, 0},
    {0, w2, w3},
    {0, w3, 1}};
);

-- Cl4
if pattern == "f1u0s" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, 1, 0}, 
    {w3, 0, 1}};
);
if pattern == "11u0s" then (
  R = QQ[w1,w2,w3];
  omega = matrix {
    {w1, w2, w3}, 
    {w2, 1, 0}, 
    {w3, 0, 1}};
);




-- ===== 2 variables
-- Cl1
if pattern == "fg000" then (
  R = QQ[w1,w2];
  omega = matrix {
    {w1, 0, 0}, 
    {0, w2, 0}, 
    {0, 0, 1}};
);

-- Cl2
if pattern == "f1u00" then (
  R = QQ[w1,w2];
  omega = matrix {
    {w1, 0, w2}, 
    {0, 1, 0}, 
    {w2, 0, 1}};
);
if pattern == "11u00" then (
  R = QQ[w1,w2];
  omega = matrix {
    {w1, 0, w2}, 
    {0, 1, 0}, 
    {w2, 0, 1}};
);

-- Cl3
if pattern == "f100s" then (
  R = QQ[w1,w2];
  omega = matrix {
    {w1, w2, 0}, 
    {w2, 1, 0}, 
    {0, 0, 1}};
);
if pattern == "1100s" then (
  R = QQ[w1,w2];
  omega = matrix {
    {w1, w2, 0},
    {w2, 1, 0}, 
    {0, 0, 1}};
);

-- Cl4
if pattern == "1g0v0" then (
  R = QQ[w1,w2];
  omega = matrix {
    {1, 0, 0},
    {0, w1, w2},
    {0, w2, 1}};
);
if pattern == "110v0" then (
  R = QQ[w1,w2];
  omega = matrix {
    {1, 0, 0},
    {0, w1, w2},
    {0, w2, 1}};
);



-- ==== 1 variable
if pattern == "f1000" then (
  R = QQ[w1];
  omega = matrix {
    {w1, 0, 0}, 
    {0, 1, 0}, 
    {0, 0, 1}};
);
if pattern == "1g000" then (
  R = QQ[w1];
  omega = matrix {
    {1, 0, 0},
    {0, w1, 0},
    {0, 0, 1}};
);
if pattern == "ff000" then (
  R = QQ[w1];
  omega = matrix {
    {w1, 0, 0},
    {0, w1, 0},
    {0, 0, 1}};
);
(R, omega)
);
