getPolyRingandOmega = pattern -> (
-- 5 variables
if pattern == "fguvs" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "fguv0" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "f1uvs" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "f1uv0" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, w5},
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "1guvs" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "1guv0" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "11uvs" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "11uv0" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "ffuvs" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);
if pattern == "ffuv0" then (
  Vars = vars({w1,w2,w3,w4,w5});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, w4, w5}, 
    {w3, w5, 1}};
  solIndex = {0,1,2,4,5};
);


-- 4 variables
-- Cl1
if pattern == "fgu0s" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, 0},
    {w3, 0, 1}};
  solIndex = {0,1,2,4};
);
if pattern == "1gu0s" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, 0},
    {w3, 0, 1}};
  solIndex = {0,1,2,4};
);
if pattern == "ffu0s" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, w3},
    {w2, w4, 0},
    {w3, 0, 1}};
  solIndex = {0,1,2,4};
);

-- Cl2
if pattern == "fg0vs" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
  solIndex = {0,1,4,5};
);
if pattern == "f10vs" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
  solIndex = {0,1,4,5};
);
if pattern == "1g0vs" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
  solIndex = {0,1,4,5};
);
if pattern == "110vs" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
  solIndex = {0,1,4,5};
);
if pattern == "ff0vs" then (
  Vars = vars({w1,w2,w3,w4});
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, w4},
    {0, w4, 1}};
  solIndex = {0,1,4,5};
);


-- 3 variables
-- Cl1
if pattern == "fgu00" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, 0, w2},
    {0, w3, 0},
    {w2, 0, 1}};
  solIndex = {0,2,4};
);
if pattern == "1gu00" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, 0, w2},
    {0, w3, 0},
    {w2, 0, 1}};
  solIndex = {0,2,4};
);
if pattern == "ffu00" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, 0, w2},
    {0, w3, 0},
    {w2, 0, 1}};
  solIndex = {0,2,4};
);

-- Cl2
if pattern == "fg00s" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, w2, 0}, 
    {w2, w3, 0}, 
    {0, 0, 1}};
  solIndex = {0,1,4};
);
if pattern == "1g00s" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, 0},
    {0, 0, 1}};
  solIndex = {0,1,4};
);
if pattern == "ff00s" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, w2, 0},
    {w2, w3, 0},
    {0, 0, 1}};
  solIndex = {0,1,4};
);


-- Cl3
if pattern == "fg0v0" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, 0, 0},
    {0, w2, w3},
    {0, w3, 1}};
  solIndex = {0,4,5};
);
if pattern == "f10v0" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, 0, 0},
    {0, w2, w3},
    {0, w3, 1}};
  solIndex = {0,4,5};
);
if pattern == "ff0v0" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, 0, 0},
    {0, w2, w3},
    {0, w3, 1}};
  solIndex = {0,4,5};
);

-- Cl4
if pattern == "f1u0s" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, 1, 0}, 
    {w3, 0, 1}};
  solIndex = {0,2,4};
);
if pattern == "11u0s" then (
  Vars = vars({w1,w2,w3});
  omega = matrix {
    {w1, w2, w3}, 
    {w2, 1, 0}, 
    {w3, 0, 1}};
  solIndex = {0,1,2};
);


-- ===== 2 variables
-- Cl1
if pattern == "fg000" then (
  Vars = vars({w1,w2});
  omega = matrix {
    {w1, 0, 0}, 
    {0, w2, 0}, 
    {0, 0, 1}};
  solIndex = {0,4};
);

-- Cl2
if pattern == "f1u00" then (
  Vars = vars({w1,w2});
  omega = matrix {
    {w1, 0, w2}, 
    {0, 1, 0}, 
    {w2, 0, 1}};
  solIndex = {0,2};
);
if pattern == "11u00" then (
  Vars = vars({w1,w2});
  omega = matrix {
    {w1, 0, w2}, 
    {0, 1, 0}, 
    {w2, 0, 1}};
  solIndex = {0,2};
);


-- Cl3
if pattern == "f100s" then (
  Vars = vars({w1,w2});
  omega = matrix {
    {w1, w2, 0}, 
    {w2, 1, 0}, 
    {0, 0, 1}};
  solIndex = {0,1};
);
if pattern == "1100s" then (
  Vars = vars({w1,w2});
  omega = matrix {
    {w1, w2, 0},
    {w2, 1, 0}, 
    {0, 0, 1}};
  solIndex = {0,1};
);


-- Cl4
if pattern == "1g0v0" then (
  Vars = vars({w1,w2});
  omega = matrix {
    {1, 0, 0},
    {0, w1, w2},
    {0, w2, 1}};
  solIndex = {4,5};
);
if pattern == "110v0" then (
  Vars = vars({w1,w2});
  omega = matrix {
    {1, 0, 0},
    {0, w1, w2},
    {0, w2, 1}};
  solIndex = {4,5};
);


-- ==== 1 variable
if pattern == "f1000" then (
  Vars = vars({w1});
  omega = matrix {
    {w1, 0, 0}, 
    {0, 1, 0}, 
    {0, 0, 1}};
  solIndex = {0};
);
if pattern == "1g000" then (
  Vars = vars({w1});
  omega = matrix {
    {1, 0, 0},
    {0, w1, 0},
    {0, 0, 1}};
  solIndex = {4};
);
if pattern == "ff000" then (
  Vars = vars({w1});
  omega = matrix {
    {w1, 0, 0},
    {0, w1, 0},
    {0, 0, 1}};
  solIndex = {0};
);
(Vars, omega, solIndex)
);
