-- debugLevel = 3
-- Compute compatible F's & Seupt Kruppa equations
-- 2025-01-02 
restart
needs "top.m2"
load "all-tasks/utils/getK.m2"
load "all-tasks/utils/omegas.m2";

cmdArgs := drop(scriptCommandLine, 1);
args = new MutableHashTable;

for a in cmdArgs do (
    ss = separate("=", a);
    key = first ss;
    key = substring(key, 2);  -- remove --
    val = last ss;
    args#key = val;
);
print(peek args)

-- === Load the combinatorial data
if not args#?"seed" then args#"seed" = 1
if not args#?"type-scene" then args#"type-scene" = "fixed"
if not args#?"pattern" then args#"pattern" = "fguvs"

setRandomSeed(args#"seed");
if args#?"combs" then (
    combs = value args#"combs";
    print("combs = ", combs);
    remove(args, "combs"); -- remove combs from args
) else (
    load args#"input-file";
    print("From: " | args#"input-file" | " Loaded: " | length combs | " combinations");
)

(FF, O) = getPolyRingandOmega(args#"pattern");

-- ==== Helper functions
skewSymMat = e -> matrix{{0,-e_(2,0),e_(1,0)},{e_(2,0),0,-e_(0,0)},{-e_(1,0),e_(0,0),0}};  -- skew-symmetric matrix
ut3 = A -> (vo(A))^{0,3,6,4,7,8}  -- extract the eqs
-- ==== Helper functions

-- ==== FOR DEBUG
-- deg=24, numSols=32
-- combs = {{{11}, {0, 13}, {1, 14}}}
-- combs = {{{9}, {3, 5}, {3, 10}}}
-- combs = {{{7}, {4, 7}, {1, 11}}}  -- dim=1, deg=16
-- combs = {{{6}, {10, 14}, {2, 14}}}
-- combs = {{{0}, {10, 14}, {2, 14}}}  -- 24,6
-- ==== FOR DEBUG

mean = L -> sum(L) / #L;

FOUT = openOut args#"output-file"
FOUT << "eqs,dim,deg" << endl << close;
for i from 0 to length combs - 1 do (
    setRandomSeed(args#"seed");
    print("");

    -- ===== Refresh the record table
    dimList = {};
    degList = {};
    -- ===== Refresh the record table

    run "date";
    print("[" | toString(i+1) | "/" | toString(length combs) | "] Ids: " | toString(combs#i#0, combs#i#1, combs#i#2));

    for j in 0..9 do (
        K0 = getK(args#"pattern");
        K0 = sub(K0, FF);
        O0 = K0*trn(K0);
        -- print K0;

        -- === Sample T, R, F
        if args#"type-scene" == "fixed" then (
            -- ==== Default fixed setup
            T0 = {mat({{0},{0},{1_FF}}), mat({{1_FF},{0},{0}}), mat({{0},{1_FF},{0}})};
            R0 = {C2R(mat({{1_FF},{1},{1}})), C2R(mat({{1_FF},{2},{3}})), C2R(mat({{3_FF},{1},{2}}))};
        ) else if args#"type-scene" == "random-TR" then (
            -- Random scene generation
            T0 = {mat random(FF^3), mat random(FF^3), mat random(FF^3)};
            R0 = {C2R(mat(random(FF^3))), C2R(mat(random(FF^3))), C2R(mat(random(FF^3)))};
        ) else if args#"type-scene" == "random-T" then (
            -- ==== random translation
            T0 = {mat random(FF^3, FF^1), mat random(FF^3, FF^1), mat random(FF^3, FF^1)};
            R0 = {C2R(mat({{1_FF},{1},{1}})), C2R(mat({{1_FF},{2},{3}})), C2R(mat({{3_FF},{1},{2}}))};
        ) else if args#"type-scene" == "sturm" then (
            -- ==== Sturm ICIP98: All cameras on Viewing sphere and no Optical Axis Offset
            T0 = {mat({{0},{0},{1_FF}}), mat({{1_FF},{0},{0}}), mat({{0},{1_FF},{0}})};
            R0 = {rotationMatrix(FF, 180, "x"), rotationMatrix(FF, -90, "y"), rotationMatrix(FF, 90, "x")};

            -- ==== Sturm ICIP98 w/h varying params
            T0 = {mat({{0},{0},{1_FF}}), mat({{1_FF},{0},{0}}), mat({{0},{1_FF},{0}})};
            R0 = {
                rotationMatrix(FF, value args#"sturmR1", "x"),
                rotationMatrix(FF, value args#"sturmR2", "y"),
                rotationMatrix(FF, value args#"sturmR3", "x")
                };

            anglesList = apply(R0, R -> eulerAngles(R));
            print(anglesList);
        );

        F0 = apply(subsets(3, 2), i -> trn(inv(K0)) * trn(inv(R0#(i#1))) * xx(T0#(i#1) - T0#(i#0)) * inv(R0#(i#0)) * inv(K0));
        e0 = apply(F0, F -> gens kernel trn F);
        -- print(F0);
        -- print(e0);
        -- print(apply(F0,e0,(F,e)->(trn F)*e)); -- all zeros

        -- ==== Kruppa equations
        G = apply(F0, e0, (F, e) -> minorMatrices(2, ut3(F * O * trn(F)) | ut3(xx(e) * O * xx(e))));  -- 6C2 = 15 for each view-pair
        I = ideal(G#0_(combs#i#0) | G#1_(combs#i#1) | G#2_(combs#i#2));
        Dim = dim I;
        Deg = degree I;
        -- print("Dim: " | toString(Dim) | ", Deg: " | toString(Deg));
        dimList = append(dimList, Dim);
        degList = append(degList, Deg);
    );
    -- Write the result row in correct column order
    FOUT := openOutAppend args#"output-file";
    FOUT << "\"" | toString(combs#i) | "\"" << "," << toString(mean dimList) << "," << toString(mean degList);
    FOUT << endl << close;
)
exit();
