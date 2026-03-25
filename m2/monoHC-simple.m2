-- debugLevel = 3
-- Compute compatible F's & Seupt Kruppa equations
-- 2025-01-02 
restart
needs "top.m2"
needsPackage "MonodromySolver"
load "all-tasks/utils/getK.m2"
load "all-tasks/utils/omegas-monoHC.m2";

cmdArgs := drop(scriptCommandLine, 1);
args = new MutableHashTable;

for a in cmdArgs do (
    s = separate("=", a);
    key = first s;
    key = substring(key, 2);  -- remove --
    val = last s;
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

IfNormalise = true
-- IfNormalise = false

FF = QQ

(Vars, O, solIndex) = getPolyRingandOmega(args#"pattern");
print("O", O);


-- ==== Helper functions
skewSymMat = e -> matrix{{0,-e_(2,0),e_(1,0)},{e_(2,0),0,-e_(0,0)},{-e_(1,0),e_(0,0),0}};  -- skew-symmetric matrix
ut3 = A -> (vo(A))^{0,3,6,4,7,8}  -- extract the eqs
-- ==== Helper functions

parameterMatrix = gateMatrix{vars(
    -- fundamental matrices: F => (i: viewIndex, j: row, k: col)
    flatten toList apply(3, k -> (toList apply(3, i -> toList apply(3, j -> F_(1 + 9*k + 3*i + j))))) |    
    -- epipoles: e => (i: viewIndex, j: row)
    flatten toList apply(3, j -> toList apply(3, i -> e_(1 + 3*j + i)))
)};

unknownMatrix = gateMatrix{Vars};
allParams = flatten flatten {
    -- fundamental matrices: F => (i: viewIndex, j: row, k: col)
    flatten toList apply(3, k -> (toList apply(3, i -> toList apply(3, j -> F_(1 + 9*k + 3*i + j))))) | 
    -- epipoles: e => (i: viewIndex, j: row)
    flatten toList apply(3, j -> toList apply(3, i -> e_(1 + 3*j + i))) | Vars
};

print("=== parameterMatrix ===")
print(parameterMatrix)
print(numrows matrix parameterMatrix, numcols matrix parameterMatrix)
-- ========= Prep for MonoHC: xCC, zCC, parameterMatrix, unknownMatrix


-- ====== Construct Eqs using MonoHC's variable system
F0 = {
    matrix{{F_1, F_2, F_3}, {F_4, F_5, F_6}, {F_7, F_8, F_9}},
    matrix{{F_10, F_11, F_12}, {F_13, F_14, F_15}, {F_16, F_17, F_18}},
    matrix{{F_19, F_20, F_21}, {F_22, F_23, F_24}, {F_25, F_26, F_27}}
};
e0 = {matrix{{e_1}, {e_2}, {e_3}}, matrix{{e_4}, {e_5}, {e_6}}, matrix{{e_7}, {e_8}, {e_9}}};

G = apply(F0, e0, (F, e) -> minorMatrices(2, ut3(F*O*trn(F)) | ut3(skewSymMat(e)*O*skewSymMat(e))));
-- ====== Construct Eqs using MonoHC's variable system


-- ======== Prep to write in CSV
mean = L -> sum(L) / #L;

FOUT = openOut args#"output-file"
FOUT << "eqs,numSols" << endl << close;
-- ======== Prep to write in CSV

extractEqs = (idsA, idsB, idsC) -> transpose gateMatrix{G#0_idsA | G#1_idsB | G#2_idsC};

for i from 0 to length combs - 1 do (
    setRandomSeed(args#"seed");
    print("");

    numSolsList = {};

    run "date";
    print("[" | toString(i+1) | "/" | toString(length combs) | "] Ids: " | toString(combs#i#0, combs#i#1, combs#i#2));

    eqs = extractEqs(combs#i#0, combs#i#1, combs#i#2);  -- 0~14, 15~29, 30~44
    GS = gateSystem(parameterMatrix, unknownMatrix, eqs);

    for j in 0..9 do (
        -- ================================= Sample K, O, F, e
        -- Projection matrices
        K0 = getK(args#"pattern");
        K0 = sub(K0, FF);
        K0CC = sub(K0, CC);
        OmegaQQ = K0*trn(K0);
        OmegaCC = sub(OmegaQQ, CC);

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

        FQQ = apply(subsets(3, 2), i -> trn(inv(K0)) * trn(inv(R0#(i#1))) * xx(T0#(i#1) - T0#(i#0)) * inv(R0#(i#0)) * inv(K0));
        eQQ = apply(FQQ, F -> gens kernel trn F);
        FCC = apply(FQQ, F -> sub(F, CC));
        eCC = apply(eQQ, e -> sub(e, CC));
        -- Scale F and e: put in the range [-1, 1] by the norm of F and e
        FCC = apply(FCC, F -> (1 / norm(2, F)) * F);
        eCC = apply(eCC, e -> (1 / sqrt(e_0_0^2 + e_0_1^2 + e_0_2^2)) * e);

        -- ========= Prep for MonoHC: xCC, zCC, parameterMatrix, unknownMatrix
        -- xCC = point(ut3(OmegaCC));
        xCC = point((vo(OmegaCC))^solIndex);
        -- print(K0CC);
        -- print(OmegaCC);

        zCC = point(matrix{flatten apply(FCC, F -> flatten entries F) | flatten apply(eCC, e -> flatten entries e)});
        -- print(xCC.Coordinates);
        -- print(zCC.Coordinates);
        -- print(numrows matrix xCC, numcols matrix xCC, numrows matrix zCC, numcols matrix zCC);
        -- ================================= Sample K, O, F, e


        -- ================================= Run MonoHC
        S = first SVD evaluateJacobian(GS, zCC, xCC);  -- SVD to detect the singular Jacobian.    
        print(S);
        if min S > 1e-14 then (
            setDefault(tStepMin => 1e-14);
            setDefault(maxCorrSteps => 1);
            -- setDefault(CorrectorTolerance => 1e-10);
            
            -- ======= Working lines
            (V, npaths) = monodromySolve(GS, zCC, {xCC}, Verbose=>false, NumberOfNodes=>4, NumberOfEdges=>3);

            print("length V.PartialSols", length V.PartialSols);
            numSols = length V.PartialSols;
        ) else (
            print("Degenerate case: min singular value = " | toString min S);
            numSols = -1;
        );
        -- ================================= Run MonoHC
        numSolsList = append(numSolsList, numSols);
    );

    -- Write the result row in correct column order
    FOUT := openOutAppend args#"output-file";
    FOUT << "\"" | toString(combs#i) | "\"" << "," << toString(mean numSolsList);
    FOUT << endl << close;
)
exit 0;
