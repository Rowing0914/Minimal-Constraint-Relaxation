-- Define polynomial ring over QQ
FF = QQ

-- ifFGUVS = true
ifFGUVS = false

R = FF[f, g, u, v, s];

getK = pattern -> (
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
    if pattern == "1guvs" then return matrix{{1, s, u}, {0, g, v}, {0, 0, 1}};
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

if ifFGUVS then (
    patterns = {
        {"fguvs", "Vars = vars({f,g,u,v,s})"},
        {"fguv0", "Vars = vars({f,g,u,v})"},
        {"fgu0s", "Vars = vars({f,g,u,s})"},
        {"fgu00", "Vars = vars({f,g,u})"},
        {"fg0vs", "Vars = vars({f,g,v,s})"},
        {"fg0v0", "Vars = vars({f,g,v})"},
        {"fg00s", "Vars = vars({f,g,s})"},
        {"fg000", "Vars = vars({f,g})"},

        {"f1uvs", "Vars = vars({f,u,v,s})"},
        {"f1uv0", "Vars = vars({f,u,v})"},
        {"f1u0s", "Vars = vars({f,u,s})"},
        {"f1u00", "Vars = vars({f,u})"},
        {"f10vs", "Vars = vars({f,v,s})"},
        {"f10v0", "Vars = vars({f,v})"},
        {"f100s", "Vars = vars({f,s})"},
        {"f1000", "Vars = vars({f})"},

        {"1guvs", "Vars = vars({g,u,v,s})"},
        {"1guv0", "Vars = vars({g,u,v})"},
        {"1gu0s", "Vars = vars({g,u,s})"},
        {"1gu00", "Vars = vars({g,u})"},
        {"1g0vs", "Vars = vars({g,v,s})"},
        {"1g0v0", "Vars = vars({g,v})"},
        {"1g00s", "Vars = vars({g,s})"},
        {"1g000", "Vars = vars({g})"},

        {"11uvs", "Vars = vars({u,v,s})"},
        {"11uv0", "Vars = vars({u,v})"},
        {"11u0s", "Vars = vars({u,s})"},
        {"11u00", "Vars = vars({u})"},
        {"110vs", "Vars = vars({v,s})"},
        {"110v0", "Vars = vars({v})"},
        {"1100s", "Vars = vars({s})"},
        -- {"11000", "Vars = vars({})"},

        {"ffuvs", "Vars = vars({f,u,v,s})"},
        {"ffuv0", "Vars = vars({f,u,v})"},
        {"ffu0s", "Vars = vars({f,u,s})"},
        {"ffu00", "Vars = vars({f,u})"},
        {"ff0vs", "Vars = vars({f,v,s})"},
        {"ff0v0", "Vars = vars({f,v})"},
        {"ff00s", "Vars = vars({f,s})"},
        {"ff000", "Vars = vars({f})"}
    };
) else (
    patterns = {
        {"fguvs", "R = QQ[f,g,u,v,s]"},
        {"fguv0", "R = QQ[f,g,u,v]"},
        {"fgu0s", "R = QQ[f,g,u,s]"},
        {"fgu00", "R = QQ[f,g,u]"},
        {"fg0vs", "R = QQ[f,g,v,s]"},
        {"fg0v0", "R = QQ[f,g,v]"},
        {"fg00s", "R = QQ[f,g,s]"},
        {"fg000", "R = QQ[f,g]"},

        {"f1uvs", "R = QQ[f,u,v,s]"},
        {"f1uv0", "R = QQ[f,u,v]"},
        {"f1u0s", "R = QQ[f,u,s]"},
        {"f1u00", "R = QQ[f,u]"},
        {"f10vs", "R = QQ[f,v,s]"},
        {"f10v0", "R = QQ[f,v]"},
        {"f100s", "R = QQ[f,s]"},
        {"f1000", "R = QQ[f]"},

        {"1guvs", "R = QQ[g,u,v,s]"},
        {"1guv0", "R = QQ[g,u,v]"},
        {"1gu0s", "R = QQ[g,u,s]"},
        {"1gu00", "R = QQ[g,u]"},
        {"1g0vs", "R = QQ[g,v,s]"},
        {"1g0v0", "R = QQ[g,v]"},
        {"1g00s", "R = QQ[g,s]"},
        {"1g000", "R = QQ[g]"},

        {"11uvs", "R = QQ[u,v,s]"},
        {"11uv0", "R = QQ[u,v]"},
        {"11u0s", "R = QQ[u,s]"},
        {"11u00", "R = QQ[u]"},
        {"110vs", "R = QQ[v,s]"},
        {"110v0", "R = QQ[v]"},
        {"1100s", "R = QQ[s]"},

        {"ffuvs", "R = QQ[f,u,v,s]"},
        {"ffuv0", "R = QQ[f,u,v]"},
        {"ffu0s", "R = QQ[f,u,s]"},
        {"ffu00", "R = QQ[f,u]"},
        {"ff0vs", "R = QQ[f,v,s]"},
        {"ff0v0", "R = QQ[f,v]"},
        {"ff00s", "R = QQ[f,s]"},
        {"ff000", "R = QQ[f]"}
    };
)

-- Main loop (one example scene)
print("getPolyRingandOmega = pattern -> (");
for pattern in patterns list (
    K = getK(pattern#0);
    print("if pattern == \"" | pattern#0 | "\" then (");
    print("   " | pattern#1 | ";");
    print("   omega = " | toString(K * transpose(K)) | ";");
    print(");");
);
print("(Vars, omega)");
print(");");
exit 0;