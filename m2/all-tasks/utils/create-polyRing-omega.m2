-- Define polynomial ring over QQ
FF = QQ

-- ifFGUVS = true
ifFGUVS = false

R = FF[f, g, u, v, s];
K = matrix{{f, s, u}, {0, g, v}, {0, 0, 1}};

getK = pattern -> (
    if pattern == "fguvs" then return {};
    if pattern == "fguv0" then return {s => 0};
    if pattern == "fgu0s" then return {v => 0};
    if pattern == "fgu00" then return {v => 0, s => 0};
    if pattern == "fg0vs" then return {u => 0};
    if pattern == "fg0v0" then return {u => 0, s => 0};
    if pattern == "fg00s" then return {u => 0, v => 0};
    if pattern == "fg000" then return {u => 0, v => 0, s => 0};
    if pattern == "f1uvs" then return {g => 1};
    if pattern == "f1uv0" then return {g => 1, s => 0};
    if pattern == "f1u0s" then return {g => 1, v => 0};
    if pattern == "f1u00" then return {g => 1, v => 0, s => 0};
    if pattern == "f10vs" then return {g => 1, u => 0};
    if pattern == "f10v0" then return {g => 1, u => 0, s => 0};
    if pattern == "f100s" then return {g => 1, u => 0, v => 0};
    if pattern == "f1000" then return {g => 1, u => 0, v => 0, s => 0};
    if pattern == "1guvs" then return {f => 1};
    if pattern == "1guv0" then return {f => 1, s => 0};
    if pattern == "1gu0s" then return {f => 1, v => 0};
    if pattern == "1gu00" then return {f => 1, v => 0, s => 0};
    if pattern == "1g0vs" then return {f => 1, u => 0};
    if pattern == "1g0v0" then return {f => 1, u => 0, s => 0};
    if pattern == "1g00s" then return {f => 1, u => 0, v => 0};
    if pattern == "1g000" then return {f => 1, u => 0, v => 0, s => 0};
    if pattern == "11uvs" then return {f => 1, g => 1};
    if pattern == "11uv0" then return {f => 1, g => 1, s => 0};
    if pattern == "11u0s" then return {f => 1, g => 1, v => 0};
    if pattern == "11u00" then return {f => 1, g => 1, v => 0, s => 0};
    if pattern == "110vs" then return {f => 1, g => 1, u => 0};
    if pattern == "110v0" then return {f => 1, g => 1, u => 0, s => 0};
    if pattern == "1100s" then return {f => 1, g => 1, u => 0, v => 0};
    if pattern == "11000" then return {f => 1, g => 1, u => 0, v => 0, s => 0};
    if pattern == "ffuvs" then return {g => f};
    if pattern == "ffuv0" then return {g => f, s => 0};
    if pattern == "ffu0s" then return {g => f, v => 0};
    if pattern == "ffu00" then return {g => f, v => 0, s => 0};
    if pattern == "ff0vs" then return {g => f, u => 0};
    if pattern == "ff0v0" then return {g => f, u => 0, s => 0};
    if pattern == "ff00s" then return {g => f, u => 0, v => 0};
    if pattern == "ff000" then return {g => f, u => 0, v => 0, s => 0};

    error("Pattern not implemented: " | pattern);
);

patterns = {
    {"fguvs", "R = QQ[f,g,u,v,s]"},

    {"fguv0", "R = QQ[f,g,u,v]"},
    {"fgu0s", "R = QQ[f,g,u,s]"},
    {"fg0vs", "R = QQ[f,g,v,s]"},
    {"1guvs", "R = QQ[g,u,v,s]"},
    {"f1uvs", "R = QQ[f,u,v,s]"},
    {"ffuvs", "R = QQ[f,u,v,s]"},

    {"fgu00", "R = QQ[f,g,u]"},
    {"fg0v0", "R = QQ[f,g,v]"},
    {"fg00s", "R = QQ[f,g,s]"},
    {"f1uv0", "R = QQ[f,u,v]"},
    {"f1u0s", "R = QQ[f,u,s]"},
    {"f10vs", "R = QQ[f,v,s]"},
    {"1guv0", "R = QQ[g,u,v]"},
    {"1gu0s", "R = QQ[g,u,s]"},
    {"1g0vs", "R = QQ[g,v,s]"},
    {"11uvs", "R = QQ[u,v,s]"},
    {"ffuv0", "R = QQ[f,u,v]"},
    {"ffu0s", "R = QQ[f,u,s]"},
    {"ff0vs", "R = QQ[f,v,s]"},

    {"fg000", "R = QQ[f,g]"},
    {"f1u00", "R = QQ[f,u]"},
    {"f10v0", "R = QQ[f,v]"},
    {"f100s", "R = QQ[f,s]"},
    {"1gu00", "R = QQ[g,u]"},
    {"1g0v0", "R = QQ[g,v]"},
    {"1g00s", "R = QQ[g,s]"},
    {"11uv0", "R = QQ[u,v]"},
    {"11u0s", "R = QQ[u,s]"},
    {"110vs", "R = QQ[v,s]"},
    {"ffu00", "R = QQ[f,u]"},
    {"ff0v0", "R = QQ[f,v]"},
    {"ff00s", "R = QQ[f,s]"},

    {"110v0", "R = QQ[v]"},
    {"f1000", "R = QQ[f]"},
    {"1g000", "R = QQ[g]"},
    {"11u00", "R = QQ[u]"},
    {"1100s", "R = QQ[s]"},
    {"ff000", "R = QQ[f]"}
};

-- Main loop (one example scene)
print("getPolyRingandOmega = pattern -> (");
for pattern in patterns list (
    p := getK(pattern#0);
    K0 := sub(K, p);
    print("if pattern == \"" | pattern#0 | "\" then (");
    print("   " | pattern#1 | ";");
    print("   omega = " | toString(K0 * transpose(K0)) | ";");
    print(");");
);
print("(Vars, omega)");
print(");");
exit 0;