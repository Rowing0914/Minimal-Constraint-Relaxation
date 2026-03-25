getPolyRingandOmega = pattern -> (
if pattern == "fguvs" then (
   Vars = vars({f,g,u,v,s});
   omega = matrix {{f^2+u^2+s^2, u*v+g*s, u}, {u*v+g*s, g^2+v^2, v}, {u, v, 1}};
   solIndex = {0,1,2,3,4};
);
if pattern == "fguv0" then (
   Vars = vars({f,g,u,v});
   omega = matrix {{f^2+u^2, u*v, u}, {u*v, g^2+v^2, v}, {u, v, 1}};
   solIndex = {0,1,2,3};
);
if pattern == "fgu0s" then (
   Vars = vars({f,g,u,s});
   omega = matrix {{f^2+u^2+s^2, g*s, u}, {g*s, g^2, 0}, {u, 0, 1}};
   solIndex = {0,1,2,4};
);
if pattern == "fgu00" then (
   Vars = vars({f,g,u});
   omega = matrix {{f^2+u^2, 0, u}, {0, g^2, 0}, {u, 0, 1}};
   solIndex = {0,1,2};
);
if pattern == "fg0vs" then (
   Vars = vars({f,g,v,s});
   omega = matrix {{f^2+s^2, g*s, 0}, {g*s, g^2+v^2, v}, {0, v, 1}};
   solIndex = {0,1,3,4};
);
if pattern == "fg0v0" then (
   Vars = vars({f,g,v});
   omega = matrix {{f^2, 0, 0}, {0, g^2+v^2, v}, {0, v, 1}};
   solIndex = {0,1,3};
);
if pattern == "fg00s" then (
   Vars = vars({f,g,s});
   omega = matrix {{f^2+s^2, g*s, 0}, {g*s, g^2, 0}, {0, 0, 1}};
   solIndex = {0,1,4};
);
if pattern == "fg000" then (
   Vars = vars({f,g});
   omega = matrix {{f^2, 0, 0}, {0, g^2, 0}, {0, 0, 1}};
   solIndex = {0,1};
);
if pattern == "f1uvs" then (
   Vars = vars({f,u,v,s});
   omega = matrix {{f^2+u^2+s^2, u*v+s, u}, {u*v+s, v^2+1, v}, {u, v, 1}};
   solIndex = {0,2,3,4};
);
if pattern == "f1uv0" then (
   Vars = vars({f,u,v});
   omega = matrix {{f^2+u^2, u*v, u}, {u*v, v^2+1, v}, {u, v, 1}};
   solIndex = {0,2,3};
);
if pattern == "f1u0s" then (
   Vars = vars({f,u,s});
   omega = matrix {{f^2+u^2+s^2, s, u}, {s, 1, 0}, {u, 0, 1}};
   solIndex = {0,2,4};
);
if pattern == "f1u00" then (
   Vars = vars({f,u});
   omega = matrix {{f^2+u^2, 0, u}, {0, 1, 0}, {u, 0, 1}};
   solIndex = {0,2};
);
if pattern == "f10vs" then (
   Vars = vars({f,v,s});
   omega = matrix {{f^2+s^2, s, 0}, {s, v^2+1, v}, {0, v, 1}};
   solIndex = {0,3,4};
);
if pattern == "f10v0" then (
   Vars = vars({f,v});
   omega = matrix {{f^2, 0, 0}, {0, v^2+1, v}, {0, v, 1}};
   solIndex = {0,3};
);
if pattern == "f100s" then (
   Vars = vars({f,s});
   omega = matrix {{f^2+s^2, s, 0}, {s, 1, 0}, {0, 0, 1}};
   solIndex = {0,4};
);
if pattern == "f1000" then (
   Vars = vars({f});
   omega = matrix {{f^2, 0, 0}, {0, 1, 0}, {0, 0, 1}};
   solIndex = {0};
);
if pattern == "1guvs" then (
   Vars = vars({g,u,v,s});
   omega = matrix {{u^2+s^2+1, u*v+g*s, u}, {u*v+g*s, g^2+v^2, v}, {u, v, 1}};
   solIndex = {1,2,3,4};
);
if pattern == "1guv0" then (
   Vars = vars({g,u,v});
   omega = matrix {{u^2+1, u*v, u}, {u*v, g^2+v^2, v}, {u, v, 1}};
   solIndex = {1,2,3};
);
if pattern == "1gu0s" then (
   Vars = vars({g,u,s});
   omega = matrix {{u^2+s^2+1, g*s, u}, {g*s, g^2, 0}, {u, 0, 1}};
   solIndex = {1,2,4};
);
if pattern == "1gu00" then (
   Vars = vars({g,u});
   omega = matrix {{u^2+1, 0, u}, {0, g^2, 0}, {u, 0, 1}};
   solIndex = {1,2};
);
if pattern == "1g0vs" then (
   Vars = vars({g,v,s});
   omega = matrix {{s^2+1, g*s, 0}, {g*s, g^2+v^2, v}, {0, v, 1}};
   solIndex = {1,3,4};
);
if pattern == "1g0v0" then (
   Vars = vars({g,v});
   omega = matrix {{1, 0, 0}, {0, g^2+v^2, v}, {0, v, 1}};
   solIndex = {1,3};
);
if pattern == "1g00s" then (
   Vars = vars({g,s});
   omega = matrix {{s^2+1, g*s, 0}, {g*s, g^2, 0}, {0, 0, 1}};
   solIndex = {1,4};
);
if pattern == "1g000" then (
   Vars = vars({g});
   omega = matrix {{1, 0, 0}, {0, g^2, 0}, {0, 0, 1}};
   solIndex = {1};
);
if pattern == "11uvs" then (
   Vars = vars({u,v,s});
   omega = matrix {{u^2+s^2+1, u*v+s, u}, {u*v+s, v^2+1, v}, {u, v, 1}};
   solIndex = {2,3,4};
);
if pattern == "11uv0" then (
   Vars = vars({u,v});
   omega = matrix {{u^2+1, u*v, u}, {u*v, v^2+1, v}, {u, v, 1}};
   solIndex = {2,3};
);
if pattern == "11u0s" then (
   Vars = vars({u,s});
   omega = matrix {{u^2+s^2+1, s, u}, {s, 1, 0}, {u, 0, 1}};
   solIndex = {2,4};
);
if pattern == "11u00" then (
   Vars = vars({u});
   omega = matrix {{u^2+1, 0, u}, {0, 1, 0}, {u, 0, 1}};
   solIndex = {2};
);
if pattern == "110vs" then (
   Vars = vars({v,s});
   omega = matrix {{s^2+1, s, 0}, {s, v^2+1, v}, {0, v, 1}};
   solIndex = {3,4};
);
if pattern == "110v0" then (
   Vars = vars({v});
   omega = matrix {{1, 0, 0}, {0, v^2+1, v}, {0, v, 1}};
   solIndex = {3};
);
if pattern == "1100s" then (
   Vars = vars({s});
   omega = matrix {{s^2+1, s, 0}, {s, 1, 0}, {0, 0, 1}};
   solIndex = {4};
);
if pattern == "ffuvs" then (
   Vars = vars({f,u,v,s});
   omega = matrix {{f^2+u^2+s^2, u*v+f*s, u}, {u*v+f*s, f^2+v^2, v}, {u, v, 1}};
   solIndex = {0,2,3,4};
);
if pattern == "ffuv0" then (
   Vars = vars({f,u,v});
   omega = matrix {{f^2+u^2, u*v, u}, {u*v, f^2+v^2, v}, {u, v, 1}};
   solIndex = {0,2,3};
);
if pattern == "ffu0s" then (
   Vars = vars({f,u,s});
   omega = matrix {{f^2+u^2+s^2, f*s, u}, {f*s, f^2, 0}, {u, 0, 1}};
   solIndex = {0,2,4};
);
if pattern == "ffu00" then (
   Vars = vars({f,u});
   omega = matrix {{f^2+u^2, 0, u}, {0, f^2, 0}, {u, 0, 1}};
   solIndex = {0,2};
);
if pattern == "ff0vs" then (
   Vars = vars({f,v,s});
   omega = matrix {{f^2+s^2, f*s, 0}, {f*s, f^2+v^2, v}, {0, v, 1}};
   solIndex = {0,3,4};
);
if pattern == "ff0v0" then (
   Vars = vars({f,v});
   omega = matrix {{f^2, 0, 0}, {0, f^2+v^2, v}, {0, v, 1}};
   solIndex = {0,3};
);
if pattern == "ff00s" then (
   Vars = vars({f,s});
   omega = matrix {{f^2+s^2, f*s, 0}, {f*s, f^2, 0}, {0, 0, 1}};
   solIndex = {0,4};
);
if pattern == "ff000" then (
   Vars = vars({f});
   omega = matrix {{f^2, 0, 0}, {0, f^2, 0}, {0, 0, 1}};
   solIndex = {0};
);
(Vars, omega, solIndex)
);
