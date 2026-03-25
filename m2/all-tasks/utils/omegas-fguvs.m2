getPolyRingandOmega = pattern -> (
if pattern == "fguvs" then (
   R = QQ[f,g,u,v,s];
   omega = matrix {
      {f^2+u^2+s^2, u*v+g*s, u},
      {u*v+g*s, g^2+v^2, v},
      {u, v, 1}};
);
if pattern == "fguv0" then (
   R = QQ[f,g,u,v];
   omega = matrix {
      {f^2+u^2, u*v, u},
      {u*v, g^2+v^2, v},
      {u, v, 1}};
);
if pattern == "fgu0s" then (
   R = QQ[f,g,u,s];
   omega = matrix {
      {f^2+u^2+s^2, g*s, u},
      {g*s, g^2, 0},
      {u, 0, 1}};
);
if pattern == "fgu00" then (
   R = QQ[f,g,u];
   omega = matrix {
      {f^2+u^2, 0, u},
      {0, g^2, 0},
      {u, 0, 1}};
);
if pattern == "fg0vs" then (
   R = QQ[f,g,v,s];
   omega = matrix {
      {f^2+s^2, g*s, 0},
      {g*s, g^2+v^2, v},
      {0, v, 1}};
);
if pattern == "fg0v0" then (
   R = QQ[f,g,v];
   omega = matrix {
      {f^2, 0, 0},
      {0, g^2+v^2, v},
      {0, v, 1}};
);
if pattern == "fg00s" then (
   R = QQ[f,g,s];
   omega = matrix {
      {f^2+s^2, g*s, 0},
      {g*s, g^2, 0},
      {0, 0, 1}};
);
if pattern == "fg000" then (
   R = QQ[f,g];
   omega = matrix {
      {f^2, 0, 0},
      {0, g^2, 0},
      {0, 0, 1}};
);
if pattern == "f1uvs" then (
   R = QQ[f,u,v,s];
   omega = matrix {
      {f^2+u^2+s^2, u*v+s, u},
      {u*v+s, v^2+1, v},
      {u, v, 1}};
);
if pattern == "f1uv0" then (
   R = QQ[f,u,v];
   omega = matrix {
      {f^2+u^2, u*v, u},
      {u*v, v^2+1, v},
      {u, v, 1}};
);
if pattern == "f1u0s" then (
   R = QQ[f,u,s];
   omega = matrix {
      {f^2+u^2+s^2, s, u},
      {s, 1, 0},
      {u, 0, 1}};
);
if pattern == "f1u00" then (
   R = QQ[f,u];
   omega = matrix {
      {f^2+u^2, 0, u},
      {0, 1, 0}, 
      {u, 0, 1}};
);
if pattern == "f10vs" then (
   R = QQ[f,v,s];
   omega = matrix {
      {f^2+s^2, s, 0}, 
      {s, v^2+1, v}, 
      {0, v, 1}};
);
if pattern == "f10v0" then (
   R = QQ[f,v];
   omega = matrix {
      {f^2, 0, 0}, 
      {0, v^2+1, v}, 
      {0, v, 1}};
);
if pattern == "f100s" then (
   R = QQ[f,s];
   omega = matrix {
      {f^2+s^2, s, 0}, 
      {s, 1, 0}, 
      {0, 0, 1}};
);
if pattern == "f1000" then (
   R = QQ[f];
   omega = matrix {
      {f^2, 0, 0}, 
      {0, 1, 0}, 
      {0, 0, 1}};
);
if pattern == "1guvs" then (
   R = QQ[g,u,v,s];
   omega = matrix {
      {u^2+s^2+1, u*v+g*s, u}, 
      {u*v+g*s, g^2+v^2, v}, 
      {u, v, 1}};
);
if pattern == "1guv0" then (
   R = QQ[g,u,v];
   omega = matrix {
      {u^2+1, u*v, u}, 
      {u*v, g^2+v^2, v},
      {u, v, 1}};
);
if pattern == "1gu0s" then (
   R = QQ[g,u,s];
   omega = matrix {
      {u^2+s^2+1, g*s, u}, 
      {g*s, g^2, 0}, 
      {u, 0, 1}};
);
if pattern == "1gu00" then (
   R = QQ[g,u];
   omega = matrix {
      {u^2+1, 0, u}, 
      {0, g^2, 0}, 
      {u, 0, 1}};
);
if pattern == "1g0vs" then (
   R = QQ[g,v,s];
   omega = matrix {
      {s^2+1, g*s, 0}, 
      {g*s, g^2+v^2, v}, 
      {0, v, 1}};
);
if pattern == "1g0v0" then (
   R = QQ[g,v];
   omega = matrix {
      {1, 0, 0}, 
      {0, g^2+v^2, v}, 
      {0, v, 1}};
);
if pattern == "1g00s" then (
   R = QQ[g,s];
   omega = matrix {
      {s^2+1, g*s, 0}, 
      {g*s, g^2, 0}, 
      {0, 0, 1}};
);
if pattern == "1g000" then (
   R = QQ[g];
   omega = matrix {
      {1, 0, 0}, 
      {0, g^2, 0}, 
      {0, 0, 1}};
);
if pattern == "11uvs" then (
   R = QQ[u,v,s];
   omega = matrix {
      {u^2+s^2+1, u*v+s, u}, 
      {u*v+s, v^2+1, v}, 
      {u, v, 1}};
);
if pattern == "11uv0" then (
   R = QQ[u,v];
   omega = matrix {
      {u^2+1, u*v, u}, 
      {u*v, v^2+1, v}, 
      {u, v, 1}};
);
if pattern == "11u0s" then (
   R = QQ[u,s];
   omega = matrix {
      {u^2+s^2+1, s, u},
      {s, 1, 0},
      {u, 0, 1}};
);
if pattern == "11u00" then (
   R = QQ[u];
   omega = matrix {
      {u^2+1, 0, u},
      {0, 1, 0},
      {u, 0, 1}};
);
if pattern == "110vs" then (
   R = QQ[v,s];
   omega = matrix {
      {s^2+1, s, 0}, 
      {s, v^2+1, v}, 
      {0, v, 1}};
);
if pattern == "110v0" then (
   R = QQ[v];
   omega = matrix {
      {1, 0, 0}, 
      {0, v^2+1, v}, 
      {0, v, 1}};
);
if pattern == "1100s" then (
   R = QQ[s];
   omega = matrix {
      {s^2+1, s, 0}, 
      {s, 1, 0}, 
      {0, 0, 1}};
);
if pattern == "ffuvs" then (
   R = QQ[f,u,v,s];
   omega = matrix {
      {f^2+u^2+s^2, u*v+f*s, u}, 
      {u*v+f*s, f^2+v^2, v}, 
      {u, v, 1}};
);
if pattern == "ffuv0" then (
   R = QQ[f,u,v];
   omega = matrix {
      {f^2+u^2, u*v, u},
      {u*v, f^2+v^2, v},
      {u, v, 1}};
);
if pattern == "ffu0s" then (
   R = QQ[f,u,s];
   omega = matrix {
      {f^2+u^2+s^2, f*s, u}, 
      {f*s, f^2, 0}, 
      {u, 0, 1}};
);
if pattern == "ffu00" then (
   R = QQ[f,u];
   omega = matrix {
      {f^2+u^2, 0, u}, 
      {0, f^2, 0}, 
      {u, 0, 1}};
);
if pattern == "ff0vs" then (
   R = QQ[f,v,s];
   omega = matrix {
      {f^2+s^2, f*s, 0}, 
      {f*s, f^2+v^2, v}, 
      {0, v, 1}};
);
if pattern == "ff0v0" then (
   R = QQ[f,v];
   omega = matrix {
      {f^2, 0, 0}, 
      {0, f^2+v^2, v}, 
      {0, v, 1}};
);
if pattern == "ff00s" then (
   R = QQ[f,s];
   omega = matrix {
      {f^2+s^2, f*s, 0}, 
      {f*s, f^2, 0}, 
      {0, 0, 1}};
);
if pattern == "ff000" then (
   R = QQ[f];
   omega = matrix {
      {f^2, 0, 0}, 
      {0, f^2, 0}, 
      {0, 0, 1}};
);
(R, omega)
);
