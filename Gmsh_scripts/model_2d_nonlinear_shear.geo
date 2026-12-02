SetFactory("OpenCASCADE");

// ------------------------------------------------------------

// ------------------------------------------------------------
L = 1;
R = 1;
mesh_size = 1/3;

// ------------------------------------------------------------
// Rectangle corners
// ------------------------------------------------------------
Point(1) = {0, 0, 0, mesh_size};
Point(2) = {L, 0, 0, mesh_size};
Point(3) = {L,  R, 0, mesh_size};
Point(4) = {0,  R, 0, mesh_size};

// Boundary lines: bottom, right, top, and fixed left edge.
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Line Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// Physical groups are read by read_lsdyna_k() in the notebook.
Physical Surface("BEAM") = {1};
Physical Line("FIXED_BOTTOM") = {1};
Physical Line("FREE_RIGHT") = {2};
Physical Line("PRESCRIBED_TOP") = {3};
Physical Line("FREE_LEFT") = {4};

// Generate a quad-dominant 2D mesh for the Q4 element code.
// 每条边 4 个节点（含两个端点），即 3 个单元区间
Transfinite Curve {1, 2, 3, 4} = 4;

// 生成结构化网格，再合并为四边形
Transfinite Surface {1} = {1, 2, 3, 4};
Recombine Surface {1};

Mesh 2;
