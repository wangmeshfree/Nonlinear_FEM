SetFactory("OpenCASCADE");

// ------------------------------------------------------------
// Parameters: L is the beam length and R is the beam height.
// The beam is centred about y = 0: -R/2 <= y <= R/2.
// ------------------------------------------------------------
L = 5;
w = 5;
nel = 40;
mesh_size = L/nel;

// ------------------------------------------------------------
// Rectangle corners
// ------------------------------------------------------------
Point(1) = {0, 0, 0, mesh_size};
Point(2) = {L,0, 0, mesh_size};
Point(3) = {L,  w, 0, mesh_size};
Point(4) = {0,  w, 0, mesh_size};

// Boundary lines: bottom, right, top, and fixed left edge.
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Line Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// Physical groups are read by read_lsdyna_k() in the notebook.
Physical Surface("GROUND") = {1};
Physical Line("FIXED_BOTTOM") = {1};
Physical Line("FIXEX_RIGHT") = {2};
Physical Line("FREE_TOP") = {3};
Physical Line("FIXED_LEFT") = {4};

// Generate a quad-dominant 2D mesh for the Q4 element code.
// 10 elements = 11 nodes along each direction
ratio = 1.00;

// Line 1: left -> right, smaller near the left
Transfinite Curve {1} = nel + 1 Using Progression ratio;

// Line 2: bottom -> top, smaller near the top
Transfinite Curve {2} = nel + 1 Using Progression 1/ratio;

// Line 3: right -> left, smaller near the left
Transfinite Curve {3} = nel + 1 Using Progression 1/ratio;

// Line 4: top -> bottom, smaller near the top
Transfinite Curve {4} = nel + 1 Using Progression ratio;

Transfinite Surface {1} = {1, 2, 3, 4};
Recombine Surface {1};

Mesh 2;


Mesh.RecombineAll = 1;
Mesh.Algorithm = 8;
Mesh.RecombinationAlgorithm = 1;
Mesh 2;
