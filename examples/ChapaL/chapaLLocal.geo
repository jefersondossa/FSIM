// L-shaped plate (rotated) - LOCAL model
// Same region as the physical surface "Dominio Local" (2) of chapaLGlobal.geo, with
// identical coordinates, so that the local mesh is nested in the global one when
// the local nEl is a multiple of the global nEl.
//
// Parameter (override with: gmsh -setnumber nEl <value>):
//   nEl : number of elements along each straight line (length 0.5), h = 0.5/nEl.
//
// Physical groups (material ids used by ChapaLConvergence.cpp):
//   1 : local domain
//   2 : boundary with the global model (Dirichlet data interpolated from it)
// The notch faces (lines 4 and 5) are traction free.

DefineConstant[ nEl = {8, Name "Parameters/nEl"} ];

b = Sqrt(2)/2;    // 0.707106781
c = Sqrt(2)/4;    // 0.353553391

//Pontos
Point(1) = { b,  0, 0, 0};
Point(2) = { 0,  b, 0, 0};
Point(3) = {-c,  c, 0, 0};
Point(4) = { 0,  0, 0, 0};
Point(5) = {-c, -c, 0, 0};
Point(6) = { 0, -b, 0, 0};
Point(7) = { c,  c, 0, 0};
Point(8) = { c, -c, 0, 0};

//Linhas:
Line(1) = {1, 7};
Line(2) = {7, 2};
Line(3) = {2, 3};
Line(4) = {3, 4};
Line(5) = {4, 5};
Line(6) = {5, 6};
Line(7) = {6, 8};
Line(8) = {8, 1};
Line(9) = {7, 4};
Line(10) = {8, 4};

Line Loop(1) = {6, 7, 10, 5};
Line Loop(2) = {-10, 8, 1, 9};
Line Loop(3) = {-9, 2, 3, 4};

Plane Surface(1) = {1};
Plane Surface(2) = {2};
Plane Surface(3) = {3};

// Physical groups
Physical Surface("Dominio Local", 1) = {1, 2, 3};
Physical Line("Boundary overlapping", 2) = {1, 2, 3, 6, 7, 8};

Transfinite Curve {1:10} = nEl + 1;
Transfinite Surface {1, 2, 3};
Recombine Surface {1, 2, 3};
