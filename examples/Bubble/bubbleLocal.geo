// Unit square with an immersed local region - LOCAL model
//
// The local domain is the overlapping region [x1,x2]x[y1,y2] of bubbleGlobal.geo,
// completely immersed in the global model: its whole boundary is shared with the
// global model (Dirichlet data interpolated from the global solution).
//
// Parameters (set by BubbleConvergence.cpp with gmsh -setnumber <name> <value>):
//   x1, x2, y1, y2 : bounds of the local domain
//   nx, ny         : number of elements along x and y (h = 1/eL)
//
// Physical groups (material ids used by BubbleConvergence.cpp):
//   1 : local domain
//   2 : boundary with the global model

DefineConstant[ x1 = {0.25, Name "Parameters/x1"}, x2 = {0.75, Name "Parameters/x2"},
                y1 = {0.25, Name "Parameters/y1"}, y2 = {0.75, Name "Parameters/y2"},
                nx = {4, Name "Parameters/nx"}, ny = {4, Name "Parameters/ny"} ];

Point(1) = {x1, y1, 0, 0};
Point(2) = {x2, y1, 0, 0};
Point(3) = {x2, y2, 0, 0};
Point(4) = {x1, y2, 0, 0};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Transfinite Curve{1, 3} = nx + 1;
Transfinite Curve{2, 4} = ny + 1;

Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Transfinite Surface{1};
Recombine Surface{1};

// Physical groups
Physical Surface("Dominio Local", 1) = {1};
Physical Line("Interface", 2) = {1, 2, 3, 4};
