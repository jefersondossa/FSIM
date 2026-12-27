// CUBO [0,1]x[0,1]x[0,1] for the Stokes tests
// Parameters can be overridden from the command line, e.g.:
//   gmsh cubo.geo -3 -setnumber N 4 -setnumber hexa 0 -o cubo.msh
SetFactory("OpenCASCADE");
DefineConstant[ N = 4 ];     // number of divisions per edge
DefineConstant[ hexa = 0 ];  // 1: hexahedra, 0: tetrahedra

Box(1) = {0, 0, 0, 1, 1, 1};

// One physical tag per face (selected by position, independent of the OCC numbering)
eps = 1e-6;
fx0() = Surface In BoundingBox{-eps, -eps, -eps,  eps, 1+eps, 1+eps};
fx1() = Surface In BoundingBox{1-eps, -eps, -eps, 1+eps, 1+eps, 1+eps};
fy0() = Surface In BoundingBox{-eps, -eps, -eps, 1+eps,  eps, 1+eps};
fy1() = Surface In BoundingBox{-eps, 1-eps, -eps, 1+eps, 1+eps, 1+eps};
fz0() = Surface In BoundingBox{-eps, -eps, -eps, 1+eps, 1+eps,  eps};
fz1() = Surface In BoundingBox{-eps, -eps, 1-eps, 1+eps, 1+eps, 1+eps};
Physical Surface("x0", 21) = {fx0()};
Physical Surface("x1", 22) = {fx1()};
Physical Surface("y0", 23) = {fy0()};
Physical Surface("y1", 24) = {fy1()};
Physical Surface("z0", 25) = {fz0()};
Physical Surface("z1", 26) = {fz1()};
Physical Volume("volume", 14) = {1};

Transfinite Curve {3, 4, 2, 1, 5, 6, 7, 8, 9, 10, 11, 12} = N + 1 Using Progression 1;
Transfinite Surface {1,2,3,4,5,6};
If (hexa)
  Recombine Surface {1,2,3,4,5,6};
  Recombine Volume {1};
EndIf
Transfinite Volume {1};
