// PLACA [0,1]x[0,1]
// Parameters can be overridden from the command line, e.g.:
//   gmsh placa.geo -2 -order 2 -setnumber N 8 -setnumber quad 1 -o placa.msh
DefineConstant[ N = 1 ];     // number of divisions per side
DefineConstant[ quad = 1 ];  // 1: quadrilaterals, 0: triangles

// PONTOS
Point(1) = {0, 0, 0, 1.0/N};
Point(2) = {1, 0, 0, 1.0/N};
Point(3) = {1, 1, 0, 1.0/N};
Point(4) = {0, 1, 0, 1.0/N};

// LINHAS
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

// PHYSICAL GROUPS
Curve Loop(1) = {4, 1, 2, 3};
Plane Surface(1) = {1};
Physical Surface("superficie", 6) = {1};
Physical Curve("linha_1", 9) = {1};
Physical Curve("linha_2", 10) = {2};
Physical Curve("linha_3", 11) = {3};
Physical Curve("linha_4", 12) = {4};

// OUTROS
Transfinite Curve {3, 4, 2, 1} = N + 1 Using Progression 1;
Transfinite Surface {1};
If (quad)
  Recombine Surface {1};
EndIf
