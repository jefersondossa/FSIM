// CUBO [0,1]x[0,1]x[0,1]
// Parameters can be overridden from the command line, e.g.:
//   gmsh cubo.geo -3 -order 2 -setnumber N 4 -setnumber hexa 0 -o cubo.msh
SetFactory("OpenCASCADE");
DefineConstant[ N = 4 ];     // number of divisions per edge
DefineConstant[ hexa = 0 ];  // 1: hexahedra, 0: tetrahedra

Box(1) = {0, 0, 0, 1, 1, 1};
Physical Surface("face", 13) = {6, 2, 5, 1, 4, 3};
Physical Volume("volume", 14) = {1};
Transfinite Curve {3, 4, 2, 1, 5, 6, 7, 8, 9, 10, 11, 12} = N + 1 Using Progression 1;
Transfinite Surface {1,2,3,4,5,6};
If (hexa)
  Recombine Surface {1,2,3,4,5,6};
  Recombine Volume {1};
EndIf
Transfinite Volume {1};
