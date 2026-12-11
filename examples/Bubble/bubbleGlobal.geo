// Unit square with an immersed local region - GLOBAL model
//
// The square [0,1]x[0,1] is divided in 3x3 blocks by the lines x = x1, x = x2,
// y = y1 and y = y2. The central block [x1,x2]x[y1,y2] is the overlapping region,
// covered by the local model (bubbleLocal.geo).
//
// Parameters (set by BubbleConvergence.cpp with gmsh -setnumber <name> <value>):
//   x1, x2, y1, y2 : bounds of the overlapping region
//   nx0, nx1, nx2  : number of elements of the blocks along x (0 <= x <= x1,
//                    x1 <= x <= x2, x2 <= x <= 1)
//   ny0, ny1, ny2  : the same along y
// BubbleConvergence.cpp chooses the numbers of elements so that every element has
// size h = 1/eG, which makes the local mesh nested in the global one.
//
// Physical groups (material ids used by BubbleConvergence.cpp):
//   1 : global domain (not overlapped)
//   2 : overlapping region (covered by the local model)
//   3 : outer boundary (homogeneous Dirichlet)

DefineConstant[ x1 = {0.25, Name "Parameters/x1"}, x2 = {0.75, Name "Parameters/x2"},
                y1 = {0.25, Name "Parameters/y1"}, y2 = {0.75, Name "Parameters/y2"},
                nx0 = {1, Name "Parameters/nx0"}, nx1 = {2, Name "Parameters/nx1"}, nx2 = {1, Name "Parameters/nx2"},
                ny0 = {1, Name "Parameters/ny0"}, ny1 = {2, Name "Parameters/ny1"}, ny2 = {1, Name "Parameters/ny2"} ];

xs[] = {0, x1, x2, 1};
ys[] = {0, y1, y2, 1};
nx[] = {nx0, nx1, nx2};
ny[] = {ny0, ny1, ny2};

// Points: P(i,j) = 1 + i + 4*j, i, j = 0..3
For j In {0:3}
  For i In {0:3}
    Point(1 + i + 4*j) = {xs[i], ys[j], 0, 0};
  EndFor
EndFor

// Horizontal lines: H(i,j) = 1 + i + 3*j, from P(i,j) to P(i+1,j), i = 0..2, j = 0..3
For j In {0:3}
  For i In {0:2}
    Line(1 + i + 3*j) = {1 + i + 4*j, 2 + i + 4*j};
    Transfinite Curve{1 + i + 3*j} = nx[i] + 1;
  EndFor
EndFor

// Vertical lines: V(i,j) = 13 + i + 4*j, from P(i,j) to P(i,j+1), i = 0..3, j = 0..2
For j In {0:2}
  For i In {0:3}
    Line(13 + i + 4*j) = {1 + i + 4*j, 5 + i + 4*j};
    Transfinite Curve{13 + i + 4*j} = ny[j] + 1;
  EndFor
EndFor

// Blocks: B(i,j) = 1 + i + 3*j, i, j = 0..2
For j In {0:2}
  For i In {0:2}
    Curve Loop(1 + i + 3*j) = {1 + i + 3*j, 14 + i + 4*j, -(4 + i + 3*j), -(13 + i + 4*j)};
    Plane Surface(1 + i + 3*j) = {1 + i + 3*j};
    Transfinite Surface{1 + i + 3*j};
    Recombine Surface{1 + i + 3*j};
  EndFor
EndFor

// Physical groups
Physical Surface("Dominio Global", 1) = {1, 2, 3, 4, 6, 7, 8, 9};
Physical Surface("Dominio Local", 2) = {5};
Physical Line("Contorno", 3) = {1, 2, 3, 10, 11, 12, 13, 17, 21, 16, 20, 24};
