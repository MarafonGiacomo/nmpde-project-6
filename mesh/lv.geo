// Idealized left ventricle from paper 2 section 5:
// Formulas used.
//
// x = d sinh(xi) sin(theta) cos(phi),
// y = d sinh(xi) sin(theta) sin(phi),
// z = d cosh(xi) cos(theta),
// d = 29.1 mm, xi in [0.6, 1.02],
// cut by the base plane z = 11.9 mm.
// Every surface xi = const is the spheroid
// (x^2 + y^2)/rs^2 + z^2/rl^2 = 1 with rs = d sinh(xi), rl = d cosh(xi)
// Lengths in mm.
//
// Mesh: linear tetrahedra
//
// characteristic size h = 10, 7, 5 mm ([MOX]: h = 1.0, 0.7, 0.5 cm).
//
// Usage (from the project folder):
//   gmsh mesh/lv.geo -3 -setnumber h 7 -o mesh/lv-h07.msh
// or all three at once: scripts/make_lv_meshes.sh
//
// Tags (deal.II boundary_id = gmsh physical surface tag):
//   1 endocardium (pressure),
//   2 epicardium (springs),
//   3 base (d.n = 0),
//   physical volume 1 = myocardium (deal.II material_id).

SetFactory("OpenCASCADE");

DefineConstant[ h = {7, Name "Mesh size h (mm)"} ];

d      = 29.1;   // focal length (mm)
xi_endo = 0.6;
xi_epi  = 1.02;
z_base  = 11.9;  // base plane (mm)

rs_endo = d * Sinh(xi_endo);
rl_endo = d * Cosh(xi_endo);
rs_epi  = d * Sinh(xi_epi);
rl_epi  = d * Cosh(xi_epi);

// Full spheroids: unit spheres stretched along the axes.
Sphere(1) = {0, 0, 0, 1};
Dilate {{0, 0, 0}, {rs_epi, rs_epi, rl_epi}} { Volume{1}; }
Sphere(2) = {0, 0, 0, 1};
Dilate {{0, 0, 0}, {rs_endo, rs_endo, rl_endo}} { Volume{2}; }

// Everything above the base plane is removed.
L = 2 * rl_epi;
Box(3) = {-L, -L, z_base, 2 * L, 2 * L, L};

// Wall = outer spheroid - inner spheroid - cap above the base.
BooleanDifference(10) = { Volume{1}; Delete; }{ Volume{2, 3}; Delete; };

// Identify the three boundary surfaces. The x, y extents of the OCC bounding
// boxes of the stretched spheres are loose, but the lowest point zmin is exact:
// the base is the flat surface, and of the two curved ones the endocardium is
// the higher one (zmin = -rl_endo > -rl_epi).
base[] = {};  endo[] = {};  epi[] = {};
all[] = Boundary{ Volume{10}; };
z_mid = -0.5 * (rl_endo + rl_epi);
For k In {0 : #all[] - 1}
  bbx[] = BoundingBox Surface{ all[k] };
  If (Fabs(bbx[5] - bbx[2]) < 1e-3)
    base[] += all[k];
  ElseIf (bbx[2] > z_mid)
    endo[] += all[k];
  Else
    epi[] += all[k];
  EndIf
EndFor

If (#base[] != 1 || #endo[] != 1 || #epi[] != 1)
  Error("Surface identification failed: base %g, endo %g, epi %g",
        #base[], #endo[], #epi[]);
  Exit;
EndIf

Physical Surface("endocardium", 1) = endo[];
Physical Surface("epicardium", 2)  = epi[];
Physical Surface("base", 3)        = base[];
Physical Volume("myocardium", 1)   = {10};

Mesh.MeshSizeMax = h;
Mesh.MeshSizeMin = h / 2;
Mesh.MeshSizeFromCurvature = 0;
Mesh.ElementOrder = 1;        // linear tetrahedra; the P2 basis is in deal.II
Mesh.Optimize = 1;
Mesh.MshFileVersion = 4.1;
Mesh.Binary = 0;
