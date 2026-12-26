# nmpde-projects
### Organizing the source code
Please place all your sources into the `src` folder.

Binary files must not be uploaded to the repository (including executables).

Mesh files should not be uploaded to the repository. If applicable, upload `gmsh` scripts with suitable instructions to generate the meshes (and ideally a Makefile that runs those instructions). If not applicable, consider uploading the meshes to a different file sharing service, and providing a download link as part of the building and running instructions.

### Generating the meshes
The idealized left ventricle (geometry of Barbarotta et al. 2018, Sec. 5: truncated prolate spheroid, linear tetrahedra) is described by the gmsh script `mesh/lv.geo`. The `.msh` files are not in the repository: generate them with gmsh (tested with gmsh 5.0.0), outside the container, from the project folder:
```bash
$ scripts/make_lv_meshes.sh
```
This writes, for the mesh sizes h = 10, 7, 5 mm:
- `mesh/lv-h10.msh`, `mesh/lv-h07.msh`, `mesh/lv-h05.msh`: read by the program;
- `mesh/lv-h10.vtk`, `mesh/lv-h07.vtk`, `mesh/lv-h05.vtk`: for ParaView (it cannot open the `.msh` files);

`scripts/make_lv_meshes.sh 7` makes only h = 7 mm. The script uses `gmsh` from the `PATH`;
otherwise set its location, e.g.
```bash
$ GMSH=~/Downloads/gmsh-5.0.0-Linux64/bin/gmsh scripts/make_lv_meshes.sh
```
Without the script, one mesh with plain gmsh:
```bash
$ gmsh mesh/lv.geo -3 -setnumber h 7 -o mesh/lv-h07.msh
```
Boundary tags (gmsh physical surfaces = deal.II boundary ids): 1 endocardium, 2 epicardium,
3 base; volume tag 1 myocardium.

### Compiling
To build the executable, make sure you have loaded the needed modules with
```bash
$ module load gcc-glibc dealii
```
Then run the following commands:
```bash
$ mkdir build
$ cd build
$ cmake ..
$ make
```

### Running
The executable will be created in `build`. From `build`, run
```bash
$ ./cardiac_mesh box
$ ./cardiac_mesh lv
```
- `box` (also the default, without argument): test slab [0,10]x[0,4]x[0,2] with 10x4x2 hexahedra, built in the code; Q2 elements.
- `lv`: the left ventricle, read from `../mesh/lv-h07.msh` (path set in `src/main.cpp`; generate the mesh first, see above); tetrahedra, P2 elements (`FE_SimplexP`, `QGaussSimplex`).

Both write `cardiac_mesh.vtk` (the mesh as read by deal.II) and `sparsity_pattern.svg` in the current directory.
