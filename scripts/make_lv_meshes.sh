#!/usr/bin/env bash
# Generate the gmsh ventricle meshes of [MOX] Sec. 5 (h = 1.0, 0.7, 0.5 cm)
# from mesh/lv.geo and convert each to VTK for ParaView (ParaView does not read gmsh
# .msh files: it picks the Fluent reader).
#
# Usage (from anywhere, outside the container):
#   scripts/make_lv_meshes.sh            # h = 10, 7, 5 mm
#   scripts/make_lv_meshes.sh 7          # only h = 7 mm
#   GMSH=/path/to/gmsh scripts/make_lv_meshes.sh
#
# Output (not committed, see .gitignore):
#   mesh/lv-hXX.msh   for the solver (GridIn::read_msh)
#   mesh/lv-hXX.vtk   for ParaView; the cell array CellEntityIds holds the gmsh tags
#                     (tetrahedra: 1 myocardium; triangles: 1 endo, 2 epi, 3 base)
#   mesh/lv-hXX.log   gmsh output
#
# Optional check of a mesh against the exact geometry (tags, volumes, apex, quality):
#   python3 scripts/check_lv_mesh.py mesh/lv-h07.msh
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GMSH="${GMSH:-$(command -v gmsh || echo "$HOME/Downloads/gmsh-5.0.0-Linux64/bin/gmsh")}"
[[ -x "$GMSH" ]] || { echo "gmsh not found: set GMSH=/path/to/gmsh" >&2; exit 1; }

sizes=("$@")
[[ ${#sizes[@]} -gt 0 ]] || sizes=(10 7 5)

for h in "${sizes[@]}"; do
  out="$here/mesh/lv-h$(printf '%02d' "$h").msh"
  rm -f "$out"
  echo "== h = $h mm -> $out"
  "$GMSH" "$here/mesh/lv.geo" -3 -setnumber h "$h" -o "$out" > "${out%.msh}.log" 2>&1 || true
  if [[ ! -s "$out" ]] || grep -q "^Error" "${out%.msh}.log"; then
    grep "^Error" "${out%.msh}.log" >&2 || true
    echo "gmsh failed, see ${out%.msh}.log" >&2
    rm -f "$out"
    exit 1
  fi
  echo "  mesh file:     $out"

  vtk="${out%.msh}.vtk"
  rm -f "$vtk"
  "$GMSH" "$out" -save -o "$vtk" >> "${out%.msh}.log" 2>&1 || true
  if [[ ! -s "$vtk" ]]; then
    echo "VTK conversion failed, see ${out%.msh}.log" >&2
    exit 1
  fi
  echo "  ParaView file: $vtk"
done
