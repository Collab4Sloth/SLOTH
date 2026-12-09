# test3sym — Half-cell symmetry for the 3D hexagonal polycrystal

This case has its own driver and mesh scripts; its coefficients are those of
[`test3`](../test3/README.md) (`../generate_coefficients.py -ng 4 --preset aagesen`). It keeps
`0 ≤ x ≤ Lx/2` and cuts along the yz plane at `x = Lx/2`. Both x faces have zero normal flux
for the order parameters and chemical potentials. The original x-periodic cell, when reflected
about its middle, also has a reflection plane at `x = 0`. The y and z faces remain periodic.

All four grain labels are preserved by the reflection. The original `test3` grain-face bubbles
are random, so `test3sym` draws mirror pairs instead. The default 23 full-cell grain-face
bubbles become 11 pairs and one bubble centered on the cut. The triple lines and their two
bubbles per line already come in mirror pairs. `-ngb` specifies the **full-cell** count; the
half-cell has one bubble per pair and half of any bubble centered on the cut.
Reflecting the result reconstructs the full-cell solution for these mirrored seeds.

## Build and run

Configure SLOTH with `gmsh` on `PATH` (or set `TEST3SYM_GMSH` to its executable path in CMake).
Building the target generates `hex_sym.msh` in the build tree. At the same nominal 40 nm mesh
size, the half-cell has about 21,000 tetrahedra versus 41,328 in the supplied full mesh.

From the repository root, with SLOTH configured in `build/`:

```bash
cmake --build build --target FissionGas3Dtest3sym -j 4
(cd build && ctest -R '^FissionGas3Dtest3sym$' --output-on-failure)
```

CTest runs one fixed-mesh timestep. To check pre-refinement and run one AMR timestep from a fresh
output directory:

```bash
case_dir="$PWD/build/tests/Studies/fissiongas/test3sym"
run_dir=$(mktemp -d)
cd "$run_dir"
mpirun -np 8 "$case_dir/FissionGas3Dtest3sym" -m "$case_dir/hex_sym.msh" \
  -amr -elm_amr 1 -erm_amr 0.03 -t 1 -dtmin 1 -dtmax 1 -freq 1 -v
```

To generate the mesh manually from the repository root:

```bash
src="$PWD/tests/Studies/fissiongas/test3sym"
cd "$(mktemp -d)"
python3 "$src/make_hex_geo.py"
gmsh hex_sym.geo -2 -format msh2 -setnumber Mesh.SaveAll 1 -o hex_sym_raw.msh
python3 "$src/finalize_mesh.py"
```

For custom geometry, use matching `--layout` and `--a` options in both scripts. Set `--lz`
and `--nz` at the extrusion step. In the simulation, `-lx` is the full-cell length (twice
the mesh width); `-ly` and `-lz` are the mesh lengths.

The output is in `Saves/Hex3DSym/`. Multiply half-cell integral quantities by two for the
reflected full cell; averages already use the half-cell volume.
