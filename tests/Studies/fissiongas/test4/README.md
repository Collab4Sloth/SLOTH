# test4 — Fission gas bubbles in a random 3D Voronoi polycrystal

Same model, parameters and coefficients as [`test3`](../test3/README.md) (Aagesen et al.,
*Comput. Mater. Sci.* 161 (2019) 35–45, `../generate_coefficients.py -ng 8 --preset aagesen`), on a
random periodic polycrystal instead of the extruded honeycomb. The grains are general polyhedra:
grain faces of all orientations, a connected network of triple lines, and corners (quadruple
points) where four grains meet, absent from `test3`. The case is the starting point for bubbles
at the corners, for the interconnection of bubbles along the triple-line network, and for a later
coupling with fracture mechanics.

## Microstructure

Built by the generator of SLOTH (`kernel/include/PreProcessing`), which needs Voro++
(`SLOTH_USE_VORO=ON`):

- 8 grains (`NB_GRAINS`, fixed by the coefficients) from random seeds in a periodic cube
  (`Tessellation::random`, portable random numbers): `-L` (1200 nm), `-seed` (2026), `-dmin`
  (300 nm, minimal distance between seeds);
- grain faces, triple lines and corners from Voro++ (`compute_topology`);
- bubbles placed without overlap, periodic images included, first on the corners (`-nc`, 4), then
  on the triple lines (`-ntj`, 4 per µm of line, about one per line), then on the grain faces
  (`-ngb`, 20 per µm², as in `test3`); `-ngb` and `-ntj` are the densities N_GB and N_TJ of
  Aagesen et al., with the same meaning as in `test3` and `test3sym`; radius `-r` (44 nm), lognormal with standard deviation
  `-rsd` if positive;
- initial fields as a partition of unity (diffuse interface 30 nm).

The random seeds can be replaced by the seeds of an external CSV file (`-csv <file>`,
`Tessellation::from_external_csv`): the box lengths on the first line (equal to `-L`), then one
sphere per line, `x , y , z , r , phase`, coordinates relative to the box origin, Laguerre weight
r². The file must give `NB_GRAINS` grains. `seeds_test4.csv`, copied to the build directory, holds
the default random seeds (Voronoi, r = 0): `-csv seeds_test4.csv` gives the same microstructure
as the default run.

With the default seed, the cube holds 63 grain faces, 110 triple lines (27.6 µm) and 55 corners:
166 face, 111 triple-line and 4 corner bubbles, about 5.8 % of the volume (about 4 % in `test3`).
The density of `test3` on the triple lines (7.14 per µm) cannot be reached here: `test3` puts two
bubbles at fixed places on each of its 8 lines, whereas the random placement on the short lines
(about 250 nm) of a 3D network jams near 5 per µm with a radius of 44 nm.

The run writes `microstructure_seeds.txt`, `microstructure_bubbles.txt` and
`microstructure_boundaries.vtk` (grain faces, triple lines and corners, for ParaView). From the
build directory of the case:

```bash
python3 ../../../../../scripts/plot_microstructure.py microstructure_seeds.txt --box 1200 1200 1200 \
  --bubbles microstructure_bubbles.txt --slice 300 600 900 -o micro.png --render view.png
```

## Build and run

```bash
cmake --build build --target FissionGas3Dtest4 -j 4
cd build/tests/Studies/fissiongas/test4
mpirun -np 4 ./FissionGas3Dtest4 -noamr -t 100 -dtmin 5 -dtmax 50 < /dev/null
```

The mesh is a periodic cube of hexahedra of size `-dx` (30 nm by default, 40³ elements). Use
`-mono -fi` for the monolithic scheme, `-amr` for adaptive refinement, as in `test3`.

## CTest

Registered only with `-DFISSIONGAS_3D_TESTS=ON`: one step on 2 ranks on a coarse mesh
(`-noamr -dx 80`), staged and monolithic, without reference (smoke test). The coarse mesh does not
resolve the interfaces; it only checks that the case runs.
