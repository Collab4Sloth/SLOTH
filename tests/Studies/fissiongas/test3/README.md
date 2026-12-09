# test3 — Fission gas bubbles in a 3D hexagonal polycrystal

Four uniform hexagonal grains are extruded in the z direction and made periodic in all three
directions, following Fig. 3 of [Aagesen et al., *Comput. Mater. Sci.* 161 (2019), 35–45][aagesen].
Grain boundaries are vertical faces, and triple junctions are vertical lines where three grains meet.
[`test3sym`](../test3sym/README.md) uses half this cell with reflection-symmetric initial bubbles.

Three staggered problems solve for the Allen–Cahn order parameters and the chemical potentials of
vacancies and gas. `../generate_coefficients.py -ng 4 --preset aagesen` defines the four-grain thermodynamics using the parameters
of Aagesen et al. (Table 1) with a common free-energy curvature of 2.57 × 10⁹ J/m³ from
D.-U. Kim et al., *Mater. Theory* 6 (2022), 7. The simulation uses nm for length, 0.1 s for time,
and 64 × 10⁹ J/m³ for energy density.

## Build and run

From the repository root, using an existing SLOTH build configured in `build/`:

```bash
cmake --build build --target FissionGas3Dtest3 -j 4
(cd build && ctest -R '^(FissionGas3Dtest3|CompareFissionGas3Dtest3(Gas)?)$' --output-on-failure)
```

CTest uses the supplied `hex.msh`, clears the case's previous `Saves/` directory, and runs ten
steps on 12 MPI ranks (registered only on a machine with at least 12 cores) with AMR disabled (`-noamr -t 50 -dtmin 5 -dtmax 5`). It checks the mean
bubble order parameter and gas density against `ref/`, with relative tolerances of 0.01% and 1%,
respectively.

To check pre-refinement and the first timestep on the supplied mesh, run the following from the
repository root. Manual runs use a fresh directory because the CSV files are appended to.

```bash
case_dir="$PWD/build/tests/Studies/fissiongas/test3"
run_dir=$(mktemp -d)
cd "$run_dir"
mpirun -np 12 "$case_dir/FissionGas3Dtest3" -m "$case_dir/hex.msh" \
  -amr -elm_amr 1 -erm_amr 0.03 -t 1 -dtmin 1 -dtmax 1 -freq 1 -v
```

## Initial conditions

The cell is approximately 1039.23 × 1200 × 280 nm. The hexagon edge-to-edge distance is 600 nm,
giving a circumradius of about 346.41 nm. The seeds follow Section 3.1 of Aagesen et al.:

| Option | Default | Initial bubble configuration |
| --- | ---: | --- |
| `-ngb` | 23 | Grain-face bubbles, sampled uniformly before overlap rejection (about 20 per µm² of grain boundary) |
| `-ntj` | 2 | Bubbles per triple line, with eight lines and centers at z = 70 and 210 nm |
| `-r` | 44 | Radius of every initial sphere, in nm |

The driver places bubbles on the analytic honeycomb using a fixed random seed. The diffuse
profile uses the distance to the nearest center, including across periodic seams. Initialization
fails if the requested bubbles cannot be placed without overlap.

## Adaptive mesh refinement

AMR is enabled by default. The Allen–Cahn order parameters drive up to three pre-refinement
passes and subsequent refinement during time stepping. The chemical potentials share the mesh.
The coupling applies the pre-refinement to the initial condition: each pass reprojects the
initial fields on the new mesh and resets their whole time history, so the change in projection
cannot appear as a phase-change source.

The local error threshold is set by `-erm_amr` (default `1e-4`), and `-elm_amr` sets the maximum
refinement depth (default 2). Two levels take an element from about 40 nm to about 10 nm. Use
`-noamr` for a fixed-mesh run.

## Mesh and custom geometry

CMake copies the supplied `hex.msh` into the build directory for this case. The base mesh has
41,328 tetrahedra, generated with a target size of 40 nm and seven extrusion layers.

`generate_mesh.sh` regenerates the mesh in the source case directory:

1. `make_hex_geo.py` clips the honeycomb to `[0, 3a] × [0, 2√3a]`, with `a` the hexagon
   circumradius, pairs opposite edges with `Periodic Line`, and extrudes the cell in z. The
   honeycomb geometry is shared with `test3sym` in `../hex_cell.py`.
2. Gmsh produces a conforming tetrahedral mesh in MSH 2.2 format.
3. `finalize_mesh.py` tags the four grain volumes (`grain_1` through `grain_4`) and the box surface
   (`box`). It checks conformity and appends `$Periodic` after `$Elements` so MFEM 4.9 applies
   the node pairs in x, y, and z after reading the elements.

For a custom mesh, set `-m`, `-lx`, `-ly`, and `-lz` to match a box starting at the origin,
with `Ly = 2√3 Lx / 3`. The executable checks the dimensions against the mesh. Pass the same
`-layout` as the scripts' `--layout`: `center` places a full grain in the middle of the box,
while `corner` places a grain center at a corner. Use `-np` with a nonperiodic mesh for zero
flux at the box faces.

## Output

`Saves/Hex3D/Hex3D.pvd` indexes the VTU series for `eta_g1`–`eta_g4`, `eta_b`, `h_m`, `h_b`,
`mu_v`, and `mu_g`. Use `-freq` to set the number of timesteps between field saves. The
`OrderParameters`, `MuVac`, and `MuGas` problems each write a `*_time_specialized.csv` table
under `Saves/Hex3D/`.

[aagesen]: https://www.sciencedirect.com/science/article/pii/S0927025619300229
