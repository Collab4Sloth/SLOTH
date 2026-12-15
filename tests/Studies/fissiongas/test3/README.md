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

CTest clears the case's previous `Saves/` directory, and runs two
steps on 2 MPI ranks (registered only when CMake is configured with `-DFISSIONGAS_3D_TESTS=ON`) with AMR disabled (`-noamr -t 10 -dtmin 5 -dtmax 5`). It checks the mean
bubble order parameter and gas density against `ref/`, with relative tolerances of 0.01% and 1%,
respectively.

To check pre-refinement and the first timestep, run the following from the
repository root. Manual runs use a fresh directory because the CSV files are appended to.

```bash
case_dir="$PWD/build/tests/Studies/fissiongas/test3"
run_dir=$(mktemp -d)
cd "$run_dir"
mpirun -np 12 "$case_dir/FissionGas3Dtest3" \
  -amr -elm_amr 1 -erm_amr 0.03 -t 1 -dtmin 1 -dtmax 1 -freq 1 -v
```

## Initial conditions

The cell is approximately 1039.23 × 1200 × 280 nm. The hexagon edge-to-edge distance is 600 nm,
giving a circumradius of about 346.41 nm. The seeds follow Section 3.1 of Aagesen et al., with
their densities N_GB and N_TJ (same options and meaning in [`test4`](../test4/README.md)):

| Option | Default | Initial bubble configuration |
| --- | ---: | --- |
| `-ngb` | 20 | N_GB, bubbles per µm² of grain face, sampled uniformly before overlap rejection: 23 bubbles on the 1.164 µm² of the cell |
| `-ntj` | 7.14 | N_TJ, bubbles per µm of triple line: round(N_TJ Lz) = 2 evenly spaced bubbles per line, centers at z = 70 and 210 nm |
| `-r` | 44 | Radius of every initial sphere, in nm |

The honeycomb and its grain faces and triple lines are filled by hand in
[`../common/Honeycomb.hpp`](../common/Honeycomb.hpp) (no Voro++ needed). The microstructure
generator of SLOTH (`kernel/include/PreProcessing`) places the bubbles on it with a portable fixed
seed (same numbers on every rank and platform) and gives the initial fields. The diffuse profile
uses the distance to the nearest center, including across periodic seams. Initialization fails
if the requested bubbles cannot be placed without overlap.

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

The mesh is a periodic box of hexahedra built by SLOTH (`InlineSquareWithHexaedres` with the
translations of the cell), of size `-dx` (30 nm by default). The grains are not meshed: the
initial grain fields are diffuse profiles (width 30 nm) of the signed distance to the hexagons of
each grain of the ideal honeycomb, periodic and defined everywhere, so that they do not depend on
the MPI partition (grain numbering of `../common/Honeycomb.hpp`). Set `-lx`, `-ly`, and `-lz` for a custom
box, with `Ly = 2√3 Lx / 3`. `-layout center` places a full grain in the middle of the box,
`corner` a grain center at a corner.

## Output

`Saves/Hex3D/Hex3D.pvd` indexes the VTU series for `eta_g1`–`eta_g4`, `eta_b`, `h_m`, `h_b`,
`mu_v`, and `mu_g`. Use `-freq` to set the number of timesteps between field saves. The
`OrderParameters`, `MuVac`, and `MuGas` problems each write a `*_time_specialized.csv` table
under `Saves/Hex3D/`.

[aagesen]: https://www.sciencedirect.com/science/article/pii/S0927025619300229

## Monolithic scheme

`-mono` (with `-fi`, fully implicit free energy) solves the order parameters and the two
chemical potentials in one Newton (implicit Euler, exact conservation of the species up to the
source, see `../common/FissionGasMonolithic.hpp`). The AMR is driven by the order parameters, the
chemical potentials are transferred. Outputs go to `SavesMono/...`, with the inventories in the
columns `rho_v_integral` and `rho_g_integral` of `time_specialized.csv`. The default remains the
staged scheme (`-staged`), used by the CTest references.
