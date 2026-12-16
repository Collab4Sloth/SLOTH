# test3sym — Half-cell symmetry for the 3D hexagonal polycrystal

This case has its own driver; its coefficients are those of
[`test3`](../test3/README.md) (`../generate_coefficients.py -ng 4 --preset aagesen`). It keeps
`0 ≤ x ≤ Lx/2` and cuts along the yz plane at `x = Lx/2`. Both x faces have zero normal flux
for the order parameters and chemical potentials. The original x-periodic cell, when reflected
about its middle, also has a reflection plane at `x = 0`. The y and z faces remain periodic.

All four grain labels are preserved by the reflection. The original `test3` grain-face bubbles
are random, so `test3sym` draws mirror pairs instead. The default 23 full-cell grain-face
bubbles become 11 pairs and one bubble centered on the cut. The triple lines and their two
bubbles per line already come in mirror pairs. `-ngb` (N_GB, bubbles per µm²) and `-ntj` (N_TJ,
bubbles per µm) are the densities of `test3`, applied to the **full cell** (N_GB = 20 gives
23 bubbles); the half-cell has one bubble per pair and half of any bubble centered on the cut. The bubbles are
placed by the microstructure generator of SLOTH with the mirror plane `x = 0` (and so `x = Lx/2`
by periodicity), on the honeycomb of [`../common/Honeycomb.hpp`](../common/Honeycomb.hpp).
Reflecting the result reconstructs the full-cell solution for these mirrored seeds.

## Build and run

The mesh is a box `[0, Lx/2] × [0, Ly] × [0, Lz]` of hexahedra built by SLOTH, periodic in y and
z, of size `-dx` (30 nm by default). The grains are initial fields of the ideal honeycomb (see
[`test3`](../test3/README.md)).

From the repository root, with SLOTH configured in `build/` with `-DFISSIONGAS_3D_TESTS=ON` (otherwise
the executable is built but the run is not registered with CTest):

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
mpirun -np 8 "$case_dir/FissionGas3Dtest3sym" \
  -amr -elm_amr 1 -erm_amr 0.03 -t 1 -dtmin 1 -dtmax 1 -freq 1 -v
```

In the simulation, `-lx` is the full-cell length (twice the box width); `-ly` and `-lz` are the
box lengths.

The output is in `Saves/Hex3DSym/`. Multiply half-cell integral quantities by two for the
reflected full cell; averages already use the half-cell volume.

## Monolithic scheme

`-mono` (with `-fi`, fully implicit free energy) solves the order parameters and the two
chemical potentials in one Newton (implicit Euler, exact conservation of the species up to the
source, see `../common/FissionGasMonolithic.hpp`). The AMR is driven by the order parameters, the
chemical potentials are transferred. Outputs go to `SavesMono/...`, with the inventories in the
columns `rho_v_integral` and `rho_g_integral` of `time_specialized.csv`. The default remains the
staged scheme (`-staged`), used by the CTest references.
