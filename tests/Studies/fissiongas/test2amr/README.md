# test2amr — AMR variant of test2

Build SLOTH with `SLOTH_USE_VORO=ON` (or pass `--voro=<install-prefix>` to `envSloth.sh`), then
build `FissionGas2Dtest2amr` and run `ctest -R FissionGas2Dtest2amr` from the build directory.
The Allen–Cahn order parameters drive pre-refinement and refinement during time stepping.
The vacancy and gas chemical potentials share the mesh and are transferred when it changes.
After pre-refinement, the timestep history is initialized from the reprojected fields.
