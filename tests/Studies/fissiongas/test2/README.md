# test2 — Voro++ polycrystal at the scale of Kim et al.

This builds the 2D periodic polycrystal with the microstructure generator of SLOTH
(`kernel/include/PreProcessing`), the grain boundaries being computed by **Voro++**
(`SLOTH_USE_VORO=ON`). The grain centroids are fixed (or drawn from `-seed`, see below).
The default follows the 1800 K comparison of
Kim et al., *Materials Theory* 6:7 (2022), Figs. 3–4:

- periodic **20 × 20 µm** box,
- **5 grains** (`NB_GRAINS`; the coefficients are generated for five grains by `../generate_coefficients.py -ng 5 --preset kim`),
- **14 bubbles** of radius **730 nm** sampled on the Voro++ grain-boundary segments,
- diffuse interface **480 nm**, element size **160 nm**.

`Tessellation` holds the periodic Voronoi tessellation of the centroids and `compute_topology`
its grain-boundary segments (Voro++ in a thin layer: the vertical faces between distinct grains
project to the 2D grain boundaries). `Bubbles::place` samples the bubbles uniformly along those
segments with the portable generator of the kernel (seed 2019, same numbers on every platform),
rejecting overlaps across periodic seams. `Microstructure` gives the initial fields: tanh profile
of the signed distance to the Voronoi bisectors for each grain, times `1 - eta_b`, and tanh union
of disks for the bubbles.

Options of the run:

- `-amr` (default) / `-noamr`: Kelly AMR driven by the Allen–Cahn order parameters (pre-refinement,
  then refinement during time stepping; `-elm_amr`, `-erm_amr`) or fixed mesh. The vacancy and gas
  chemical potentials share the mesh and are transferred when it changes. The pre-refinement
  reprojects the initial fields and resets their time history. Outputs go to
  `Saves/KimVoroAMR` or `Saves/KimVoro`.
- `-mono` / `-staged` (default): monolithic scheme (order parameters and chemical potentials in
  one Newton, implicit Euler, exact conservation of the species up to the source; requires the
  fully implicit free energy `-fi`) or staged scheme (CTest references). The AMR is driven by the
  order parameters in both cases. Outputs of the monolithic scheme go to `SavesMono/...`, with the
  inventories in the columns `rho_v_integral` and `rho_g_integral`.
- `-seed N`: grain centroids drawn uniformly with the seed `N` (`Tessellation::random`, portable
  generator) instead of the fixed centroids of the reference (default, negative seed).

Build SLOTH with `SLOTH_USE_VORO=ON` (or pass `--voro=<install-prefix>` to `envSloth.sh`), then run
from the build directory:

```bash
ctest -R '^FissionGas2Dtest2$'
```
