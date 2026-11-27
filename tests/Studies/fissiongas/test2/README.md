# test2 — Voro++ polycrystal at the scale of Kim et al.

This builds the 2D periodic polycrystal directly with the **Voro++** library linked into
SLOTH (`SLOTH_USE_VORO=ON`). Grain centroids are generated deterministically from `-seed`
(default 2019). The default follows the 1800 K comparison of
Kim et al., *Materials Theory* 6:7 (2022), Figs. 3–4:

- periodic **20 × 20 µm** box,
- **5 grains** (`NB_GRAINS`; the fixed `coefficients.json` is generated for five grains),
- **14 bubbles** of radius **730 nm** sampled on the Voro++ grain-boundary segments,
- diffuse interface **480 nm**, element size **160 nm**.

Voro++ uses a thin periodic container; the vertical faces between distinct grains project to
2D grain-boundary edges. Bubbles are sampled along those edges with a fixed RNG, rejecting
overlaps across periodic seams. The grain fields are initialized from the signed distance to
the Voronoi bisectors; the bubble field is a tanh union of disks.

Run from the build directory with Voro++ enabled:

```bash
ctest -R '^FissionGas2Dtest2$'
```
