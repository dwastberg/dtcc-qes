# OpenFOAM reference cases for dtcc-qes

Steady-RANS reference cases for checking and improving dtcc-qes. They run on a separate machine with
openfoam.com (ESI) and need nothing else from this repository: each case folder plus `common/` is
self-contained. Copy the whole `openfoam/` folder.

| Case | Runs | Cells (3D) | Solver time, 14 cores (measured; 05 estimated) | What it establishes |
|---|---|---|---|---|
| `01_empty_domain` | 12 two-dimensional runs: {AIJ tunnel profile, log profile} × {realizable k-ε, k-ω SST} × {2, 1, 2/3 m} | 5–21 k (2D) | 17 min total | Whether the approach flow (U, k, ε/ω) survives the fetch to the building, and the incident profile the building actually sees |
| `02_case_a_0deg_mesh` | AIJ Case A at 0°, realizable k-ε, meshes with 2, 1 and 2/3 m cells | 0.35 M, 1.4 M, 3.4 M | 2.4 h total | OpenFOAM against the AIJ wind-tunnel data; mesh uncertainty; RANS at the dtcc-qes resolution; full fields for the dtcc-qes comparison |
| `03_case_a_0deg_sst` | As 02 with k-ω SST | 0.35 M, 1.4 M, 3.4 M | 2.2 h total | Closure uncertainty band; with 02, a closure × mesh matrix |
| `04_case_a_45deg` | Case A with the wind at 45°, realizable k-ε, 2 and 1 m | 0.39 M, 1.6 M | 1.1 h total | Corner streams and speed-up for an oblique wind (no tunnel data: model to model) |
| `05_case_a_followup` | Chosen from the 01–04 results: Case A at 4 m (the momentum plan's coarse grid), at 1 m on the smaller dtcc-qes domain, and at 2/3 m at 45° | 0.10 M, 1.0 M, 3.9 M | about 2.5 h total | The RANS ceiling on a 4 m grid; the domain error of a solver run on the dtcc-qes domain; the 45° mesh band |
| `06_block_on_slope` | A 20 × 20 × 10 m block on a 10 % slope with the wind upslope and downslope, the same block on flat ground, and 2D runs of the terrain alone and of flat ground; realizable k-ε at 1 m and 2/3 m | 1.1–1.2 M, 2.8 M (2D: 11–21 k) | about 7–10 h total (estimated) | How a building's front vortex, roof flow and lee recirculation change on a slope; the flow the terrain alone gives; how uniform the speed above a uniform slope is (the reference for `TERRAIN_PLAN.md` milestones M0 and M1) |
| `06b_block_on_slope_tall_top` | Case 06 with a taller top and a longer domain. Stage 1 (done 2026-12-08): the 2D top-height sweep, which picked 1000 m. Default now: the 2D domain-length sweep (terrain-only up and down, flat; x = ±300 … ±4800 m; L1, 1000 m top). With `--runs`: the block runs at the chosen top and length (L1 and L067; ±2400 m predicted) | L1 blocks 2.2 M, L067 blocks 4.7 M (2D: 16–39 k) | sweep about 10–20 min; block set about 6–9 h (estimated, 24 cores) | Case 06's 200 m fixed-value top confined the flow (16 % blockage). Stage 1 showed that the fixed-velocity inflow, 120 m from the ramp, also sits in the ramp's pressure field, which makes most of the remaining upslope/downslope difference at the block. Runs with `_x<L>` use `level_override` (cells up to 64 m far from the core) (`docs/TERRAIN_CASE06B_RESULTS.md`) |

Cases 01–04 ran on 2026-11-20 (OpenFOAM v2606, 14 cores); their results are analysed in
`../OPENFOAM_RESULTS_PLAN.md` with the tools in `analysis/`. Each solver run
has a wall-clock budget (`--budget-hours`, default 2.5 h for the 3D cases). If a run would overrun it, the
iteration count is lowered automatically and recorded in `budget.json`.

## How to run

```bash
source /usr/lib/openfoam/openfoam2406/etc/bashrc   # or wherever OpenFOAM is installed
cd openfoam/02_case_a_0deg_mesh
./run_simulation.sh --smoke          # 1-3 minutes: checks OpenFOAM, MPI, python3 and every dictionary
./run_simulation.sh --np 16          # the real runs
```

Run `--smoke` once for each case first. Then run the cases in order 01 → 04. Case 01 is the gate: if its
`summary.json` flags drift in the empty domain, case 02-04 results need that caveat. All four cases can
also run at the same time on different nodes.

Options: `--np N` (default: the physical core count, Open MPI's default slot limit; the script starts N
ranks of `true` once at startup, also in `--smoke`, so a rank count MPI refuses fails before any mesh is
built), `--budget-hours H`, `--runs "realizableKE_L1"` (a subset; runs marked `"default": false` in `case.json` run only when named here), `--clean` (delete the raw
OpenFOAM folders after export). Environment: `OPENFOAM_BASHRC` is sourced if OpenFOAM is not loaded.
The solver is launched as `$MPIRUN $MPI_ARGS -np N simpleFoam -parallel`, so `MPIRUN` must accept `-np`
(the default `mpirun` does; add e.g. `MPI_ARGS="--bind-to core"` as needed).

A Slurm example:

```bash
#!/bin/bash
#SBATCH --nodes=1 --ntasks=16 --time=10:00:00
source /path/to/openfoam/etc/bashrc
cd /path/to/openfoam/02_case_a_0deg_mesh
./run_simulation.sh --np 16
```

Requirements: openfoam.com v2306 or newer (the script refuses openfoam.org releases), MPI, python3 ≥ 3.8
(standard library only), bash, about 15 GB free disk for the largest run.

## What to save

At the end, every `run_simulation.sh` prints a banner naming exactly one file:

```
SAVE_THIS/<case>_complete_<timestamp>.tar.gz      (or ..._INCOMPLETE_... if any run failed)
```

Send that file back, including an `INCOMPLETE` one: it holds the logs needed to fix the problem. The file
is written on any exit, including failures, Ctrl-C and a scheduler kill. Nothing under `runs/` is needed
afterwards. Smoke-test files are only needed if the smoke test failed.

Inside, `results/<run>/` holds:

| File | Contents |
|---|---|
| `fields.npz` | Every cell of the final iteration: `U`, `p`, `k`, `epsilon` or `omega`, `nut`; iteration averages `UMean`, `UPrime2Mean` (iterative unsteadiness), `kMean`, `pMean`, `nutMean`; cell centres `C` and volumes `V` (float64). Per patch (`patch.<name>.<field>`): face centres `Cf`, boundary flux `phi`, `U`, `k`, and on walls `yPlus`, `wallShearStress`, `nut`. Cells are in the order given in `inputs/mesh_lines.json` (i fastest, then j, then k; building cells skipped), so the fields can be restricted exactly onto the dtcc-qes 2 m grid. |
| `summary.json` | Residuals, probe drift and oscillation, whole-field iterative unsteadiness (from `UPrime2Mean`; probes alone missed it in the SST runs), continuity, inflow/outflow per boundary and the net imbalance, y⁺ statistics, forces and drag coefficient, wake reattachment and roof recirculation, the empty-domain profile drift, and indicative pass/fail flags with their thresholds. |
| `postProcessing/` | Per-iteration residuals, probes, boundary fluxes, forces; final vertical and horizontal profiles; the 186 AIJ measurement points; planes at z = 2, 20 and 33 m and along the centreline; building and ground surfaces. |
| `inputs/` | `run_spec.json` (every parameter, inflow constants, mesh summary, generator checksums), `mesh_lines.json`, `inflow_profile.csv` and the generated OpenFOAM dictionaries. |
| `logs/` | All OpenFOAM logs, stage timings and the budget monitor's log. |

`results/environment.txt` records the OpenFOAM version, MPI, CPU, core count and memory.

## The physical setup

All constants were fixed before any run, from the literature or the AIJ data; nothing is tuned.

- **Geometry.** AIJ Case A (Meng & Hibi 1998): a square prism b × b × 2b, at full scale b = 16 m and
  H = 32 m (wind-tunnel scale 1:200, as in the dtcc-qes harness). The origin is at the building centre on
  the ground, and at 0° the flow is along +x. The building faces lie on grid lines, so it is represented
  exactly.
- **Domain.** The inlet is 5H upstream of the front face and the outlet 15H behind the rear face, with
  5H to each side and the top at 6H (COST 732 / AIJ guidelines). This contains the dtcc-qes Case A domain
  (3H, 8H, 3H, top 5H), so dtcc-qes can be run on that domain and on a larger one and compared with the same
  OpenFOAM field. Blockage is 0.8 %. At 45° the wind enters through the west and south faces and leaves
  through east and north; the building stays aligned with the grid, as dtcc-qes voxelises it.
- **Inflow** (`common/profiles.py`). The measured AIJ Case A approach profile (`common/data/`), interpolated
  linearly in ln z as in the harness. ε = Cμ^½ k dU/dz (AIJ guideline), and ω = ε/(Cμ k). Speeds are the
  tunnel values (U_H = 4.491 m/s), which is fine because RANS at full scale is independent of Reynolds
  number. Case 01 also runs the Richards & Hoxey log profile with the same z0 and U_H as the textbook
  homogeneity test.
- **Ground roughness.** z0 = 0.034 m, chosen so that the k-based rough-wall law reproduces the lowest
  measured speed (z0 = z₁ exp(−κU₁/(Cμ^¼ √k₁))). It agrees with the OpenCAE AIJ Case A setup (1.8e-4 m at
  model scale, i.e. 0.036 m). The ground uses `atmNutkWallFunction`, which works with z0 directly and has
  no sand-grain-height restriction on the first cell. The building walls use smooth wall functions.
  - Caveat: the tunnel's near-ground k is high relative to its velocity gradient (the spires add
    turbulence), so no single z0 fits both. Case 01 measures how much the near-ground profile adjusts as a
    result.
- **Closures.** Realizable k-ε (cases 01, 02 and 04) and k-ω SST (01 and 03), with the default
  OpenFOAM coefficients. The standard k-ε model is avoided because of its stagnation-point overproduction
  of k.
- **Boundaries.** Fixed inflow profiles. Outflow: p = 0 with `inletOutlet` velocity. Sides and top: slip
  (the free stream above the tunnel boundary layer, about 120 m, is uniform). The 2D log-profile run uses
  fixed profile values at the top instead.
- **Numerics.** SIMPLEC, linearUpwind for momentum, limitedLinear for the turbulence quantities, under-
  relaxation 0.7. Meshes are structured hexahedra (orthogonal), with uniform cells in a core region around
  the building and all measurement points, growing by at most 1.1 per cell outside it.
- **Convergence.** A fixed iteration count (3000–5000), with the fields averaged over the last 1000
  iterations. `UPrime2Mean` and the probe histories show whether the steady solution is still moving or
  oscillating. `summary.json` reports probe drift and oscillation relative to U_H, and the net mass
  imbalance.

## How the results will be used

- **Case 02 against the AIJ data:** how far the reference itself is from the measurement. dtcc-qes is not
  expected to beat this.
- **Cases 02 and 03:** mesh and closure bands. A dtcc-qes difference that lies inside those bands is not
  evidence either way.
- **dtcc-qes against OpenFOAM, on the 2 m grid:** speed-up near the corners, centreline deficit and
  recovery at x/H = 1, 2, 4 and 8, recirculation and roof flow. OpenFOAM's k is compared with the dtcc-qes
  physical covariance energy ½ tr(R); the local closure's tke and the wake-energy product are kept apart.
- **dtcc-qes run on its own domain and on a larger one, against the single OpenFOAM field:** tests whether
  a boundary treatment changes the interior or only improves conservation. Compare velocities and fluxes;
  dtcc-qes's pressure-correction variable is not OpenFOAM's physical pressure.
- **Case 01:** whether differences around the building already exist upstream, and the near-ground mixing
  length.

RANS is independent model evidence, not experimental validation. Its turbulence length scales depend on the
closure, so agreement with them does not validate the covariance cap on its own.

## Case 06: a block on a slope

Written 2026-12-07 for milestone M1 of `TERRAIN_PLAN.md` (in the main checkout; the plan says what each result
decides). **Untested here: OpenFOAM is not installed on the development machine. Run `--smoke` first.**

- **Terrain.** g(x) is 0 m for x < −180, a 10 % ramp between parabolic knees (radius 400 m) centred at
  x = −160 and 160, and 32 m for x > 180. It is constant along y (`terrain` in `case.json`; the exported
  `inputs/terrain.csv` lists it every 0.5 m). The ground is a wall with `atmNutkWallFunction` and z0 = 0.1 m.
- **Block.** 20 × 20 m centred at x = y = 0, 10 m above the ground at its centre (ground 16 m), so the
  horizontal roof is at 26 m, the west wall is 11 m and the east wall 9 m. Smooth walls, as in the other cases.
- **Mesh.** The structured generator of the other cases, with the z grid lines as computational heights that
  `common/mesh.py` (`Terrain`) maps onto the ground: the bottom follows the ground, the top is flat at 200 m,
  and over |x| ≤ 12 m the level at the roof is exactly horizontal, with a 40 m cosine taper back to
  terrain-following. Columns stay vertical and every face is planar, so the block is represented exactly.
  Cell heights stay within 0.81–1.19 of their nominal size and grid levels tilt by at most 11.7°. With zero
  slope the mesh is the flat mesh, bit for bit.
- **Inflow.** The Richards & Hoxey log profile with the dtcc-qes defaults: z0 = 0.1 m, 5 m/s at 10 m. It is
  evaluated at each inflow face's height above the local ground, so the upslope run (inflow on the west, ground
  0 m) and the downslope run (inflow on the east plateau, ground 32 m) both see the same approach flow. The
  top takes the profile's fixed values at its height above the inflow ground (as in case 01's log runs), the
  sides are slip, the outflow is p = 0.
- **Runs.** `block_up_*` (wind towards +x, up the slope), `block_down_*` (towards −x, down it) and
  `block_flat_*` (the same block and mesh with zero slope), each at 1 m and 2/3 m, and the 2D runs
  `terrain2d_up_*`, `terrain2d_down_*` and `flat2d_*` on the same x–z mesh without the block.
- **Outputs on top of the usual ones.** Sets that follow the ground: `agl_h<h>` (the centreline at
  h = 0.5–15 m above the local ground, every 0.5 m), `across_s<s>_h<h>` (cross-wind lines at 1.5 and 5 m),
  `roof_dh<d>` (above the roof), and vertical profiles `vert_s<s>` from the ground (or the roof) to the top,
  where s is the flow-aligned distance from the block centre (s < 0 upstream). `summary.json` reports the
  recirculation length at 1.5 m and at 0.5H above the ground, the front reverse-flow extent, the roof's
  reverse-flow fraction and, for the 2D runs, the speed range along the interior of the ramp.

To get the 1 m results first, run the L1 subset (see the header of `06_block_on_slope/run_simulation.sh`), then
the rest.

## About the OpenCAE AIJ Case A setup

[opencae/VandV.old](https://github.com/opencae/VandV.old/tree/master/OpenFOAM/AIJ-PWEAB/CaseA) reproduces
the AIJ benchmark grid (about 0.1 M cells) with standard k-ε, smooth walls at model scale, and the wind-tunnel
cross-section as the domain, for OpenFOAM 4.x. It was used as a cross-check, not copied (the repository has
no licence):

- its ground roughness and inflow ε rule agree with the choices here;
- its domain (the tunnel section, 2.5H upstream) is smaller than the guideline domain used here, and does
  not contain the dtcc-qes domain.

## Analysis (on the dtcc-qes side)

`analysis/` reads the unpacked results (`<case>/SAVE_THIS/results/<run>/`) and needs the repository's
`.venv` (numpy, matplotlib, the validation harness); it is not needed on the run machine.

```bash
.venv/bin/python openfoam/analysis/qes_case_a.py --resolution 2      # dtcc-qes samples; see --help
.venv/bin/python openfoam/analysis/analyse.py                        # tables, report.json, figures
.venv/bin/python -m pytest openfoam/analysis/test_analysis.py -q     # the OpenFOAM-to-grid mapping
```

`ofresults.Run` puts a run's cell fields back on its structured grid (NaN in the building) and samples
them trilinearly, ignoring building cells; it agrees with OpenFOAM's own `cellPoint` samples to 1e-3 m/s.
Outputs go to `analysis/output/` (ignored by git).

## Development

The Python in `common/` is tested without OpenFOAM: the polyMesh topology and geometry (including the
terrain-following meshes of case 06), the inflow profiles, the case files, the exporter (on ESI-format outputs)
and the budget monitor.

```bash
cd openfoam && python3 -m unittest discover -s common/tests -v
```
