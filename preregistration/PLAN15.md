# human15 — reproduce Mutsuddy et al. 2025 with our emulator, then make it cheap enough to calibrate

Written 2026-12-03 ~13:35 Paris by claude-13, **before any human15 cell is simulated**. Owner goal (same day):
outperform the state of the art on human cells against lab data without overfitting, keeping the compute saving.

## Why

The SPARCED authors already compared SPARCED + drug models to MCF10A growth data for **our four drugs**
(Mutsuddy et al. 2025, PLoS Comput Biol, doi 10.1371/journal.pcbi.1013156, code github.com/SPARCED/LinResSims).
Their written findings: trametinib "surprising agreement" (no fitting); alpelisib captures the overall lack of
efficacy; **palbociclib over-predicted** (complete cytostasis above 0.1 µM vs minimal inhibition at 0.1 µM and only
partial at high dose in the lab); **neratinib under-predicted** ("significantly weaker" in the experimentally strong
range). Their declared open problems: compute cost, sensitivity analysis, **parameter estimation**.
Our human4 FAILED against LINCS (rho 0.19) with a different drug model (occupancy on cell-free IC50) and a different
protocol (one lineage per cell, no pre-incubation). Before any calibration we must stand on **their** ground.

## What was established before this plan (0 $)

- Their model = SPARCED Demo **+ 21 drug species + 42 drug reactions** (uptake, target binding), extracellular
  volume 8e-8 L instead of 5e-5 L, and 698 rate parameters **rounded to 3 significant digits**. Nothing else.
  Checked: regenerating the SBML of SPARCED Demo with their own createModel route gives Demo's species, parameters,
  compartments and stoichiometry exactly (rate laws equal up to the volume being written as a symbol).
- Their SGE / RunPrep modules are byte-identical to the ones our emulator imports (paths only).
- Their protocol (cellpop.py, drs_SPARCED.json): 48 h starvation (no ligand) -> 48 h EGF 3.308 nM + insulin
  1721.76 nM, then a uniformly random time point of that run as the start state (asynchronous population) -> drug
  added, 75 h simulated; division = Mb peak > 30 nM followed by a trough < 2 nM; both daughters start from the
  mother's state at division (fresh gene draw); death = cPARP/PARP >= 1; 100 starting cells; GR from live counts
  at 72 h. Their engine is the 30 s hybrid loop our exact reference uses. Dose grid (slurm_files/figure_2defg.sh):
  0, 0.001, 0.003162, 0.01, 0.031623, 0.1, 0.316228, 1, 3.162278, 10 µM; one `mpirun -n 100` run per (drug, dose).

## Steps, each with its check written now

**M0 — build (running).** LINRES_m compiled with the emulator bundle's AMICI 1.0.1; self-tests: a 0.5 h cell
runs, the drug binds its target (trame_MEK > 0 after trametinib 100 nM), the emulator schedule runs.

**M1 — emulator fidelity on THEIR model, under drug.** Same single-cell question that validated emulator v5,
now with the drug reactions present: exact (30 s) vs emulator (`--sched 7200:150,300 --sub 30`) on identical
start states and seeds, 4 drugs x 3 doses (their grid) + control, 72 h after drug. Check: per arm, division count
and death rate within the h2judge-style tolerance; ppERK/ppAKT/Mb distributions not separable (KS p > 0.01 after
Bonferroni). If M1 fails, the drug reactions break the emulator's step assumption and M2 is run exact on a
reduced design instead — that is a finding, not a failure to hide.

**M2 — their population experiment, with the emulator.** Their protocol as above, 4 drugs x their dose grid x
100 starting cells, pre-incubation and gen0 shared across doses (common random numbers). Reproduction checks,
taken from their own sentences (lab GR = LINCS MCF10A 72 h, the files already read in human4, so this is NOT a
blind test and is not claimed as one):
- R1 palbociclib: simulated GR <= 0.1 at every dose >= 0.1 µM (lab reported, not required — see log 14:05).
- R2 neratinib: simulated GR above lab GR by >= 0.3 at the two highest doses.
- R3 trametinib: |simulated - lab| <= 0.25 at a majority of doses.
- R4 alpelisib: simulated GR >= 0.5 at a majority of doses.
Reproduced = 4 of 4. Also reported: CPU per dose point, exact (measured on M1 cells, extrapolated) vs emulator.

**M3 — only after M2: calibration + blind test.** Separate pre-registration, deposited publicly with a
timestamp before any fit: training drugs vs held-out drugs, the few parameters allowed to move, bars, baselines
(original SPARCED as published, dose-only, an ML/regression baseline). Not written here on purpose.

## Costs (estimates, to be replaced by measured ones in docs/LOOP.md)
M0 ~0.15 $. M1 ~6-8 $ (exact cells dominate). M2 ~30-40 $ per replicate with the emulator (their design would
cost ~10x that exact). Every machine with a dead-man shutdown.

## Log
- 13:27 `human15-build` (c7a.2xlarge, i-03fa5d0f376e80ea7): model code generated (252 s) but the compile step
  failed — the emulator bundle lacks the build-only package `cmake_build_extension`. No model, ~0.05 $.
- 13:33 `human15-build2` (i-09883d96b6421c1ff): same, with build-only packages installed in a separate dir
  (/work/bt, on PYTHONPATH for the compile only; the runtime bundle is untouched).
- M1 judge `analyse_m1.py` written and dry-run before any M1 cell: identical copies -> PASS; one arm whose emulator
  cells divide 2.5x slower -> FAIL (n_div p 7e-16, tolerance). run_linres.py now also zeroes values <= 1e-6 in a
  carried-over state, as LinResSims does.
- 13:39 `human15-build2` failed at the compile again: `ninja` missing (codegen 252 s fine), ~0.05 $.
  `human15-build3` (i-0e859a2f7a5048a23) adds ninja (apt + pip, build-only).
- 13:44 `human15-build3`: compiled, but the module failed to load (`undefined symbol: cblas_daxpy`, no BLAS at link),
  ~0.05 $. The validated SPARCED_m in the bundle links libopenblas.so.0 + libgomp.so.1; `human15-build4`
  (i-074b171ddfc24d12a) passes `BLAS_LIBS="-lopenblas -lgomp"` and prints the linked libraries.
- 13:50 `human15-build4`: linked, but the generated wrapper failed at load (`'SwigPyObject' object has no attribute
  'module'`), ~0.05 $: the validated SPARCED_m wrapper was generated by **SWIG 4.5.1**, the VM had 4.2.0.
  `human15-build5` (i-07617e0f831e6aa45) uses pip `swig==4.5.1` (build-only), system swig removed.
- 13:57 **M0 PASSED** (`human15-build5`): compiled with SWIG 4.5.1 (wrapper header checked), linked like the
  validated model (libgomp, libopenblas); self-tests: 0.5 h cell runs; trametinib 100 nM -> trame_IC 99.8 nM and
  **trame_MEK 158.6 nM** after 30 min (the drug enters and binds its target); emulator schedule runs.
  model.tgz sha256 c1fc6be8…. Five builds, four failed on missing build tools / BLAS link / SWIG version: ~0.25 $.
- 13:58 **M1 launched**: `human15-m1` i-072a2c73d846749a1, c7a.24xlarge on-demand 4.93 $/h, dead-man 300 min.
  Stage A 100 start cells (48 h starvation + gen0 EGF/INS random length, exact), stage B 13 arms x 40 cells x
  exact/emulator = 1 040 cells of 72 h. Expected ~2 h, **~10 $**.
- ~14:05 M2 judge `analyse_m2.py` written and dry-run on a null (every arm = control): NOT REPRODUCED (R1, R3
  fail; R2 and R4 pass on a null, intrinsic to "the drug does too little" findings, noted). The dry run exposed a
  defect in MY R1 wording: it also required lab GR >= 0.5 at every palbociclib dose >= 0.1 µM, which LINCS violates at
  10 µM (0.28), so R1 could never pass. Fixed to the authors' actual sentence (simulation-side only), **before any M2
  cell exists**. M1 still running.
- 17:16 `human15-m1` finished (27/27 groups, 1 140 cells, instance self-terminated). **M1 verdict: FAIL** (judge run
  once, `verdict_m1.json`). 0 of 55 tests rejected (smallest p 0.18 vs bar 1.8e-4); n_div within 0.25 in all 13 arms;
  death within 0.10 in 11 of 13. Fails: trametinib 100 nM dead 0.60 exact vs 0.425 emu, 1 µM 0.60 vs 0.475.
  **CPU ratio 9.6x** (827 654 s exact vs 86 080 s emulator). Cost ~3.3 h x 4.93 $ = **~16 $**.
  Self-critique: at 40 cells per side the SE of a difference of two death fractions near 0.5 is ~0.11, so my 0.10 bar
  was below the judge's own noise; I did not measure real-vs-real first (the syn3A lesson). The FAIL stands.
- ~19:25 **M1b pre-registered** (before any M1b cell): `analyse_m1b.py` sha256 4362d0d221a88610…, jobs
  `jobsB_m1b.txt` c8a838db90f65d78…. The three trametinib arms only, 100 start cells (all M1 start states), three
  engines: exact (new seeds), exactB (exact, other seeds = real-vs-real ceiling), emu (same seeds as exact). Same
  statistics, same bars. PASS / UNRESOLVED (bar below exact-vs-exact noise) / FAIL as written in the script header.
  Decision rule for M2: PASS -> M2 with the emulator, reported as "M1 FAIL, M1b PASS on the failing arms";
  UNRESOLVED or FAIL -> M2 trametinib arms run exact as well (the plan's fallback). Three c7a.24xlarge (one per
  arm, 300 cells each), ~1.3 h, **~20 $**, dead-man 240 min.
- 19:28 **M1b launched**: `human15-m1b-d10n` i-03b8be3d719f4dc10, `-d100n` i-0848001cacddbd10e, `-d1u`
  i-0945e452b037c7a4f (c7a.24xlarge on-demand, 4.93 $/h each, dead-man 240 min).
- 20:29 `human15-m1b-*` finished (900/900 cells, 3 instances self-terminated after ~1.0 h each: **~15 $**).
  **M1b verdict: PASS** (judge run once, `verdict_m1b.json`, script unchanged since commit a41ad0f3).
  0 of 15 tests rejected (smallest p 0.57). Death exact/emu: 10 nM 0.42/0.43, 100 nM 0.46/0.45, 1 µM 0.43/0.48.
  Pooled death difference emu - exact +0.017 [95% CI -0.063, +0.096]. **Ceiling: exact vs exactB (two runs of the
  exact engine, other seeds) misses the 0.10 death bar in 100 nM (0.46 vs 0.56) and 1 µM (0.43 vs 0.57)**, i.e. the
  very arms M1 failed: the M1 gap was the size of the exact engine's own seed-to-seed spread. CPU ratio 9.3x.
  Reported as: "M1 FAIL on a death bar below the judge's noise; M1b (n = 100, with real-vs-real ceiling) PASS".
- 20:30 **M2 launched with the emulator** (rule above): 37 arms split in three, `human15-m2a` i-0670b7e7178546f25,
  `-m2b` i-0ec514a3e8238f0e4, `-m2c` i-000592f4a3c13bd98, c7a.24xlarge 4.93 $/h each, dead-man 360 min. Arm list
  sha256 62fcda481ac74215…, judge analyse_m2.py 9ee2e4d6df3c0097…, m2_pop.py ecc0d5323ab22236… (all unchanged since
  commit 1677a068). Estimate ~1.5-2 h, **~20-30 $**.
- 22:14 `human15-m2a/b/c` finished (37/37 arms, 0 failed segments, self-terminated; ~1.7 h x 3 x 4.93 $ = **~25 $**).
  464 CPU-h with the emulator (the exact engine would need ~4 400 CPU-h at the measured 9.3-9.6x).
  Judge run once (00:10, 4 Dec, script unchanged since 1677a068): **NOT REPRODUCED, 3 of 4**.
  R1 palbociclib over-predicted: reproduced (sim GR 0.01 at every dose >= 0.1 µM; lab 0.74 -> 0.28).
  R2 neratinib under-predicted: reproduced (sim 0.65 at 3.16 µM vs lab -0.06).
  R4 alpelisib weak: reproduced (sim 0.54-0.92).
  **R3 trametinib agreement: NOT reproduced** — our simulated trametinib is too strong (sim GR 0.21 / 0.12 / 0.14
  at 0.01 / 0.03 / 0.1 µM vs lab 0.64 / 0.48 / 0.55). Control: 1.76 doublings in 72 h. Not yet explained; candidates
  (untested): their lab reference for trametinib may differ from LINCS 72 h, protocol details of their figure 2, or
  a difference in our run of their model. No new run launched (owner, 4 Dec 00:05: no new launches).
- 4 Dec ~14:05 (Paris) **Trametinib gap explained (post-hoc, 0 $, no compute)**. Mutsuddy's figure 2d-g
  (LinResSims `jupyter_notebooks/figure_2defg.ipynb`) does not use LINCS 20309-20311: it pools the multi-center
  MCF10A data of Niepel et al. 2019 (8 sources, 5 centers; labsyspharm/MCF10A_DR_reproducibility
  `grvalues_merged.csv`, in vendor/ext/niepel2019/) and takes the median of rows within 1e-4 µM of each simulated dose.
  On that reference trametinib is far more potent than in LINCS 20309-20311 (0.32 / 0.18 / 0.17 / 0.16 at
  0.01 / 0.03 / 0.1 / 1 µM vs 0.64 / 0.48 / 0.55 / 0.33). `analyse_m2_niepel.py` (same R1-R4, only the lab reference
  swapped) on the unchanged M2 simulated GR -> `verdict_m2_niepel_posthoc.json`: R3 holds at 9/9 trametinib doses
  (max |sim - lab| 0.16), R1, R2, R4 still hold -> **4 of 4 against the authors' own reference**.
  This is post-hoc: the pre-registered M2 verdict stays "3 of 4 vs LINCS"; both are reported.
  Side finding: the MCF10A trametinib response differs by ~0.3 GR between two public lab datasets, larger than our
  emulator error; any "beat the lab" claim must name its lab reference before reading it.
