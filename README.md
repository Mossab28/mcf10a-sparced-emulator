# A ten-fold cheaper emulator of the SPARCED / LinResSims MCF10A model

Code, pre-registrations, reduced simulation outputs and verdicts for the preprint
*"A ten-fold cheaper emulator of a large mechanistic MCF10A cell model, validated by pre-registered tests,
reproduces a published lineage-resolved drug-response study"* (`paper/main.pdf`).

The model is the LinResSims version of SPARCED (Mutsuddy et al. 2025, PLoS Comput Biol 21(8):e1013156,
<https://github.com/SPARCED/LinResSims>; Erdem et al. 2022, Nat Commun 13:3555). This repository does **not**
redistribute the model; it adds a cheaper time-stepping scheme and the tests that check it.

## The emulator in one line
The exact engine couples the stochastic gene module and the AMICI ODEs every 30 s (8 640 calls per 72 h).
The emulator (`--sched 7200:150,300 --sub 30`) couples every 150 s for the first 2 h, then every 300 s, while the
gene/mRNA module keeps a 30 s sub-step and the ODEs receive the sub-step-averaged mRNA: 888 calls, ~9.3x less CPU.

## Layout
| Folder | Content |
|---|---|
| `emulator/` | `run_linres.py` (single-cell run, exact or emulator), `build_linres.py` (compile the model with AMICI), `m2_pop.py` (population / lineage runs), `m1_jobs.py`, `reduce.py` |
| `preregistration/` | `PLAN15.md`: hypotheses, decision rules and SHA-256 of the judges written before the runs, then a dated log of every step, failures included; job lists |
| `analysis/` | the judges (`analyse_m1.py`, `analyse_m1b.py`, `analyse_m2.py`, `analyse_m2_niepel.py`) and their verdict files |
| `results/` | reduced per-cell outputs of the M1, M1b and M2 runs (`.npz` + `.txt`) |
| `cloud/` | the AWS user-data generators and launcher used for the runs (set `BUCKET` in the environment) |
| `paper/` | LaTeX source, figure script, figures, PDF |

## Reproduce the verdicts (no simulation needed)
```bash
python analysis/analyse_m1b.py results/m1b verdict_m1b.json
python analysis/analyse_m2_niepel.py analysis/verdict_m2.json grvalues_merged.csv verdict_m2_niepel_posthoc.json
```
`grvalues_merged.csv` comes from <https://github.com/labsyspharm/MCF10A_DR_reproducibility> (Niepel et al. 2019).
The LINCS data used by `analyse_m2.py` are HMS LINCS datasets 20309-20311 (<https://lincs.hms.harvard.edu>).

## Re-run simulations
`build_linres.py` expects `ext/linres/SPARCED.xml` (regenerated from the LinResSims `input_files` with the authors'
`createModel.py` up to the SBML step, antimony 2.12.0.1), the SPARCED `bin/` modules in `ext/SPARCED/bin`, and
AMICI 1.0.1 under Python 3.11. Then, for example:
```bash
# emulator
python emulator/run_linres.py --seed 1 --hours 72 --x0 start.npz --drug trame_EC --dose_nm 100 \
       --sched 7200:150,300 --sub 30 --out out.npz
# exact 30 s engine
python emulator/run_linres.py --seed 1 --hours 72 --x0 start.npz --drug trame_EC --dose_nm 100 --out out.npz
```
`cloud/ud_*_gen.py` contain the exact commands used on AWS (c7a instances). Total cloud cost of the study: ~56 USD.

## Pre-registration
Every judge was hashed (SHA-256, recorded in `preregistration/PLAN15.md`) before the runs it judges, and run once.
The first emulator test (M1) failed and is reported. The agreement with Niepel et al. 2019 for trametinib is a
post-hoc analysis; the pre-registered M2 verdict (3 of 4 findings reproduced against LINCS) is unchanged.

## Use of AI tools
Code, runs, analyses and the first draft of the paper were produced with an AI coding assistant (Anthropic Claude)
under the author's direction.

## License
GPL-2.0, like LinResSims, on which this work builds.
