#!/usr/bin/env python3
"""human15: run_cell.py (human2, validated emulator v5) adapted to the LinResSims drug model (Mutsuddy et al. 2025).
Only changes: model/input dirs (ext/linres, ext/model/LINRES_m), --x0 (start from a saved state), --drug/--dose_nm
(drug species set at t=0 of the run, in nM, as LinResSims cellpop.py does), --xout (save final state).

Run one SPARCED cell (public human model, Erdem et al. 2022) with AMICI 1.x.

Same algorithm as SPARCED bin/modules/RunSPARCED.py (30 s hybrid step: stochastic gene
switching + Poisson mRNA birth/death, then ODE for all species), ported to the AMICI 1.x
API. The SGE and prep modules of the public repo are imported unchanged, except for the
removed numpy alias np.float (patched here at import time, no source edit).

Usage: run_cell.py --seed N --hours H --out file.npz [--det] [--stim E=nM,...]
Run with cwd = any directory; inputs are read from ext/SPARCED/Demo.
"""
import argparse
import os
import sys
import time

import numpy as np

np.float = float  # removed in numpy >= 1.24; the public modules still use it

HERE = os.path.dirname(os.path.abspath(__file__))
DEMO = os.path.join(HERE, "ext", "linres")
MODEL_DIR = os.path.join(HERE, "ext", "model", "LINRES_m")
sys.path.insert(0, os.path.join(HERE, "ext", "SPARCED", "bin"))


def pick(obj, *names):
    for n in names:
        if hasattr(obj, n):
            return getattr(obj, n)
    raise AttributeError(f"none of {names} on {type(obj)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--hours", type=float, default=24.0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--det", action="store_true")
    ap.add_argument("--stim", default="", help="species=nM,... applied at t=0")
    ap.add_argument("--every", type=int, default=300, help="store every N seconds")
    ap.add_argument("--stimall", action="store_true")
    ap.add_argument("--ts", type=int, default=30, help="coupling step in s (reference: 30)")
    ap.add_argument("--sub", type=int, default=0, help="multi-rate: gene/mRNA substep in s (0 = off)")
    ap.add_argument("--sched", default="", help="coupling-step schedule, overrides --ts: "
                    "'UNTIL_S:STEP,...,STEP' (piecewise in time, e.g. 7200:150,300) or 'cyc:300,150,150' (repeating)")
    ap.add_argument("--txscale", default="", help="JSON {GENE: fold}: multiplies the transcription rates "
                    "(kTCmaxs and kTCleak) of the named genes from t=0 (human3 drug brick)")
    ap.add_argument("--kscale", default="", help="JSON {PARAM_ID: fold}: multiplies the named SPARCED rate "
                    "parameters from t=0 (human6 protein-activity lever, e.g. {\"k1669\": 0.05})")
    ap.add_argument("--x0", default="", help="npz with array 'x': start from this state (species order of the model)")
    ap.add_argument("--drug", default="", help="drug species, e.g. trame_EC (LinResSims names)")
    ap.add_argument("--dose_nm", type=float, default=0.0, help="drug concentration in nM, set at t=0")
    ap.add_argument("--xout", default="", help="save the final state here (npz, key x)")
    ap.add_argument("--rtol", type=float, default=0.0)
    ap.add_argument("--atol", type=float, default=0.0)
    a = ap.parse_args()
    a.out = os.path.abspath(a.out)
    a.x0 = os.path.abspath(a.x0) if a.x0 else ""
    a.xout = os.path.abspath(a.xout) if a.xout else ""
    if a.txscale:
        a.txscale = os.path.abspath(a.txscale)
    if a.kscale:
        a.kscale = os.path.abspath(a.kscale)

    import libsbml
    import amici
    import amici.sim.sundials
    from modules.SGEmodule import SGEmodule
    from modules.RunPrep import RunPrep

    os.chdir(DEMO)
    np.random.seed(a.seed)
    flagD = 1 if a.det else 0
    ts = a.ts
    T_end = int(a.hours * 3600)
    # list of coupling steps; every step must be a multiple of the substep and the list must hit every storage time
    if a.sched.startswith("cyc:"):
        cyc = [int(v) for v in a.sched[4:].split(",")]
        steps = []
        while sum(steps) < T_end:
            steps.append(cyc[len(steps) % len(cyc)])
    elif a.sched:
        parts = a.sched.split(",")
        steps, t = [], 0
        for p_ in parts[:-1]:
            until, st = (int(v) for v in p_.split(":"))
            while t < until:
                steps.append(st); t += st
        while t < T_end:
            steps.append(int(parts[-1])); t += int(parts[-1])
    else:
        steps = [ts] * int(a.hours * 3600 / ts)
    ends = np.cumsum(steps)
    if a.sub:
        assert all(s_ % a.sub == 0 for s_ in set(steps)), "every step must be a multiple of --sub"
    if a.sched:
        assert set(range(a.every, T_end + 1, a.every)) <= set(int(e) for e in ends), "schedule misses storage times"
    nsteps = len(steps)
    cur_ts = ts

    mod = amici.import_model_module("SPARCED", MODEL_DIR)
    model = pick(mod, "get_model", "getModel")()
    solver = pick(model, "create_solver", "getSolver")()
    pick(solver, "set_max_steps", "setMaxSteps")(1000000)
    if a.rtol:
        pick(solver, "set_relative_tolerance", "setRelativeTolerance")(a.rtol)
    if a.atol:
        pick(solver, "set_absolute_tolerance", "setAbsoluteTolerance")(a.atol)
    print("tol", pick(solver, "get_relative_tolerance", "getRelativeTolerance")(),
          pick(solver, "get_absolute_tolerance", "getAbsoluteTolerance")(), flush=True)
    pick(model, "set_timepoints", "setTimepoints")(np.linspace(0, ts, 2))
    if a.kscale:
        import json as _json
        # amici 1.0.1 names these get_free_parameter_* ; older builds used getParameterIds.
        pids = list(pick(model, "get_free_parameter_ids", "get_parameter_ids", "getParameterIds")())
        pvals = list(pick(model, "get_free_parameters", "get_parameters", "getParameters")())
        scale = list(pick(model, "get_parameter_scale", "getParameterScale")())
        assert all(int(v) == 0 for v in scale), \
            f"kscale needs a linear parameter scale, got {sorted(set(int(v) for v in scale))}"
        kf = _json.load(open(a.kscale))
        unknown = set(kf) - set(pids)
        assert not unknown, f"kscale parameters not in the model: {sorted(unknown)}"
        newv = [v * float(kf.get(i, 1.0)) for i, v in zip(pids, pvals)]
        pick(model, "set_free_parameters", "set_parameters", "setParameters")(newv)
        got = list(pick(model, "get_free_parameters", "get_parameters", "getParameters")())
        for i in kf:
            j = pids.index(i)
            want = pvals[j] * float(kf[i])
            assert abs(got[j] - want) <= 1e-9 * max(1.0, abs(want)), \
                f"kscale did not take on {i}: {pvals[j]} -> {got[j]}, asked x{kf[i]}"
            print("kscale", i, pvals[j], "->", got[j], flush=True)
        print("kscale", a.kscale, "params changed", len(kf), flush=True)
    splist = list(pick(model, "get_state_ids", "getStateIds")())
    set_x0 = pick(model, "set_initial_state", "set_initial_states", "setInitialStates")
    try:
        from amici.sim.sundials import run_simulation as run
    except ImportError:
        run = amici.runAmiciSimulation

    doc = libsbml.SBMLReader().readSBML("SPARCED.xml")
    sm = doc.getModel()
    Vc = sm.getCompartment(0).getVolume()
    Vn = sm.getCompartment(2).getVolume()
    mpc2nM_Vc = 1e9 / (Vc * 6.023e23)

    x = np.array([float(l.rstrip("\n").split("\t")[2])
                  for l in open("Species.txt", encoding="latin-1").readlines()[1:]])
    assert len(x) == len(splist), (len(x), len(splist))
    x[x <= 1e-6] = 0.0  # as in the public runModel notebook
    if a.x0:
        x0 = np.load(a.x0)["x"].astype(float)
        assert x0.shape == x.shape, (x0.shape, x.shape)
        x = x0.copy()
        x[x <= 1e-6] = 0.0  # as LinResSims cellpop.py does on every carried-over state
    if a.drug:
        x[splist.index(a.drug)] = a.dose_nm
        print("drug", a.drug, a.dose_nm, "nM", flush=True)
    if a.stimall:  # all 7 ligands, as in the public demo (E, H, HGF, P, F, I, INS)
        x[155:162] = [100.0, 100.0, 100.0, 100.0, 100.0, 100.0, 1721.0]
    for kv in filter(None, a.stim.split(",")):
        k, v = kv.split("=")
        x[splist.index(k)] = float(v)

    (genedata, GPM, AllGenesVec, kTCmaxs, kTCleak, kGin_1, kGac_1, kTCd, TARs0,
     tcnas, tcnrs, tck50as, tck50rs, spIDs) = RunPrep(flagD, Vn, model if hasattr(model, "getStateIds")
                                                      else _Shim(splist))
    if a.txscale:
        import json
        import pandas as pd
        gnames = [str(g) for g in pd.read_csv("OmicsData.txt", header=0, index_col=0, sep="\t").index]
        assert len(gnames) == len(kTCmaxs)
        fold = json.load(open(a.txscale))
        unknown = set(fold) - set(gnames)
        assert not unknown, f"txscale genes not in the model: {sorted(unknown)}"
        sc = np.array([float(fold.get(g, 1.0)) for g in gnames])
        kTCmaxs = kTCmaxs * sc
        kTCleak = kTCleak * sc
        print("txscale", a.txscale, "genes changed", int(np.sum(sc != 1.0)), flush=True)
    mR = [i for i, e in enumerate(splist) if "m_" in e][1:]
    iPARP, icPARP = splist.index("PARP"), splist.index("cPARP")

    keep_t, keep_x = [0.0], [x.copy()]
    t_sge = t_ode = 0.0
    dead_at = -1.0
    t0 = time.time()
    for q in range(nsteps):
        ts = steps[q]
        tq = int(ends[q])
        nsub = ts // a.sub if a.sub else 1
        if ts != cur_ts:
            pick(model, "set_timepoints", "setTimepoints")(np.linspace(0, ts, 2))
            cur_ts = ts
        c = time.perf_counter()
        if a.sub:
            # multi-rate emulator: gene switching and mRNA birth/death keep the reference 30 s step
            # (proteins frozen during the big step); the ODE sees the step-averaged mRNA level.
            acc = np.zeros(len(mR))
            for _ in range(nsub):
                genedata, xmN, AllGenesVec = SGEmodule(flagD, a.sub, genedata, x, Vn, Vc, kTCmaxs, kTCleak,
                                                       kTCd, AllGenesVec, GPM, kGin_1, kGac_1, tcnas,
                                                       tck50as, tcnrs, tck50rs, spIDs, mR[0])
                x[mR] = np.dot(xmN, mpc2nM_Vc)
                acc += x[mR]
            xm_end = x[mR].copy()
            x[mR] = acc / nsub
        else:
            genedata, xmN, AllGenesVec = SGEmodule(flagD, ts, genedata, x, Vn, Vc, kTCmaxs, kTCleak, kTCd,
                                                   AllGenesVec, GPM, kGin_1, kGac_1, tcnas, tck50as,
                                                   tcnrs, tck50rs, spIDs, mR[0])
            x[mR] = np.dot(xmN, mpc2nM_Vc)
        c2 = time.perf_counter()
        set_x0(x)
        r = run(model, solver)
        if r.status != 0:
            print("solver status", r.status, "at step", q, flush=True)
            break
        x = np.array(r.x[-1], dtype=float)
        if a.sub:
            x[mR] = xm_end
        c3 = time.perf_counter()
        t_sge += c2 - c
        t_ode += c3 - c2
        if tq % a.every == 0:
            keep_t.append(tq)
            keep_x.append(x.copy())
        if dead_at < 0 and x[iPARP] < x[icPARP]:
            dead_at = tq
            keep_t.append(dead_at)
            keep_x.append(x.copy())
            break
    wall = time.time() - t0
    if a.xout:
        np.savez_compressed(a.xout, x=x)
    np.savez_compressed(a.out, t=np.array(keep_t), x=np.array(keep_x, dtype=np.float32),
                        names=np.array(splist), seed=a.seed, dead_at=dead_at, wall=wall,
                        t_sge=t_sge, t_ode=t_ode, steps=q + 1)
    print(f"seed {a.seed} steps {q+1} wall {wall:.1f}s sge {t_sge:.1f}s ode {t_ode:.1f}s dead_at {dead_at}")


class _Shim:
    def __init__(self, ids):
        self._ids = ids

    def getStateIds(self):
        return self._ids


if __name__ == "__main__":
    main()
