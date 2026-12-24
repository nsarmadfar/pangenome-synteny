#!/usr/bin/env python
"""Controls for the pangenome comparison: does the pipeline stay quiet when it should?

check_test_results.py asks whether planted signals are found. This asks the opposite:
  empty   same karyotype in both species, no sweep: expect no synteny events or sweeps
  labels  breed names shuffled between haplotypes: expect the sweep to disappear
  repeats new insertions are copies of a repeat family that both species carry:
          shows how often such an insertion is wrongly called a deletion

Writes only to a temporary folder, never to data/ or results/.

Usage: python scripts/controls.py [settings.yaml] [number of runs, default 5]
"""
import contextlib
import copy
import importlib
import io
import json
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import simulate_pangenomes as sim

STEPS = {n: importlib.import_module(n) for n in ("01_sites", "02_synteny", "03_selection", "04_genes")}
ORIGINAL = {n: copy.deepcopy(getattr(sim, n)) for n in ("SPECIES", "SWEEP")}
MUTATE, PLAN = sim.mutate, sim.plan_variation
REPEAT_LEN = 3000
REPEAT_COPIES = 6        # old copies per ancestral chromosome


def reset():
    sim.SPECIES, sim.SWEEP = copy.deepcopy(ORIGINAL["SPECIES"]), copy.deepcopy(ORIGINAL["SWEEP"])
    sim.mutate, sim.plan_variation = MUTATE, PLAN


def quiet(fn, *args):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*args)


def table(path):
    """An empty result is written as a file with no columns."""
    try:
        return pd.read_csv(path, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def empty_control(settings, seed, d):
    reset()
    plain = {f"chr{c}": [(c, 0, n, 1)] for c, n in sim.ANC_LEN.items()}
    sim.SPECIES = {"chicken": plain, "turkey": copy.deepcopy(plain)}
    sim.SWEEP = {**sim.SWEEP, "species": "none"}
    quiet(sim.main, d, seed)
    for s in STEPS.values():
        quiet(s.main, settings, d, d)
    genes = table(d / "gene_comparison.tsv")
    return {"events": len(table(d / "synteny_events.tsv")), "sweeps": len(table(d / "sweep_candidates.tsv")),
            "genes_flagged": int((genes.status != "conserved").sum())}


def label_control(settings, seed, d):
    reset()
    quiet(sim.main, d, seed)
    rng = np.random.default_rng(seed)
    for sp, breeds in sim.BREEDS.items():
        names = [f"{b}{h + 1:02d}" for b in breeds for h in range(sim.HAPS_PER_BREED)]
        new = dict(zip(names, rng.permutation(names)))
        lines = []
        for line in open(d / f"{sp}.gfa"):
            f = line.split("\t")
            if f[0] == "P":
                sample, rest = f[1].split("#", 1)
                f[1] = f"{new.get(sample, sample)}#{rest}"
            lines.append("\t".join(f))
        (d / f"{sp}.gfa").write_text("".join(lines))
    quiet(STEPS["01_sites"].main, settings, d, d)
    quiet(STEPS["03_selection"].main, settings, d, d)
    fixed = table(d / "fixed_differences.tsv")
    n_sv = int(fixed.type.str.startswith("SV").sum()) if len(fixed) else 0
    return {"sweeps": len(table(d / "sweep_candidates.tsv")), "fixed_svs": n_sv}


def repeat_control(settings, seed, d):
    reset()
    rng = np.random.default_rng(seed + 1000)
    family = "".join(rng.choice(sim.BASES, size=REPEAT_LEN))
    places = {n: rng.choice(np.arange(5000, n - 8000, 5000), REPEAT_COPIES, replace=False)
              for n in sim.ANC_LEN.values()}

    def mutate(r, seq, rate):
        for p in places[len(seq)]:
            seq = seq[:p] + family + seq[p + REPEAT_LEN:]
        return MUTATE(r, seq, rate)

    def plan(r, *args):
        out = PLAN(r, *args)
        for chrom in out.values():
            for sv in chrom["svs"]:
                if sv["kind"] == "novel":     # a young, truncated copy of the shared family
                    sv["seq"] = MUTATE(rng, family[-len(sv["seq"]):], 0.01)
        return out

    sim.mutate, sim.plan_variation = mutate, plan
    quiet(sim.main, d, seed)
    reset()
    quiet(STEPS["01_sites"].main, settings, d, d)
    quiet(STEPS["02_synteny"].main, settings, d, d)
    truth = json.load(open(d / "truth.json"))
    res = {"insertion_right": 0, "insertion_n": 0, "deletion_right": 0, "deletion_n": 0}
    for sp in sim.BREEDS:
        pol = table(d / f"{sp}_sv_polarised.tsv")
        for t in truth["species"][sp]["svs"]:
            m = pol[(pol.chrom == t["chrom"]) & ((pol.ref_start - t["ref_pos"]).abs() <= 2) &
                    ((pol.length - t["length"]).abs() <= 2)]
            if len(m):
                res[f"{t['true_event']}_n"] += 1
                res[f"{t['true_event']}_right"] += int(m.iloc[0].polarised_call == t["true_event"])
    return res


def one_run(fn, settings, seed):
    with tempfile.TemporaryDirectory() as tmp:
        return {"seed": seed, **fn(settings, seed, Path(tmp))}


def main(settings="config/settings.yaml", runs=5):
    seeds = range(1, int(runs) + 1)
    res = {}
    for name, fn in [("empty", empty_control), ("labels", label_control), ("repeats", repeat_control)]:
        with ProcessPoolExecutor(2) as pool:
            rows = list(pool.map(one_run, [fn] * len(seeds), [settings] * len(seeds), seeds))
        res[name] = pd.DataFrame(rows).set_index("seed")
        print(f"\n-- {name}\n{res[name].to_string()}", flush=True)
    ok = not res["empty"].to_numpy().any() and not res["labels"].sweeps.any()
    r = res["repeats"].sum()
    print(f"\n{'PASS' if ok else 'FAIL'}  nothing found where nothing was planted")
    print(f"INFO  repeat insertions called correctly: {r.insertion_right}/{r.insertion_n}; "
          f"old sequence called correctly: {r.deletion_right}/{r.deletion_n}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
