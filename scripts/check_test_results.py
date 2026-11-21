#!/usr/bin/env python
"""Compare the results with what was planted in the simulation, plus two checks on the real graph.

Each check prints PASS or FAIL; the script exits with an error if any fails.

Usage: python scripts/check_test_results.py <settings.yaml> <data_dir> <out_dir> [real_out_dir]
"""
import json
import sys
from pathlib import Path

import pandas as pd
import yaml


def main(settings_path, data_dir, out_dir, real_dir=None):
    cfg = yaml.safe_load(open(settings_path))
    tol = cfg["synteny"]["breakpoint_tolerance"]
    out = Path(out_dir)
    truth = json.load(open(Path(data_dir) / "truth.json"))
    ev = pd.read_csv(out / "synteny_events.tsv", sep="\t")
    checks = []

    def check(desc, ok, detail=""):
        checks.append(bool(ok))
        print(f"{'PASS' if ok else 'FAIL'}  {desc}  {detail}")

    print("-- Synteny between the graphs")
    used = set()
    for t in truth["rearrangements"]:
        typ = {"deletion_in_b": "missing_in_b"}.get(t["type"], t["type"])
        cand = ev[(ev.type == typ) & (ev.a_chrom == t["a_chrom"])]
        if typ == "fission":
            hit = cand[(cand.a_start - t["a_break"]).abs() <= tol]
            ok = len(hit) == 1 and set(hit.iloc[0].b_chrom.split("+")) == set(t["b_chroms"])
            det = f"(break {hit.a_start.tolist()} vs {t['a_break']})"
        else:
            hit = cand[((cand.a_start - t["a_start"]).abs() <= tol) & ((cand.a_end - t["a_end"]).abs() <= tol)]
            ok = len(hit) == 1 and ("b_chrom" not in t or hit.iloc[0].b_chrom == t["b_chrom"])
            det = f"({cand[['a_start', 'a_end']].values.tolist()} vs {t['a_start']}-{t['a_end']})"
        used |= set(hit.index)
        check(f"{t['type']} on {t['a_chrom']} found within {tol} bp", ok, det)
    extra = ev[~ev.index.isin(used)]
    check("no other synteny events", extra.empty, f"({len(extra)} extra)")

    print("-- Sites and SV polarisation")
    for sp in cfg["species"]:
        tsv = pd.DataFrame(truth["species"][sp]["svs"])
        sites = pd.read_csv(out / f"{sp}_sites.tsv", sep="\t")
        sv = sites[sites.type == "SV_presence_absence"]
        pol = pd.read_csv(out / f"{sp}_sv_polarised.tsv", sep="\t")
        poly = tsv[tsv.apply(lambda r: r.ref_has_sequence and min(r.freq.values()) < 1 or
                             (not r.ref_has_sequence and max(r.freq.values()) > 0), axis=1)]
        found, right, naive_right = 0, 0, 0
        for _, t in poly.iterrows():
            m = pol[(pol.chrom == t.chrom) & ((pol.ref_start - t.ref_pos).abs() <= 2) & ((pol.length - t.length).abs() <= 2)]
            if len(m):
                found += 1
                right += m.iloc[0].polarised_call == t.true_event
                naive_right += m.iloc[0].naive_call_vs_reference == t.true_event
        check(f"{sp}: at least 95% of variable SVs found as sites", found >= 0.95 * len(poly), f"({found}/{len(poly)})")
        check(f"{sp}: at least 90% of SVs polarised correctly", right >= 0.9 * found,
              f"({right}/{found}; reference-only call {naive_right}/{found})")

    print("-- Selection")
    sw = pd.read_csv(out / "sweep_candidates.tsv", sep="\t")
    w = cfg["selection"]["window"]
    for sp in cfg["species"]:
        for t in truth["species"][sp]["sweeps"]:
            hit = sw[(sw.species == sp) & (sw.breed == t["breed"]) & (sw.chrom == t["chrom"]) &
                     ((sw.start - t["ref_start"]).abs() <= w) & ((sw.end - t["ref_end"]).abs() <= w)]
            check(f"{sp} sweep in {t['breed']} on {t['chrom']} found", len(hit) == 1,
                  f"({sw[['breed', 'chrom', 'start', 'end']].values.tolist()} vs {t['ref_start']}-{t['ref_end']})")
    n_true = sum(len(truth["species"][s]["sweeps"]) for s in cfg["species"])
    check("no other sweep candidates", len(sw) == n_true, f"({len(sw)} candidates)")
    fixed = pd.read_csv(out / "fixed_differences.tsv", sep="\t")
    fsv = fixed[fixed.type.str.startswith("SV")]
    for sp in cfg["species"]:
        for t in truth["species"][sp]["fixed_differences"]:
            hit = fsv[(fsv.species == sp) & (fsv.chrom == t["chrom"]) & ((fsv.ref_start - t["ref_pos"]).abs() <= 2)]
            check(f"{sp}: planted fixed SV ({t['planted']}) found", len(hit) == 1)
    # a sweep fixes every allele in one breed, so an SV inside a planted sweep can also come out fixed
    def in_sweep(r):
        return any(r.chrom == t["chrom"] and t["ref_start"] <= r.ref_start <= t["ref_end"]
                   for t in truth["species"][r.species]["sweeps"])
    other = fsv[~fsv.apply(in_sweep, axis=1)] if len(fsv) else fsv
    n_planted = sum(len(truth["species"][s]["fixed_differences"]) for s in cfg["species"])
    check("no other fixed SVs outside the planted sweep", len(other) == n_planted,
          f"({len(fsv)} fixed SVs, {len(fsv) - len(other)} inside the sweep)")

    print("-- Genes")
    comp = pd.read_csv(out / "gene_comparison.tsv", sep="\t").set_index("gene")
    want = {"G_inv": "inverted", "G_del": "absent_in_b", "G_trans": "translocated", "G_dup": "duplicated_in_a"}
    for g, st in want.items():
        check(f"{g} is {st}", comp.loc[g, "status"] == st, f"({comp.loc[g, 'status']})")
    check("both chicken copies of G_dup flagged", comp.loc["G_dup_copy2", "status"] == "duplicated_in_a")
    genes_a = pd.read_csv(Path(data_dir) / cfg["species"][list(cfg["species"])[0]]["genes"], sep="\t").set_index("gene")
    false = []
    for g, r in comp[comp.status != "conserved"].iterrows():
        if g in want or g == "G_dup_copy2":
            continue
        inside = any(t.get("a_chrom") == genes_a.loc[g, "chrom"] and t.get("a_start", -1) <= genes_a.loc[g, "start"]
                     and genes_a.loc[g, "end"] <= t.get("a_end", -1) for t in truth["rearrangements"])
        if not inside:
            false.append(g)
    check("no gene outside a planted event flagged", not false, f"({false})")
    eff = pd.read_csv(out / "turkey_sv_gene_effects.tsv", sep="\t")
    gf = eff[eff.gene == "G_fix"]
    check("G_fix SV is exonic and fixed in BB", len(gf) == 1 and gf.iloc[0].effect == "exonic" and
          gf.iloc[0].carries_sequence_BB == 0 and gf.iloc[0].carries_sequence_HER == 1)

    if real_dir:
        print("-- Real LPA graph")
        s = pd.read_csv(Path(real_dir) / "real_lpa_summary.tsv", sep="\t", header=None, index_col=0)[1]
        check("repeat copies explain path length (r > 0.8)", float(s["correlation"]) > 0.8, f"(r = {s['correlation']})")
        ratio = float(s["bp_per_extra_copy_from_path_lengths"]) / float(s["repeat_unit_bp_from_nodes"])
        check("bp per extra copy within 15% of the repeat unit in the graph", abs(ratio - 1) < 0.15,
              f"({s['bp_per_extra_copy_from_path_lengths']} vs {s['repeat_unit_bp_from_nodes']} bp)")

    print(f"\n{sum(checks)} of {len(checks)} checks passed")
    sys.exit(0 if all(checks) else 1)


if __name__ == "__main__":
    main(*sys.argv[1:5])
