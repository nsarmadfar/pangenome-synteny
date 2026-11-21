#!/usr/bin/env python
"""Selective sweeps and fixed differences between breeds, measured on graph sites.

Every site in the graph (SNP or SV) counts as one locus. For each breed:
expected heterozygosity 2p(1-p) per site, averaged in windows along the
reference path. A window where one breed has lost most of its diversity
(below sweep_ratio of its own genome median) while the other breed keeps it
is a sweep candidate; neighbouring windows are merged. Windows with fewer
than min_sites sites (such as the short last window of a chromosome) are
not tested. Hudson's Fst between
the breeds is reported per window, and single sites with an allele
frequency difference of at least fixed_min_diff are fixed differences.

Usage: python scripts/03_selection.py <settings.yaml> <data_dir> <out_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


def hudson_fst(p1, p2, n1, n2):
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    return num, den


def main(settings_path, data_dir, out_dir):
    cfg = yaml.safe_load(open(settings_path))
    sc = cfg["selection"]
    out = Path(out_dir)
    win_rows, sweep_rows, fixed_rows = [], [], []
    for sp, scfg in cfg["species"].items():
        sites = pd.read_csv(out / f"{sp}_sites.tsv", sep="\t")
        g1, g2 = list(scfg["groups"])
        n = 8   # haplotypes per breed in this data set; read from the paths in a real analysis
        for g in (g1, g2):
            sites[f"H_{g}"] = 2 * sites[f"alt_{g}"] * (1 - sites[f"alt_{g}"])
        num, den = hudson_fst(sites[f"alt_{g1}"], sites[f"alt_{g2}"], n, n)
        sites["fst_num"], sites["fst_den"] = num, den
        sites["window"] = sites.ref_start // sc["window"]
        w = sites.groupby(["chrom", "window"]).agg(n_sites=("site", "size"), H1=(f"H_{g1}", "mean"),
                                                   H2=(f"H_{g2}", "mean"), fn=("fst_num", "sum"),
                                                   fd=("fst_den", "sum")).reset_index()
        w["fst"] = (w.fn / w.fd).clip(lower=0)
        w["start"] = w.window * sc["window"]
        w["end"] = w.start + sc["window"]
        w["species"] = sp
        m1, m2 = w.H1.median(), w.H2.median()
        w["H1_rel"], w["H2_rel"] = w.H1 / m1, w.H2 / m2
        w = w.rename(columns={"H1": f"H_{g1}", "H2": f"H_{g2}", "H1_rel": f"Hrel_{g1}", "H2_rel": f"Hrel_{g2}"})
        win_rows.append(w.drop(columns=["fn", "fd"]))
        for g, other in [(g1, g2), (g2, g1)]:
            flag = ((w[f"Hrel_{g}"] < sc["sweep_ratio"]) & (w[f"Hrel_{other}"] >= sc["other_ratio"]) &
                    (w.n_sites >= sc["min_sites"]))
            cur = None
            for _, r in w[flag].sort_values(["chrom", "start"]).iterrows():
                if cur and cur["chrom"] == r.chrom and r.start <= cur["end"]:
                    cur["end"] = int(r.end)
                    cur["windows"] += 1
                else:
                    if cur:
                        sweep_rows.append(cur)
                    cur = {"species": sp, "breed": g, "chrom": r.chrom, "start": int(r.start), "end": int(r.end), "windows": 1}
            if cur:
                sweep_rows.append(cur)
        d = (sites[f"alt_{g1}"] - sites[f"alt_{g2}"]).abs()
        for _, r in sites[d >= sc["fixed_min_diff"]].iterrows():
            fixed_rows.append({"species": sp, "site": r.site, "chrom": r.chrom, "ref_start": r.ref_start, "type": r.type,
                               "length": r.max_len_diff, "breed1": g1, "alt_breed1": r[f"alt_{g1}"],
                               "breed2": g2, "alt_breed2": r[f"alt_{g2}"]})
    win = pd.concat(win_rows)
    win.round(4).to_csv(out / "diversity_windows.tsv", sep="\t", index=False)
    sweeps = pd.DataFrame(sweep_rows)
    sweeps.to_csv(out / "sweep_candidates.tsv", sep="\t", index=False)
    fixed = pd.DataFrame(fixed_rows)
    fixed.to_csv(out / "fixed_differences.tsv", sep="\t", index=False)
    print(sweeps.to_string(index=False))
    print(fixed.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:4])
