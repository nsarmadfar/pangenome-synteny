#!/usr/bin/env python
"""Run the same graph code on a real pangenome graph: the human LPA locus.

The graph (data/real/LPA.gfa, from the odgi test data) has 13 paths: the
CHM13 assembly and two haplotypes each from six HPRC samples. LPA carries
the KIV-2 repeat, a ~5.5 kb unit that is present in very different numbers
of copies between people. In a graph, a repeat like this is a set of nodes
that a path walks through again and again.

Steps:
1. call sites between core anchors with chm13 as reference, as for the
   simulated birds;
2. count how often each haplotype passes through the repeated nodes, as an
   estimate of the number of repeat copies;
3. check that estimate against something independent: if the counts are
   right, path length should grow by one repeat unit per extra copy.

Usage: python scripts/06_real_lpa.py <settings.yaml> <out_dir>
"""
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pangraph import call_sites, classify, copy_numbers, read_gfa


def main(settings_path, out_dir):
    cfg = yaml.safe_load(open(settings_path))["real"]
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    seqs, paths = read_gfa(cfg["gfa"])
    names = list(paths)
    ref = next(n for n in names if n.startswith(cfg["ref_sample"]))
    sites, anchors = call_sites(seqs, paths, ref, names)
    types = Counter(classify(s) for s in sites)
    pd.DataFrame([{"type": t, "n": n} for t, n in types.most_common()]).to_csv(out / "real_lpa_site_types.tsv", sep="\t", index=False)

    cn, nodes = copy_numbers(paths, names)
    unit = sum(len(seqs[n]) for n in nodes)
    rows = []
    for nm in names:
        v = np.array([cn[nm][n] for n in nodes])
        rows.append({"path": nm, "sample": nm.split("__")[0], "path_length": sum(len(seqs[n]) for n, o in paths[nm]),
                     "repeat_copies": int(np.median(v)), "min_visits": int(v.min()), "max_visits": int(v.max())})
    df = pd.DataFrame(rows).sort_values("repeat_copies")
    slope, intercept = np.polyfit(df.repeat_copies, df.path_length, 1)
    r = np.corrcoef(df.repeat_copies, df.path_length)[0, 1]
    df.to_csv(out / "real_lpa_copy_number.tsv", sep="\t", index=False)
    summary = {"paths": len(names), "nodes": len(seqs), "core_anchors": len(anchors), "sites": len(sites),
               "repeat_nodes": len(nodes), "repeat_unit_bp_from_nodes": unit,
               "bp_per_extra_copy_from_path_lengths": round(float(slope)), "correlation": round(float(r), 3)}
    pd.Series(summary).to_csv(out / "real_lpa_summary.tsv", sep="\t", header=False)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.3, 1]})
    labels = [f"{s}  ({p.split('tig')[-1].lstrip('0')})" for s, p in zip(df["sample"], df.path)]
    a1.barh(labels, df.repeat_copies, color=["#c0392b" if s == "chm13" else "#3b6ea8" for s in df["sample"]])
    a1.set_xlabel("passes through the repeat nodes (= estimated KIV-2 copies)")
    a1.tick_params(axis="y", labelsize=8)
    a1.set_title("Repeat copies per haplotype in the LPA graph", fontsize=10)
    a2.scatter(df.repeat_copies, df.path_length / 1000, color="#3b6ea8")
    xx = np.array([df.repeat_copies.min(), df.repeat_copies.max()])
    a2.plot(xx, (slope * xx + intercept) / 1000, color="#888", lw=1)
    a2.set_xlabel("estimated repeat copies")
    a2.set_ylabel("haplotype path length (kb)")
    a2.set_title(f"{slope / 1000:.2f} kb per extra copy (repeat nodes: {unit / 1000:.2f} kb)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "real_lpa_copy_number.png", dpi=140)
    print(pd.Series(summary).to_string())
    print(df[["sample", "path_length", "repeat_copies"]].to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
