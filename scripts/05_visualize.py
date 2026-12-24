#!/usr/bin/env python
"""Figures: synteny ribbons, an interactive dot plot, a sweep, and an SV in a gene.

* synteny_ribbons.png: species A chromosomes on top, species B below, every
  synteny block as a ribbon; inverted blocks cross over, translocations and
  fissions show up as ribbons to another chromosome.
* synteny_interactive.html: the same anchors as a zoomable dot plot, with
  the position in both genomes on hover.
* sweep_haplotypes.png: diversity per breed along chicken chr1 and the
  alleles of every haplotype at every site; a sweep is a block of identical
  rows in one breed.
* sv_in_gene.png: the gene with the largest breed difference for an SV,
  drawn as a small graph: the reference path, the bypass edge that skips
  the SV, and how many haplotypes of each breed take each route.

Usage: python scripts/05_visualize.py <settings.yaml> <data_dir> <out_dir>
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import yaml
from matplotlib.patches import FancyBboxPatch, PathPatch, Rectangle
from matplotlib.path import Path as MPath

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module

syn = import_module("02_synteny")
from pangraph import read_gfa

COL = {"chr1": "#3b6ea8", "chr2": "#d08a2e", "chr3": "#4c9a5f", "chr4": "#a8486a", "chr5": "#7d62b3"}


def offsets(lengths, gap):
    off, x = {}, 0
    for c in sorted(lengths, key=lambda c: (len(c), c)):
        off[c] = x
        x += lengths[c] + gap
    return off, x - gap


def ribbons(blocks, events, lens, out):
    gap = 25000
    oa, ta = offsets(lens["a"], gap)
    ob, tb = offsets(lens["b"], gap)
    sa, sb = 1.0, ta / tb
    fig, ax = plt.subplots(figsize=(12, 4.6))
    ya, yb = 1.0, 0.0
    for c, L in lens["a"].items():
        ax.add_patch(Rectangle((oa[c], ya), L, 0.06, color="#333"))
        ax.text(oa[c] + L / 2, ya + 0.1, f"{lens['a_name']} {c}", ha="center", fontsize=9)
    for c, L in lens["b"].items():
        ax.add_patch(Rectangle((ob[c] * sb, yb - 0.06), L * sb, 0.06, color="#333"))
        ax.text((ob[c] + L / 2) * sb, yb - 0.17, f"{lens['b_name']} {c}", ha="center", fontsize=9)
    for _, b in blocks.iterrows():
        x0, x1 = oa[b.a_chrom] + b.a_start, oa[b.a_chrom] + b.a_end
        y0, y1 = (ob[b.b_chrom] + b.b_start) * sb, (ob[b.b_chrom] + b.b_end) * sb
        if b.strand == -1:
            y0, y1 = y1, y0
        verts = [(x0, ya), (x0, 0.5), (y0, 0.5), (y0, yb), (y1, yb), (y1, 0.5), (x1, 0.5), (x1, ya), (x0, ya)]
        codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4,
                 MPath.CURVE4, MPath.CLOSEPOLY]
        col = "#c0392b" if b.strand == -1 else COL.get(b.a_chrom, "#888")
        ax.add_patch(PathPatch(MPath(verts, codes), facecolor=col, alpha=0.45, edgecolor="none"))
    for _, e in events.iterrows():
        x = oa[e.a_chrom] + (e.a_start + e.a_end) / 2
        label = e.type.replace("_in_b", f" in {lens['b_name']}").replace("_in_a", f" in {lens['a_name']}").replace("_", " ")
        ax.annotate(label, (x, ya + 0.06), xytext=(x, ya + 0.32), ha="center", fontsize=8,
                    arrowprops=dict(arrowstyle="-", color="#555", lw=0.8))
    ax.set_xlim(-gap, ta + gap)
    ax.set_ylim(-0.3, 1.5)
    ax.axis("off")
    ax.set_title("Synteny blocks between the two pangenome graphs (red = inverted)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "synteny_ribbons.png", dpi=140)


def interactive(anc, blocks, lens, out):
    oa, ta = offsets(lens["a"], 25000)
    ob, tb = offsets(lens["b"], 25000)
    a = anc.sample(min(6000, len(anc)), random_state=1)
    fig = go.Figure()
    for strand, col, nm in [(1, "#3b6ea8", "same strand"), (-1, "#c0392b", "opposite strand")]:
        s = a[a.strand == strand]
        fig.add_trace(go.Scattergl(x=s.a_chrom.map(oa) + s.a_pos, y=s.b_chrom.map(ob) + s.b_pos, mode="markers",
                                   marker=dict(size=3, color=col), name=nm,
                                   text=[f"{lens['a_name']} {c}:{p:,}<br>{lens['b_name']} {d}:{q:,}"
                                         for c, p, d, q in zip(s.a_chrom, s.a_pos, s.b_chrom, s.b_pos)],
                                   hoverinfo="text"))
    for c in oa:
        fig.add_vline(x=oa[c], line=dict(color="#bbb", width=1))
    for c in ob:
        fig.add_hline(y=ob[c], line=dict(color="#bbb", width=1))
    fig.update_layout(title="Shared k-mer anchors between the chicken and turkey reference paths (zoom in to see breakpoints)",
                      xaxis=dict(title=f"{lens['a_name']}", tickvals=[oa[c] + lens['a'][c] / 2 for c in oa],
                                 ticktext=list(oa)),
                      yaxis=dict(title=f"{lens['b_name']}", tickvals=[ob[c] + lens['b'][c] / 2 for c in ob],
                                 ticktext=list(ob)),
                      template="simple_white", height=700)
    fig.write_html(out / "synteny_interactive.html", include_plotlyjs="cdn")


def sweep_plot(cfg, data_dir, out, sp="chicken", chrom="chr1", lo=0, hi=130000):
    sc = cfg["species"][sp]
    g1, g2 = list(sc["groups"])
    win = pd.read_csv(out / "diversity_windows.tsv", sep="\t")
    w = win[(win.species == sp) & (win.chrom == chrom)].sort_values("start")
    seqs, paths = read_gfa(Path(data_dir) / sc["gfa"])
    from pangraph import call_sites
    names = [n for n in paths if n.endswith("#" + chrom)]
    ref = next(n for n in names if n.startswith(sc["ref_sample"]))
    sites, _ = call_sites(seqs, paths, ref, names)
    sites = [s for s in sites if lo <= s["ref_start"] < hi]
    haps = sorted([n for n in names if n != ref], key=lambda n: (not n.startswith(g1), n))
    mat = np.array([[0 if next(nm for al, nms in s["alleles"].items() if h in nms for nm in [al]) == s["ref_allele"] else 1
                     for s in sites] for h in haps])
    x = [s["ref_start"] for s in sites]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 5.4), sharex=True, gridspec_kw={"height_ratios": [1, 2.2]})
    a1.step(w.start + 10000, w[f"H_{g1}"], where="mid", label=g1, color="#3b6ea8")
    a1.step(w.start + 10000, w[f"H_{g2}"], where="mid", label=g2, color="#d08a2e")
    a1.set_ylabel("diversity\n(mean 2p(1-p))")
    a1.legend(fontsize=8, ncol=2)
    sw = pd.read_csv(out / "sweep_candidates.tsv", sep="\t")
    for _, r in sw[(sw.species == sp) & (sw.chrom == chrom)].iterrows():
        for a in (a1, a2):
            a.axvspan(r.start, r.end, color="#f2d7d5", zorder=0)
    a2.imshow(mat, aspect="auto", cmap="Greys", interpolation="nearest", extent=[lo, hi, len(haps), 0], vmin=0, vmax=1.4)
    a2.set_yticks(np.arange(len(haps)) + 0.5)
    a2.set_yticklabels([h.split("#")[0] for h in haps], fontsize=6)
    a2.axhline(sum(h.startswith(g1) for h in haps), color="#d08a2e", lw=1.5)
    a2.set_xlabel(f"{sp} {chrom}, position on the reference path (bp)")
    a2.set_title("Alleles of each haplotype at each graph site (dark = not the reference allele); "
                 "the sweep candidate is shaded", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "sweep_haplotypes.png", dpi=140)


def sv_gene_plot(cfg, data_dir, out):
    fixed = pd.read_csv(out / "fixed_differences.tsv", sep="\t")
    fx = fixed[fixed.type.str.startswith("SV")]
    if fx.empty:
        return
    r = fx.iloc[0]
    sp = r.species
    genes = pd.read_csv(Path(data_dir) / cfg["species"][sp]["genes"], sep="\t")
    eff = pd.read_csv(out / f"{sp}_sv_gene_effects.tsv", sep="\t").set_index("site")
    sites = pd.read_csv(out / f"{sp}_sites.tsv", sep="\t").set_index("site")
    s = sites.loc[r.site]
    gname = eff.loc[r.site, "gene"]
    g = genes[genes.gene == gname].iloc[0] if isinstance(gname, str) else None   # NaN: the SV is between genes
    lo = (g.start if g is not None else s.ref_start) - 2000
    hi = (g.end if g is not None else s.ref_end) + 2000
    fig, ax = plt.subplots(figsize=(10, 3.4))
    ax.plot([lo, hi], [0, 0], color="#333", lw=2)
    if g is not None:
        ax.plot([g.start, g.end], [-0.45, -0.45], color="#4c9a5f", lw=1)
        for e in g.exons.split(","):
            e0, e1 = map(int, e.split("-"))
            ax.add_patch(Rectangle((e0, -0.6), e1 - e0, 0.3, color="#4c9a5f"))
        ax.text(g.start, -0.85, f"gene {g.gene}", fontsize=9, color="#2d6b3c")
    ax.add_patch(FancyBboxPatch((s.ref_start, -0.12), s.ref_end - s.ref_start, 0.24, boxstyle="round,pad=0",
                                color="#c0392b", alpha=0.8))
    groups = list(cfg["species"][sp]["groups"])
    present = {gr: s[f"present_{gr}"] for gr in groups}
    t = np.linspace(0, 1, 50)
    xs = s.ref_start - 300 + (s.ref_end - s.ref_start + 600) * t
    ys = 0.9 * np.sin(np.pi * t)
    skip = {gr: 1 - present[gr] for gr in groups}
    ax.plot(xs, ys, color="#555", lw=1 + 6 * max(skip.values()))
    ax.text((s.ref_start + s.ref_end) / 2, 0.95, "edge that skips the SV node", ha="center", fontsize=8)
    lab = "   ".join(f"{gr}: {present[gr] * 8:.0f}/8 haplotypes through the SV node, {skip[gr] * 8:.0f}/8 skip it"
                     for gr in groups)
    ax.set_title(f"{sp} {s.chrom}: {s.max_len_diff} bp SV ({eff.loc[r.site, 'event']}, {eff.loc[r.site, 'effect']})\n{lab}",
                 fontsize=9)
    ax.set_xlim(lo, hi)
    ax.set_ylim(-1.1, 1.3)
    ax.set_yticks([])
    ax.set_xlabel("position on the reference path (bp)")
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "sv_in_gene.png", dpi=140)


def main(settings_path, data_dir, out_dir):
    cfg = yaml.safe_load(open(settings_path))
    out = Path(out_dir)
    lens = json.load(open(out / "chrom_lengths.json"))
    blocks = pd.read_csv(out / "synteny_blocks.tsv", sep="\t")
    events = pd.read_csv(out / "synteny_events.tsv", sep="\t")
    ribbons(blocks, events, lens, out)
    sp = list(cfg["species"])
    refs = {s: syn.ref_paths(*read_gfa(Path(data_dir) / cfg["species"][s]["gfa"]), cfg["species"][s]["ref_sample"]) for s in sp}
    anc = syn.anchors(refs[sp[0]], refs[sp[1]], cfg["synteny"]["k"])
    interactive(anc, blocks, lens, out)
    sweep_plot(cfg, data_dir, out)
    sv_gene_plot(cfg, data_dir, out)
    print("figures written")


if __name__ == "__main__":
    main(*sys.argv[1:4])
