#!/usr/bin/env python
"""What the graph variation does to genes, within and between species.

Within a species: every presence/absence SV is placed against the gene
models on the reference path. It can remove (or add) exon sequence, fall in
an intron, or lie between genes. The polarised call from step 02 says
whether the variant is a deletion or an insertion, and the breed
frequencies say how common it is.

Between species: the exons of every chicken gene are looked up in the
turkey reference through k-mers that are unique in turkey. A gene can be
conserved, sit in an inverted or translocated segment, be missing from
turkey, or have two chicken copies that hit the same turkey gene.

Usage: python scripts/04_genes.py <settings.yaml> <data_dir> <out_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pangraph import kmers, read_gfa
from importlib import import_module

syn = import_module("02_synteny")


def load_genes(path):
    g = pd.read_csv(path, sep="\t")
    g["exon_list"] = g.exons.apply(lambda s: [tuple(map(int, e.split("-"))) for e in s.split(",")])
    return g


def sv_effects(sites, pol, genes, groups):
    rows = []
    sv = sites[sites.type == "SV_presence_absence"].merge(pol[["site", "polarised_call"]], on="site", how="left")
    for _, s in sv.iterrows():
        a, b = s.ref_start, max(s.ref_end, s.ref_start + 1)
        hit = genes[(genes.chrom == s.chrom) & (genes.start < b) & (genes.end > a)]
        if hit.empty:
            effect, gene = "intergenic", ""
        else:
            g = hit.iloc[0]
            gene = g.gene
            in_exon = any(e0 < b and e1 > a for e0, e1 in g.exon_list)
            effect = "exonic" if in_exon else "intronic"
        row = {"site": s.site, "chrom": s.chrom, "ref_start": s.ref_start, "length": s.max_len_diff,
               "event": s.polarised_call, "gene": gene, "effect": effect}
        for gr in groups:
            row[f"carries_sequence_{gr}"] = s[f"present_{gr}"]
        rows.append(row)
    return pd.DataFrame(rows)


def compare_genes(genes_a, ref_a, ref_b, genes_b, events, k):
    kb, pb, cb, sb, nb = syn.genome_kmers(ref_b, k)
    ub, cnt = np.unique(kb, return_counts=True)
    single = ub[cnt == 1]
    m = np.isin(kb, single)
    kb, pb, cb, sb = kb[m], pb[m], cb[m], sb[m]
    order = np.argsort(kb)
    kb_s = kb[order]
    rows = []
    for _, g in genes_a.iterrows():
        seq = "".join(ref_a[g.chrom][e0:e1] for e0, e1 in g.exon_list)
        km, _, st = kmers(seq, k)
        idx = np.searchsorted(kb_s, km)
        idx = np.clip(idx, 0, len(kb_s) - 1)
        ok = kb_s[idx] == km
        if ok.sum() < 20:
            rows.append({"gene": g.gene, "a_chrom": g.chrom, "a_start": g.start, "hits": int(ok.sum()),
                         "b_chrom": "", "b_pos": np.nan, "b_gene": "", "status": "absent_in_b"})
            continue
        j = order[idx[ok]]
        chroms = pd.Series(np.array(nb)[cb[j]])
        bc = chroms.mode()[0]
        bpos = int(np.median(pb[j][chroms.values == bc]))
        bg = genes_b[(genes_b.chrom == bc) & (genes_b.start <= bpos) & (genes_b.end >= bpos)]
        status = "conserved"
        for _, e in events[events.a_chrom == g.chrom].iterrows():
            if e.a_start - 1000 <= g.start and g.end <= e.a_end + 1000:
                if e.type == "inversion":
                    status = "inverted"
                elif e.type == "translocation":
                    status = "translocated"
        rows.append({"gene": g.gene, "a_chrom": g.chrom, "a_start": g.start, "hits": int(ok.sum()), "b_chrom": bc,
                     "b_pos": bpos, "b_gene": bg.gene.iloc[0] if len(bg) else "", "status": status})
    df = pd.DataFrame(rows)
    dup = df[df.b_gene != ""].groupby("b_gene").gene.transform("count")
    df.loc[dup[dup > 1].index, "status"] = "duplicated_in_a"
    return df


def main(settings_path, data_dir, out_dir):
    cfg = yaml.safe_load(open(settings_path))
    out = Path(out_dir)
    sp = list(cfg["species"])
    genes, refs = {}, {}
    for s in sp:
        sc = cfg["species"][s]
        genes[s] = load_genes(Path(data_dir) / sc["genes"])
        seqs, paths = read_gfa(Path(data_dir) / sc["gfa"])
        refs[s] = syn.ref_paths(seqs, paths, sc["ref_sample"])
        sites = pd.read_csv(out / f"{s}_sites.tsv", sep="\t")
        pol = pd.read_csv(out / f"{s}_sv_polarised.tsv", sep="\t")
        eff = sv_effects(sites, pol, genes[s], list(sc["groups"]))
        eff.to_csv(out / f"{s}_sv_gene_effects.tsv", sep="\t", index=False)
        print(f"{s}: {eff.effect.value_counts().to_dict()}")
    events = pd.read_csv(out / "synteny_events.tsv", sep="\t")
    comp = compare_genes(genes[sp[0]], refs[sp[0]], refs[sp[1]], genes[sp[1]], events, cfg["synteny"]["k"])
    comp.to_csv(out / "gene_comparison.tsv", sep="\t", index=False)
    print(comp.status.value_counts().to_string())
    print(comp[comp.status != "conserved"].to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:4])
