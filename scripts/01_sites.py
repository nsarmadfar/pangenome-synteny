#!/usr/bin/env python
"""Call variant sites in each pangenome graph and get allele frequencies per breed.

For every chromosome the reference path sets the coordinates. Sites are
found between core anchor nodes (see pangraph.call_sites), classified as
SNP, small indel or structural variant, and for each breed the share of
haplotypes that do not carry the reference allele is counted. For
presence/absence SVs the share carrying the sequence is stored too, and the
sequence itself, for the polarisation step.

Usage: python scripts/01_sites.py <settings.yaml> <data_dir> <out_dir>
"""
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pangraph import call_sites, chrom_of, classify, node_seq, read_gfa, sample_of


def group_of(name, groups):
    for g, pat in groups.items():
        if re.search(pat, sample_of(name)):
            return g
    return None


def run_species(sp, cfg, data_dir):
    seqs, paths = read_gfa(Path(data_dir) / cfg["gfa"])
    by_chrom = defaultdict(list)
    for nm in paths:
        by_chrom[chrom_of(nm)].append(nm)
    rows, sv_seqs = [], {}
    for chrom, names in sorted(by_chrom.items()):
        ref = next(n for n in names if sample_of(n) == cfg["ref_sample"])
        sites, anchors = call_sites(seqs, paths, ref, names)
        members = [n for n in names if n != ref]
        groups = {n: group_of(n, cfg["groups"]) for n in members}
        for i, s in enumerate(sites):
            kind = classify(s)
            sid = f"{sp}:{chrom}:{i}"
            row = {"species": sp, "site": sid, "chrom": chrom, "ref_start": s["ref_start"], "ref_end": s["ref_end"],
                   "type": kind, "n_alleles": len(s["alleles"]), "ref_len": s["allele_len"][s["ref_allele"]],
                   "max_len_diff": max(s["allele_len"].values()) - min(s["allele_len"].values())}
            hap_allele = {nm: al for al, nms in s["alleles"].items() for nm in nms}
            for g in cfg["groups"]:
                hs = [n for n in members if groups[n] == g]
                row[f"alt_{g}"] = sum(hap_allele[n] != s["ref_allele"] for n in hs) / len(hs)
            if kind == "SV_presence_absence":
                present = max(s["alleles"], key=lambda al: s["allele_len"][al])
                row["ref_has_sequence"] = s["ref_allele"] == present
                for g in cfg["groups"]:
                    hs = [n for n in members if groups[n] == g]
                    row[f"present_{g}"] = sum(hap_allele[n] == present for n in hs) / len(hs)
                sv_seqs[sid] = "".join(node_seq(seqs, n, o) for n, o in present)
            rows.append(row)
    return pd.DataFrame(rows), sv_seqs


def main(settings_path, data_dir, out_dir):
    cfg = yaml.safe_load(open(settings_path))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for sp, scfg in cfg["species"].items():
        df, sv_seqs = run_species(sp, scfg, data_dir)
        df.round(4).to_csv(out / f"{sp}_sites.tsv", sep="\t", index=False)
        json.dump(sv_seqs, open(out / f"{sp}_sv_sequences.json", "w"))
        print(f"{sp}: {len(df)} sites  " + ", ".join(f"{k} {v}" for k, v in df.type.value_counts().items()))


if __name__ == "__main__":
    main(*sys.argv[1:4])
