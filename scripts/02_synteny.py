#!/usr/bin/env python
"""Synteny between the two pangenome graphs, and which SVs are insertions or deletions.

1. Anchors: k-mers that occur once in the turkey reference path and at most
   twice in the chicken one (so a duplicated chicken region can still be
   seen twice).
2. Synteny blocks: anchors chained along chicken coordinates when they stay
   on the same turkey chromosome, the same relative strand, and within
   max_gap of each other in both genomes.
3. Events from the block layout: inversions, translocations, fissions,
   sequence missing in turkey, and duplications in chicken.
4. Polarising SVs: a presence/absence SV in one species is a deletion if
   its sequence is also found in the other species (the sequence is
   ancestral), and an insertion if it is not. The cut-off is not fixed: it
   is calibrated on the genome itself, because the share of k-mers that
   survive depends on how far apart the two species are. The result is
   compared with what you would call from the reference assembly alone.

Usage: python scripts/02_synteny.py <settings.yaml> <data_dir> <out_dir>
"""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pangraph import chrom_of, kmers, path_sequence, read_gfa, sample_of


def ref_paths(seqs, paths, ref_sample):
    return {chrom_of(nm): path_sequence(seqs, st) for nm, st in paths.items() if sample_of(nm) == ref_sample}


def genome_kmers(chroms, k):
    ks, ps, cs, ss = [], [], [], []
    for i, (c, s) in enumerate(sorted(chroms.items())):
        km, pos, st = kmers(s, k)
        ks.append(km)
        ps.append(pos)
        ss.append(st)
        cs.append(np.full(len(km), i))
    names = sorted(chroms)
    return np.concatenate(ks), np.concatenate(ps), np.concatenate(cs), np.concatenate(ss), names


def anchors(A, B, k):
    ka, pa, ca, sa, na = genome_kmers(A, k)
    kb, pb, cb, sb, nb = genome_kmers(B, k)
    ub, cnt = np.unique(kb, return_counts=True)
    single_b = ub[cnt == 1]
    ua, cnta = np.unique(ka, return_counts=True)
    ok_a = ua[cnta <= 2]
    m = np.isin(ka, single_b) & np.isin(ka, ok_a)
    ka, pa, ca, sa = ka[m], pa[m], ca[m], sa[m]
    order = np.argsort(kb)
    idx = np.searchsorted(kb[order], ka)
    j = order[idx]
    df = pd.DataFrame({"a_chrom": np.array(na)[ca], "a_pos": pa, "b_chrom": np.array(nb)[cb[j]], "b_pos": pb[j],
                       "strand": sa * sb[j]})
    return df.sort_values(["a_chrom", "a_pos"]).reset_index(drop=True)


def chain(anc, max_gap):
    blocks = []
    for a_chrom, g in anc.groupby("a_chrom", sort=True):
        open_blocks = []
        for a_pos, b_chrom, b_pos, strand in g[["a_pos", "b_chrom", "b_pos", "strand"]].itertuples(index=False):
            still = []
            for blk in open_blocks:
                if a_pos - blk["a_last"] > max_gap:
                    blocks.append(blk)
                else:
                    still.append(blk)
            open_blocks = still
            placed = False
            for blk in open_blocks:
                if blk["b_chrom"] != b_chrom or blk["strand"] != strand:
                    continue
                db = (b_pos - blk["b_last"]) * strand
                if 0 < db <= max_gap:
                    blk["a_last"], blk["b_last"] = a_pos, b_pos
                    blk["b_min"], blk["b_max"] = min(blk["b_min"], b_pos), max(blk["b_max"], b_pos)
                    blk["n"] += 1
                    blk["pairs"].append((a_pos, b_pos))
                    placed = True
                    break
            if not placed:
                open_blocks.append({"a_chrom": a_chrom, "a_start": a_pos, "a_last": a_pos, "b_chrom": b_chrom,
                                    "b_last": b_pos, "b_min": b_pos, "b_max": b_pos, "strand": strand, "n": 1,
                                    "pairs": [(a_pos, b_pos)]})
        blocks += open_blocks
    df = pd.DataFrame(blocks).rename(columns={"a_last": "a_end", "b_min": "b_start", "b_max": "b_end"})
    df = df.drop(columns=["b_last"])
    return df.sort_values(["a_chrom", "a_start"]).reset_index(drop=True)


def runs_of(blocks):
    runs = []
    for _, b in blocks.iterrows():
        if runs and runs[-1]["b_chrom"] == b.b_chrom:
            runs[-1]["blocks"].append(b)
        else:
            runs.append({"b_chrom": b.b_chrom, "blocks": [b]})
    return runs


def find_events(blocks, chrom_len):
    ev = []
    for a_chrom, g in blocks.groupby("a_chrom"):
        g = g.sort_values("a_start").reset_index(drop=True)
        runs = runs_of(g)
        # translocations: a run flanked on both sides by runs on the same other chromosome
        main_runs = []
        for i, r in enumerate(runs):
            if 0 < i < len(runs) - 1 and runs[i - 1]["b_chrom"] == runs[i + 1]["b_chrom"] != r["b_chrom"]:
                ev.append({"type": "translocation", "a_chrom": a_chrom, "a_start": int(r["blocks"][0].a_start),
                           "a_end": int(r["blocks"][-1].a_end), "b_chrom": r["b_chrom"],
                           "detail": f"segment sits on {r['b_chrom']} in species B, flanks on {runs[i - 1]['b_chrom']}"})
            else:
                main_runs.append(r)
        moved = [(e["a_start"], e["a_end"]) for e in ev if e["type"] == "translocation" and e["a_chrom"] == a_chrom]
        # merge neighbouring main runs on the same chromosome (split by a translocation)
        merged = []
        for r in main_runs:
            if merged and merged[-1]["b_chrom"] == r["b_chrom"]:
                merged[-1]["blocks"] += r["blocks"]
            else:
                merged.append({"b_chrom": r["b_chrom"], "blocks": list(r["blocks"])})
        big = [r for r in merged if sum(b.a_end - b.a_start for b in r["blocks"]) > 0.2 * chrom_len[a_chrom]]
        if len(big) >= 2:
            for r1, r2 in zip(big[:-1], big[1:]):
                brk = (r1["blocks"][-1].a_end + r2["blocks"][0].a_start) // 2
                ev.append({"type": "fission", "a_chrom": a_chrom, "a_start": int(brk), "a_end": int(brk),
                           "b_chrom": f"{r1['b_chrom']}+{r2['b_chrom']}",
                           "detail": f"{a_chrom} of species A is {r1['b_chrom']} and {r2['b_chrom']} in species B"})
        for r in merged:
            bl = r["blocks"]
            lens = Counter()
            for b in bl:
                lens[b.strand] += b.a_end - b.a_start
            major = lens.most_common(1)[0][0]
            for i, b in enumerate(bl):
                if b.strand != major and 0 < i < len(bl) - 1:
                    ev.append({"type": "inversion", "a_chrom": a_chrom, "a_start": int(b.a_start), "a_end": int(b.a_end),
                               "b_chrom": r["b_chrom"], "detail": "block on the opposite strand inside a syntenic run"})
            for b1, b2 in zip(bl[:-1], bl[1:]):
                if b1.strand != b2.strand or b1.strand != major:
                    continue
                a_gap = b2.a_start - b1.a_end
                b_gap = (b2.b_start - b1.b_end) if major == 1 else (b1.b_start - b2.b_end)
                if any(b1.a_end <= m0 and m1 <= b2.a_start for m0, m1 in moved):
                    continue          # the gap is a translocated segment, reported above
                if a_gap - b_gap > 5000 and -1000 < b_gap < 3000:
                    ev.append({"type": "missing_in_b", "a_chrom": a_chrom, "a_start": int(b1.a_end), "a_end": int(b2.a_start),
                               "b_chrom": r["b_chrom"], "detail": f"{a_gap} bp in A, {max(b_gap, 0)} bp in B"})
    # duplications in A: two A blocks hitting an overlapping B interval
    for b_chrom, g in blocks.groupby("b_chrom"):
        rows = list(g.itertuples())
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                x, y = rows[i], rows[j]
                lo, hi = max(x.b_start, y.b_start), min(x.b_end, y.b_end)
                if hi - lo >= 5000:
                    a_pos = [a for blk in (x, y) for a, b in blk.pairs if lo <= b <= hi]
                    ev.append({"type": "duplication_in_a", "a_chrom": x.a_chrom, "a_start": int(min(a_pos)),
                               "a_end": int(max(a_pos)), "b_chrom": b_chrom,
                               "detail": f"{hi - lo} bp of {b_chrom}:{lo}-{hi} found twice in species A"})
    # keep the header when nothing is found, so the next steps can still read the file
    return pd.DataFrame(ev, columns=["type", "a_chrom", "a_start", "a_end", "b_chrom", "detail"])


def calibrate(ref_me, other_kmers, k, cfg, rng):
    """Expected share of shared k-mers for ancestral sequence and for new sequence.

    Ancestral: random windows of this species' reference path (almost all of
    it is old sequence). New: the same windows shuffled, which keeps base
    composition but removes homology. The cut-off sits halfway between.
    """
    chroms = list(ref_me)
    anc, new = [], []
    for _ in range(cfg["calibration_windows"]):
        c = chroms[rng.integers(len(chroms))]
        s0 = int(rng.integers(0, len(ref_me[c]) - cfg["window_len"]))
        w = ref_me[c][s0:s0 + cfg["window_len"]]
        km, _, _ = kmers(w, k)
        anc.append(np.isin(km, other_kmers).mean())
        sh = "".join(rng.permutation(list(w)))
        km, _, _ = kmers(sh, k)
        new.append(np.isin(km, other_kmers).mean())
    a, n = float(np.median(anc)), float(np.median(new))
    return {"ancestral_share": a, "new_share": n, "cutoff": (a + n) / 2}


def polarise(sv_seqs, sites, other_kmers, k, cal, min_kmers):
    rows = []
    for _, s in sites[sites.type == "SV_presence_absence"].iterrows():
        km, _, _ = kmers(sv_seqs[s.site], k)
        frac = float(np.isin(km, other_kmers).mean()) if len(km) else np.nan
        if len(km) < min_kmers:
            call = "unclear"
        else:
            call = "deletion" if frac >= cal["cutoff"] else "insertion"
        naive = "deletion" if s.ref_has_sequence else "insertion"
        rows.append({"site": s.site, "chrom": s.chrom, "ref_start": s.ref_start, "length": s.max_len_diff,
                     "share_kmers_in_other_species": round(frac, 4), "polarised_call": call,
                     "naive_call_vs_reference": naive})
    return pd.DataFrame(rows)


def main(settings_path, data_dir, out_dir):
    cfg = yaml.safe_load(open(settings_path))
    out = Path(out_dir)
    sp = list(cfg["species"])
    a_name, b_name = sp[0], sp[1]
    graphs = {s: read_gfa(Path(data_dir) / cfg["species"][s]["gfa"]) for s in sp}
    refs = {s: ref_paths(*graphs[s], cfg["species"][s]["ref_sample"]) for s in sp}
    sc = cfg["synteny"]
    anc = anchors(refs[a_name], refs[b_name], sc["k"])
    blocks = chain(anc, sc["max_gap"])
    blocks = blocks[(blocks.n >= sc["min_anchors"]) & (blocks.a_end - blocks.a_start >= sc["min_block"])]
    blocks = blocks.reset_index(drop=True)
    blocks.drop(columns=["pairs"]).to_csv(out / "synteny_blocks.tsv", sep="\t", index=False)
    chrom_len = {c: len(s) for c, s in refs[a_name].items()}
    events = find_events(blocks, chrom_len)
    events.to_csv(out / "synteny_events.tsv", sep="\t", index=False)
    json.dump({"a": {c: len(s) for c, s in refs[a_name].items()}, "b": {c: len(s) for c, s in refs[b_name].items()},
               "a_name": a_name, "b_name": b_name}, open(out / "chrom_lengths.json", "w"))

    pc = cfg["polarise"]
    for me, other in [(a_name, b_name), (b_name, a_name)]:
        seqs_o, _ = graphs[other]
        km_o = np.unique(np.concatenate([kmers(s, pc["k"])[0] for s in seqs_o.values() if len(s) >= pc["k"]] +
                                        [kmers(s, pc["k"])[0] for s in refs[other].values()]))
        sites = pd.read_csv(out / f"{me}_sites.tsv", sep="\t")
        sv_seqs = json.load(open(out / f"{me}_sv_sequences.json"))
        cal = calibrate(refs[me], km_o, pc["k"], pc, np.random.default_rng(3))
        json.dump(cal, open(out / f"{me}_polarise_calibration.json", "w"), indent=1)
        pol = polarise(sv_seqs, sites, km_o, pc["k"], cal, pc["min_kmers"])
        pol.to_csv(out / f"{me}_sv_polarised.tsv", sep="\t", index=False)
        agree = (pol.polarised_call == pol.naive_call_vs_reference).mean()
        print(f"{me}: cut-off {cal['cutoff']:.3f} (ancestral {cal['ancestral_share']:.3f}, new {cal['new_share']:.4f}); "
              f"{len(pol)} SVs; {pol.polarised_call.value_counts().to_dict()}; "
              f"naive reference-based call agrees for {agree:.0%}")
    print(f"{len(anc)} anchors, {len(blocks)} synteny blocks")
    print(events.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:4])
