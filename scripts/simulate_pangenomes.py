#!/usr/bin/env python
"""Simulate pangenome graphs for two related bird species, with a known answer.

A shared ancestor with four chromosomes splits into "chicken" (species A)
and "turkey" (species B). On the way:

* each lineage gets its own point mutations (about 4% difference between
  the species);
* turkey gets an inversion, a deletion, a translocation, and a fission of
  ancestral chromosome 2 into two chromosomes (real chicken chromosome 2 is
  two chromosomes in turkey);
* chicken gets a tandem duplication of a region with a gene in it.

Inside each species there are two breeds with eight haplotypes each, SNPs
and structural variants (presence/absence of 200-3000 bp). Some SVs are
deletions of ancestral sequence, others insertions of new sequence. The
reference assembly does not always carry the ancestral allele, so a
naive "deletion compared to the reference" call is often wrong.

Two signals of selection are planted:
* a selective sweep in chicken breed WL on chr1 (40-80 kb): all WL
  haplotypes are identical there;
* a deletion that removes an exon of gene G_fix, fixed in turkey breed BB
  and absent in breed HER.

Output per species: a GFA 1.0 graph with one reference path and 16
haplotype paths per chromosome, a gene table on reference coordinates,
and truth.json with everything that was planted.

Usage: python scripts/simulate_pangenomes.py <out_dir> <seed> [substitutions per lineage, default 0.02]
"""
import json
import sys
from pathlib import Path

import numpy as np

BASES = np.array(list("ACGT"))
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
KB = 1000

ANC_LEN = {"1": 300 * KB, "2": 240 * KB, "3": 200 * KB, "4": 120 * KB}
LINEAGE_SUBST = 0.02

# Species karyotypes as lists of ancestral segments (anc_chr, start, end, strand).
SPECIES = {
    "chicken": {
        "chr1": [("1", 0, 300 * KB, 1)],
        "chr2": [("2", 0, 240 * KB, 1)],
        "chr3": [("3", 0, 200 * KB, 1)],
        "chr4": [("4", 0, 95 * KB, 1), ("4", 80 * KB, 95 * KB, 1), ("4", 95 * KB, 120 * KB, 1)],
    },
    "turkey": {
        "chr1": [("1", 0, 100 * KB, 1), ("1", 100 * KB, 150 * KB, -1), ("1", 150 * KB, 220 * KB, 1),
                 ("1", 235 * KB, 300 * KB, 1)],
        "chr2": [("2", 0, 130 * KB, 1)],
        "chr5": [("2", 130 * KB, 240 * KB, 1)],
        "chr3": [("3", 0, 60 * KB, 1), ("3", 100 * KB, 200 * KB, 1)],
        "chr4": [("4", 0, 50 * KB, 1), ("3", 60 * KB, 100 * KB, 1), ("4", 50 * KB, 120 * KB, 1)],
    },
}
BREEDS = {"chicken": ["WL", "RIR"], "turkey": ["BB", "HER"]}
REF_NAME = {"chicken": "GGref", "turkey": "MGref"}
HAPS_PER_BREED = 8

# Planted genes in ancestral coordinates (chr, start, end).
PLANTED_GENES = {
    "G_inv": ("1", 112 * KB, 124 * KB),    # inside the turkey inversion
    "G_del": ("1", 222 * KB, 232 * KB),    # inside the turkey deletion
    "G_dup": ("4", 82 * KB, 92 * KB),      # inside the chicken duplication
    "G_trans": ("3", 70 * KB, 84 * KB),    # inside the translocated segment
    "G_fix": ("2", 40 * KB, 50 * KB),      # exon deleted, fixed in turkey breed BB
}
BREAKPOINTS = {"1": [100, 150, 220, 235], "2": [130], "3": [60, 100], "4": [50, 80, 95]}

SNP_RATE = 1 / 400
SV_PER_100KB = 8
FST = 0.1
SWEEP = {"species": "chicken", "breed": "WL", "chrom": "chr1", "start": 40 * KB, "end": 80 * KB}


def revcomp(s):
    return "".join(COMP[c] for c in reversed(s))


def mutate(rng, seq, rate):
    arr = np.array(list(seq))
    idx = np.where(rng.random(len(arr)) < rate)[0]
    for i in idx:
        arr[i] = rng.choice([b for b in "ACGT" if b != arr[i]])
    return "".join(arr)


def make_genes(rng):
    """Planted genes plus random ones that avoid breakpoints."""
    genes = {}
    for g, (c, s, e) in PLANTED_GENES.items():
        genes[g] = (c, s, e)
    taken = {c: [(s - 2 * KB, e + 2 * KB) for g, (cc, s, e) in genes.items() if cc == c] for c in ANC_LEN}
    for c in ANC_LEN:
        for b in BREAKPOINTS[c]:
            taken[c].append((b * KB - 4 * KB, b * KB + 4 * KB))
    n = 0
    tries = 0
    while n < 36 and tries < 5000:
        tries += 1
        c = rng.choice(list(ANC_LEN))
        length = int(rng.integers(3 * KB, 9 * KB))
        s = int(rng.integers(2 * KB, ANC_LEN[c] - length - 2 * KB))
        e = s + length
        if any(not (e + 2 * KB < a or s - 2 * KB > b) for a, b in taken[c]):
            continue
        taken[c].append((s, e))
        n += 1
        genes[f"G{n:02d}"] = (c, s, e)
    out = {}
    for g, (c, s, e) in genes.items():
        nex = int(rng.integers(3, 6))
        cuts = np.sort(rng.choice(np.arange(s + 200, e - 200, 50), size=2 * nex, replace=False))
        exons = [(int(cuts[2 * i]), int(cuts[2 * i + 1])) for i in range(nex)]
        exons[0] = (s, exons[0][1])
        exons[-1] = (exons[-1][0], e)
        out[g] = {"anc_chr": c, "start": s, "end": e, "strand": int(rng.choice([1, -1])), "exons": exons}
    return out


def build_species_genome(name, lineage_seq, genes):
    """Species chromosomes (before within-species variation) and gene positions on them."""
    chroms, gene_pos = {}, []
    for chrom, segs in SPECIES[name].items():
        parts, offset, seg_map = [], 0, []
        for (c, s, e, strand) in segs:
            piece = lineage_seq[c][s:e]
            parts.append(piece if strand == 1 else revcomp(piece))
            seg_map.append((c, s, e, strand, offset))
            for g, gi in genes.items():
                if gi["anc_chr"] == c and gi["start"] >= s and gi["end"] <= e:
                    def tr(x):
                        return offset + (x - s) if strand == 1 else offset + (e - x)
                    ex = sorted((min(tr(a), tr(b)), max(tr(a), tr(b))) for a, b in gi["exons"])
                    copy = sum(1 for p in gene_pos if p["gene"] == g)
                    gene_pos.append({"gene": g if copy == 0 else f"{g}_copy{copy + 1}", "ortholog_group": g,
                                     "chrom": chrom, "start": min(tr(gi["start"]), tr(gi["end"])),
                                     "end": max(tr(gi["start"]), tr(gi["end"])), "strand": gi["strand"] * strand,
                                     "exons": ex})
            offset += e - s
        chroms[chrom] = {"seq": "".join(parts), "segments": seg_map}
    return chroms, gene_pos


def species_to_anc(chrom_info, x):
    for (c, s, e, strand, off) in chrom_info["segments"]:
        if off <= x < off + (e - s):
            return c, (s + (x - off)) if strand == 1 else (e - (x - off))
    return None, None


def plan_variation(rng, name, chroms, genes_sp):
    """SNPs and SVs per chromosome, in species coordinates."""
    plan = {}
    fix_gene = next(g for g in genes_sp if g["gene"] == "G_fix")
    for chrom, info in chroms.items():
        L = len(info["seq"])
        svs, busy = [], []
        # breakpoints in species coordinates: keep SVs away from them
        for (c, s, e, strand, off) in info["segments"]:
            busy += [(off - 3 * KB, off + 3 * KB), (off + e - s - 3 * KB, off + e - s + 3 * KB)]
        if name == "turkey" and chrom == fix_gene["chrom"]:
            ex = fix_gene["exons"][1]
            svs.append({"kind": "ancestral", "start": ex[0] - 150, "end": ex[1] + 150, "planted": "G_fix_exon_deletion"})
            busy.append((ex[0] - 500, ex[1] + 500))
        for g in genes_sp:   # keep random SVs out of the planted genes
            if g["chrom"] == chrom and g["ortholog_group"] in PLANTED_GENES:
                busy.append((g["start"] - 500, g["end"] + 500))
        n_sv = rng.poisson(SV_PER_100KB * L / (100 * KB))
        tries = 0
        while sum(1 for s in svs if "planted" not in s) < n_sv and tries < 2000:
            tries += 1
            length = int(np.exp(rng.uniform(np.log(200), np.log(3000))))
            pos = int(rng.integers(2 * KB, L - length - 2 * KB))
            end = pos + length
            if any(not (end + 200 < a or pos - 200 > b) for a, b in busy):
                continue
            kind = "ancestral" if rng.random() < 0.5 else "novel"
            sv = {"kind": kind, "start": pos, "end": end if kind == "ancestral" else pos}
            if kind == "novel":
                sv["seq"] = "".join(rng.choice(BASES, size=length))
                end = pos + 1
            busy.append((pos, end))
            svs.append(sv)
        svs.sort(key=lambda s: s["start"])
        # SNPs outside SV intervals
        n_snp = rng.binomial(L, SNP_RATE)
        snp_pos = np.sort(rng.choice(np.arange(500, L - 500), size=n_snp, replace=False))
        sv_iv = [(s["start"] - 30, max(s["end"], s["start"] + 1) + 30) for s in svs]
        keep = []
        j = 0
        for p in snp_pos:
            while j < len(sv_iv) and sv_iv[j][1] < p:
                j += 1
            if j < len(sv_iv) and sv_iv[j][0] <= p <= sv_iv[j][1]:
                continue
            if keep and p - keep[-1] < 3:
                continue
            keep.append(int(p))
        plan[chrom] = {"svs": svs, "snps": keep}
    return plan


def draw_genotypes(rng, n_sites, breeds):
    """Breed allele frequencies (Balding-Nichols) and haplotype alleles, 1 = alt/presence."""
    p0 = rng.uniform(0.05, 0.95, n_sites)
    a = p0 * (1 - FST) / FST
    b = (1 - p0) * (1 - FST) / FST
    geno = {}
    for br in breeds:
        pb = rng.beta(a, b)
        geno[br] = (rng.random((HAPS_PER_BREED, n_sites)) < pb).astype(np.int8)
    return geno


def build_graph(rng, name, chroms, plan, genes_sp, out):
    """Write the GFA and return reference-coordinate gene table and truth bits."""
    breeds = BREEDS[name]
    node_seq, edges, paths = [], set(), {}
    ref_gene_rows, sv_truth, sweep_truth, fixed_truth = [], [], [], []
    coord_maps = {}

    def new_node(seq):
        node_seq.append(seq)
        return len(node_seq)

    for chrom, info in chroms.items():
        seq = info["seq"]
        svs, snps = plan[chrom]["svs"], plan[chrom]["snps"]
        sites = [("snp", p) for p in snps] + [("sv", i) for i in range(len(svs))]
        sites.sort(key=lambda t: t[1] if t[0] == "snp" else svs[t[1]]["start"])
        n = len(sites)
        geno = draw_genotypes(rng, n, breeds)
        ref_allele = np.zeros(n, dtype=np.int8)
        for k, (kind, v) in enumerate(sites):
            if kind == "sv":
                sv = svs[v]
                ref_allele[k] = 1 if rng.random() < 0.5 else 0      # 1 = reference carries the sequence
                if sv.get("planted") == "G_fix_exon_deletion":
                    ref_allele[k] = 1
                    geno["BB"][:, k] = 0
                    geno["HER"][:, k] = 1
        if name == SWEEP["species"] and chrom == SWEEP["chrom"]:
            in_win = [k for k, (kind, v) in enumerate(sites)
                      if SWEEP["start"] <= (v if kind == "snp" else svs[v]["start"]) < SWEEP["end"]]
            g = geno[SWEEP["breed"]]
            g[:, in_win] = g[0, in_win]
        # walk the chromosome and create nodes
        hap_names = [f"{REF_NAME[name]}#0#{chrom}"] + [f"{br}{h + 1:02d}#1#{chrom}" for br in breeds
                                                         for h in range(HAPS_PER_BREED)]
        hap_alleles = [ref_allele] + [geno[br][h] for br in breeds for h in range(HAPS_PER_BREED)]
        walks = [[] for _ in hap_names]
        ref_pos, sp_to_ref = 0, []          # (species_pos, ref_pos) at segment starts
        cursor = 0

        def add_backbone(a, b):
            nonlocal ref_pos
            if b <= a:
                return
            nid = new_node(seq[a:b])
            sp_to_ref.append((a, ref_pos, b - a, True))
            ref_pos += b - a
            for w in walks:
                w.append(nid)

        for k, (kind, v) in enumerate(sites):
            if kind == "snp":
                p = v
                add_backbone(cursor, p)
                r = new_node(seq[p])
                alt = new_node(rng.choice([c for c in "ACGT" if c != seq[p]]))
                sp_to_ref.append((p, ref_pos, 1, True))
                ref_pos += 1
                for w, al in zip(walks, hap_alleles):
                    w.append(alt if al[k] == 1 and w is not walks[0] else r)
                cursor = p + 1
            else:
                sv = svs[v]
                add_backbone(cursor, sv["start"])
                if sv["kind"] == "ancestral":
                    x = seq[sv["start"]:sv["end"]]
                    cursor = sv["end"]
                else:
                    x = sv["seq"]
                    cursor = sv["start"]
                nid = new_node(x)
                ref_start = ref_pos
                if ref_allele[k] == 1:
                    if sv["kind"] == "ancestral":
                        sp_to_ref.append((sv["start"], ref_pos, len(x), True))
                    ref_pos += len(x)
                elif sv["kind"] == "ancestral":
                    sp_to_ref.append((sv["start"], ref_pos, len(x), False))
                for w, al in zip(walks, hap_alleles):
                    if al[k] == 1:
                        w.append(nid)
                freqs = {br: float(geno[br][:, k].mean()) for br in breeds}
                sv_truth.append({"chrom": chrom, "ref_pos": ref_start, "length": len(x),
                                 "origin": sv["kind"], "ref_has_sequence": bool(ref_allele[k]),
                                 "true_event": "deletion" if sv["kind"] == "ancestral" else "insertion",
                                 "planted": sv.get("planted", ""), "freq": freqs, "node": nid})
                if sv.get("planted"):
                    fixed_truth.append(sv_truth[-1])
        add_backbone(cursor, len(seq))
        for nm, w in zip(hap_names, walks):
            paths[nm] = w
            for x, y in zip(w[:-1], w[1:]):
                edges.add((x, y))
        coord_maps[chrom] = sp_to_ref
        if name == SWEEP["species"] and chrom == SWEEP["chrom"]:
            sweep_truth.append({"chrom": chrom, "ref_start": sp2ref(sp_to_ref, SWEEP["start"]),
                                "ref_end": sp2ref(sp_to_ref, SWEEP["end"]), "breed": SWEEP["breed"]})

    for g in genes_sp:
        cm = coord_maps[g["chrom"]]
        ref_gene_rows.append({**g, "start": sp2ref(cm, g["start"]), "end": sp2ref(cm, g["end"]),
                              "exons": [(sp2ref(cm, a), sp2ref(cm, b)) for a, b in g["exons"]]})
    with open(out / f"{name}.gfa", "w") as fh:
        fh.write("H\tVN:Z:1.0\n")
        for i, s in enumerate(node_seq, 1):
            fh.write(f"S\t{i}\t{s}\n")
        for x, y in sorted(edges):
            fh.write(f"L\t{x}\t+\t{y}\t+\t0M\n")
        for nm, w in paths.items():
            fh.write(f"P\t{nm}\t{','.join(f'{n}+' for n in w)}\t*\n")
    with open(out / f"{name}_genes.tsv", "w") as fh:
        fh.write("gene\tortholog_group\tchrom\tstart\tend\tstrand\texons\n")
        for g in ref_gene_rows:
            ex = ",".join(f"{a}-{b}" for a, b in g["exons"])
            fh.write(f"{g['gene']}\t{g['ortholog_group']}\t{g['chrom']}\t{g['start']}\t{g['end']}\t{g['strand']}\t{ex}\n")
    return coord_maps, sv_truth, sweep_truth, fixed_truth, len(node_seq)


def sp2ref(cm, x):
    """Species coordinate to reference-path coordinate (nearest mapped base)."""
    best = 0
    for (sp, rp, ln, present) in cm:
        if sp <= x:
            if present:
                best = rp + min(x - sp, ln)
            else:
                best = rp
        else:
            break
    return int(best)


def main(out_dir, seed, subst=LINEAGE_SUBST):
    subst = float(subst)
    rng = np.random.default_rng(int(seed))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    anc = {c: "".join(rng.choice(BASES, size=L)) for c, L in ANC_LEN.items()}
    genes = make_genes(rng)
    truth = {"seed": int(seed), "substitutions_per_lineage": subst, "species": {}}
    maps = {}
    for name in SPECIES:
        lineage = {c: mutate(rng, s, subst) for c, s in anc.items()}
        chroms, genes_sp = build_species_genome(name, lineage, genes)
        plan = plan_variation(rng, name, chroms, genes_sp)
        cm, sv_truth, sweep_truth, fixed_truth, n_nodes = build_graph(rng, name, chroms, plan, genes_sp, out)
        maps[name] = cm
        truth["species"][name] = {"n_nodes": n_nodes, "svs": sv_truth, "sweeps": sweep_truth,
                                  "fixed_differences": fixed_truth,
                                  "chrom_lengths_ref": {c: v[-1][1] + v[-1][2] for c, v in cm.items()}}
    A, B = maps["chicken"], maps["turkey"]
    truth["rearrangements"] = [
        {"type": "inversion", "a_chrom": "chr1", "a_start": sp2ref(A["chr1"], 100 * KB), "a_end": sp2ref(A["chr1"], 150 * KB),
         "b_chrom": "chr1"},
        {"type": "deletion_in_b", "a_chrom": "chr1", "a_start": sp2ref(A["chr1"], 220 * KB), "a_end": sp2ref(A["chr1"], 235 * KB)},
        {"type": "translocation", "a_chrom": "chr3", "a_start": sp2ref(A["chr3"], 60 * KB), "a_end": sp2ref(A["chr3"], 100 * KB),
         "b_chrom": "chr4"},
        {"type": "fission", "a_chrom": "chr2", "a_break": sp2ref(A["chr2"], 130 * KB), "b_chroms": ["chr2", "chr5"]},
        {"type": "duplication_in_a", "a_chrom": "chr4", "a_start": sp2ref(A["chr4"], 80 * KB), "a_end": sp2ref(A["chr4"], 110 * KB)},
    ]
    truth["planted_genes"] = {"G_inv": "inverted", "G_del": "absent_in_b", "G_dup": "duplicated_in_a",
                              "G_trans": "translocated", "G_fix": "exon_deletion_fixed_in_BB"}
    truth["groups"] = BREEDS
    json.dump(truth, open(out / "truth.json", "w"), indent=1)
    for name in SPECIES:
        t = truth["species"][name]
        print(f"{name}: {t['n_nodes']} nodes, {len(t['svs'])} SVs")


if __name__ == "__main__":
    main(*sys.argv[1:4])
