"""Reading GFA pangenome graphs, k-mers, and calling variant sites from paths.

Nothing here is specific to the simulation: the same functions run on the
real LPA graph from the HPRC samples.
"""
import re
from collections import Counter, defaultdict

import numpy as np

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CODE = np.full(256, 255, dtype=np.uint8)
for i, b in enumerate("ACGT"):
    CODE[ord(b)] = i
    CODE[ord(b.lower())] = i


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_gfa(path):
    """Segments {id: seq} and paths {name: [(id, '+'/'-'), ...]} from P and W lines."""
    seqs, paths = {}, {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "S":
                seqs[f[1]] = f[2]
            elif f[0] == "P":
                steps = [(s[:-1], s[-1]) for s in f[2].split(",") if s]
                paths[f[1]] = steps
            elif f[0] == "W":
                name = f"{f[1]}#{f[2]}#{f[3]}"
                steps = [(m.group(2), "+" if m.group(1) == ">" else "-") for m in re.finditer(r"([<>])([^<>]+)", f[6])]
                paths[name] = steps
    return seqs, paths


def node_seq(seqs, node, orient):
    s = seqs[node]
    return s if orient == "+" else revcomp(s)


def path_sequence(seqs, steps):
    return "".join(node_seq(seqs, n, o) for n, o in steps)


def path_offsets(seqs, steps):
    """Start coordinate of each step along the path."""
    off = np.zeros(len(steps) + 1, dtype=np.int64)
    for i, (n, o) in enumerate(steps):
        off[i + 1] = off[i] + len(seqs[n])
    return off


def chrom_of(name):
    return name.split("#")[-1] if "#" in name else "locus"


def sample_of(name):
    return name.split("#")[0]


def kmers(seq, k):
    """Canonical k-mers (as 2-bit integers) and their positions; k-mers with N are dropped."""
    a = CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(a) - k + 1
    if n <= 0:
        return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=np.int64)
    bad = np.convolve((a == 255).astype(np.int32), np.ones(k, dtype=np.int32), "valid") > 0
    a = np.where(a == 255, 0, a).astype(np.uint64)
    fw = np.zeros(n, dtype=np.uint64)
    rc = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        fw = fw * np.uint64(4) + a[j:j + n]
        rc = rc + (np.uint64(3) - a[j:j + n]) * (np.uint64(4) ** np.uint64(j))
    canon = np.minimum(fw, rc)
    strand = np.where(fw <= rc, 1, -1)
    keep = ~bad
    return canon[keep], np.arange(n)[keep], strand[keep]


def lis_indices(values):
    """Indices of a longest strictly increasing subsequence."""
    tails, tails_idx, prev = [], [], [-1] * len(values)
    import bisect
    for i, v in enumerate(values):
        j = bisect.bisect_left(tails, v)
        if j == len(tails):
            tails.append(v)
            tails_idx.append(i)
        else:
            tails[j] = v
            tails_idx[j] = i
        prev[i] = tails_idx[j - 1] if j > 0 else -1
    out, i = [], tails_idx[-1] if tails_idx else -1
    while i >= 0:
        out.append(i)
        i = prev[i]
    return out[::-1]


def orient_path(steps, ref_anchor_orient):
    """Flip a path if most of its anchor nodes run against the reference."""
    agree = sum(1 for n, o in steps if n in ref_anchor_orient and o == ref_anchor_orient[n])
    disagree = sum(1 for n, o in steps if n in ref_anchor_orient and o != ref_anchor_orient[n])
    if disagree > agree:
        return [(n, "-" if o == "+" else "+") for n, o in reversed(steps)]
    return steps


def call_sites(seqs, paths, ref_name, member_names):
    """Variant sites between consecutive core anchors.

    Anchors are nodes visited exactly once by every path in the set and in
    the same order as the reference. Between two neighbouring anchors each
    path has an allele: the walk of nodes between them. Positions where not
    all paths agree are sites.
    """
    names = [ref_name] + [m for m in member_names if m != ref_name]
    counts = {nm: Counter(n for n, o in paths[nm]) for nm in names}
    ref = paths[ref_name]
    core = [n for n, o in ref if all(counts[nm][n] == 1 for nm in names)]
    ref_orient = {n: o for n, o in ref if n in set(core)}
    oriented = {nm: orient_path(paths[nm], ref_orient) if nm != ref_name else ref for nm in names}
    rank = {n: i for i, n in enumerate(core)}
    keep = set(core)
    for nm in names:
        seq_ranks = [rank[n] for n, o in oriented[nm] if n in keep]
        anchors_in_path = [n for n, o in oriented[nm] if n in keep]
        good = {anchors_in_path[i] for i in lis_indices(seq_ranks)}
        keep &= good
    anchors = [n for n in core if n in keep]
    pos = {nm: {n: i for i, (n, o) in enumerate(oriented[nm]) if n in keep} for nm in names}
    ref_off = path_offsets(seqs, ref)
    ref_idx = {n: i for i, (n, o) in enumerate(ref)}
    sites = []
    for a, b in zip(anchors[:-1], anchors[1:]):
        alleles = {}
        for nm in names:
            i, j = pos[nm][a], pos[nm][b]
            alleles[nm] = tuple(oriented[nm][i + 1:j])
        if len(set(alleles.values())) == 1:
            continue
        ia, ib = ref_idx[a], ref_idx[b]
        groups = defaultdict(list)
        for nm, al in alleles.items():
            groups[al].append(nm)
        lens = {al: sum(len(seqs[n]) for n, o in al) for al in groups}
        sites.append({"left": a, "right": b, "ref_start": int(ref_off[ia + 1]), "ref_end": int(ref_off[ib]),
                      "ref_allele": alleles[ref_name], "alleles": dict(groups), "allele_len": lens})
    return sites, anchors


def classify(site):
    lens = list(site["allele_len"].values())
    if max(lens) - min(lens) >= 50:
        if len(lens) == 2 and min(lens) == 0:
            return "SV_presence_absence"
        return "SV_complex"
    if all(x == 1 for x in lens):
        return "SNP"
    return "indel_or_MNP"


def copy_numbers(paths, names, min_paths=2):
    """Nodes visited more than once by at least `min_paths` paths, with visits per path."""
    per = {nm: Counter(n for n, o in paths[nm]) for nm in names}
    multi = Counter()
    for nm in names:
        for n, c in per[nm].items():
            if c > 1:
                multi[n] += 1
    nodes = [n for n, c in multi.items() if c >= min_paths]
    return {nm: {n: per[nm][n] for n in nodes} for nm in names}, nodes
