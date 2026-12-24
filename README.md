# pangenome-synteny

A comparison of the pangenome graphs of two related species. It looks at synteny between the graphs, whether structural variants are insertions or deletions, sweeps and fixed differences between breeds, and what the variation does to genes. There are also some figures that show the differences.

## How this project was made

I made this project with the help of Claude, an AI assistant from Anthropic. I chose the question. Claude designed the analysis, wrote the code and the tests, and wrote the first version of this README. I read the results and figures, checked whether they made biological sense, and asked for changes when something looked wrong. When this README says "I", it means this shared work, but the code and most of the analysis choices are Claude's.

## Why

A pangenome graph puts many genome assemblies of one species together, so structural variants show up as bubbles and alternative routes instead of being lost against one reference genome. Most tools work inside one graph. Comparing the graphs of two species, for example chicken and turkey, is much less developed, and so is showing the differences in a way people can read.

I wanted to see which parts of that comparison can be built without a ready-made tool, and where it gets hard. So the code for reading the graphs, calling sites and comparing them is written directly in Python instead of using an existing pangenome tool.

I don't have chicken and turkey pangenome graphs here, and they are too big to build in this environment. So the main test is a simulation where I know the answer. It has two small bird-like genomes with breeds, structural variants and rearrangements that I put in on purpose. After that I ran the same code on a real pangenome graph of a human locus, to see whether it also works on real data.

## Questions

1. Can I find the synteny blocks between two graphs, and the inversions, translocations, fissions, deletions and duplications that separate them?
2. For a structural variant inside one species, can the other species tell me whether it is an insertion or a deletion, even when the reference assembly carries the derived allele?
3. Can I see a selective sweep and a fixed difference between breeds using graph sites (SNPs and SVs together)?
4. Which genes are affected, inside a species and between the two species?
5. Does the same code work on a real graph?

## Steps

1. `simulate_pangenomes.py` makes the two species and writes a GFA graph for each, with a reference path and 16 haplotype paths per chromosome, a gene table and the truth.
2. `01_sites.py` calls variant sites in each graph. Anchors are nodes that every path passes through exactly once and in the same order. Between two neighbouring anchors, each path has an allele (the walk of nodes in between), and where the paths disagree there is a site. Sites are labelled SNP, small indel or SV, and allele frequencies are counted per breed.
3. `02_synteny.py` finds k-mers shared by the two reference paths, chains them into synteny blocks, and reads events from the block layout. It also polarises the SVs (see below).
4. `03_selection.py` computes diversity per breed in 20 kb windows and Hudson's Fst between the breeds, flags windows where one breed has lost most of its diversity, and lists sites where the breeds are fixed for different alleles.
5. `04_genes.py` places every SV against the gene models, and looks up the exons of every chicken gene in turkey.
6. `05_visualize.py` makes the figures, including an interactive dot plot.
7. `06_real_lpa.py` runs the site calling and a repeat count on the real graph.
8. `check_test_results.py` compares everything with the truth.

`controls.py` is run separately (`python scripts/controls.py`, about 4 minutes) and tests where the method fails.

A few decisions I made:

The synteny anchors are k-mers that occur once in turkey and at most twice in chicken. If I had asked for unique k-mers in both, the duplicated chicken region would have had no anchors at all, and the duplication would have been invisible.

To polarise an SV, I look up the k-mers of its sequence in the other species. If the sequence is there, it is old, and the haplotypes without it carry a deletion. If it isn't, the sequence is new and the SV is an insertion. I don't use a fixed cut-off between the two. Instead I set it from the genome itself, using random windows of the reference (old sequence) and the same windows shuffled (no homology). I did it this way because the share of k-mers that survive depends on how far apart the species are. My first version used a fixed cut-off, and it broke as soon as I made the species more divergent.

A sweep candidate is a window where one breed keeps less than 20% of its usual diversity while the other breed keeps at least half. Windows with fewer than 20 sites are not tested, because the short last window of a chromosome gave a false sweep in one of my tests.

### The simulation

Two species, chicken and turkey, come from an ancestor with four chromosomes (860 kb in total). Each lineage has 2% substitutions, so the species differ at about 4% of sites. This is what I built in.

| Built into the simulation | What the analysis should find |
| --- | --- |
| inversion of 50 kb on turkey chr1 | inversion, breakpoints within 3 kb |
| 15 kb missing from turkey chr1, with gene G_del | sequence missing in turkey; G_del absent |
| 40 kb of ancestral chr3 moved to turkey chr4, with gene G_trans | translocation; G_trans translocated |
| ancestral chr2 split into turkey chr2 and chr5 | fission at the right place |
| 15 kb tandem duplication in chicken chr4, with gene G_dup | duplication; both chicken copies hit one turkey gene |
| about 80 SVs per species, half deletions of old sequence and half insertions of new sequence; the reference assembly carries a random allele | at least 90% polarised correctly |
| all WL haplotypes identical on chicken chr1, 40-80 kb | a sweep in WL there and nowhere else |
| deletion of an exon of G_fix, fixed in turkey breed BB, absent in HER | one fixed SV, in G_fix, exonic |

Real chicken chromosomes 2 and 4 each correspond to two turkey chromosomes, which is why I used a fission.

## How to run

```bash
conda env create -f environment.yml
conda activate pangenome-synteny

./run_pipeline.sh          # under a minute
SEED=7 ./run_pipeline.sh   # another simulated pair of species
python scripts/simulate_pangenomes.py data/test 1 0.06   # more divergent species (12%)
```

Settings are in `config/settings.yaml`. The simulation keeps its own parameters in `scripts/simulate_pangenomes.py`.

## Output

| File | Content |
| --- | --- |
| `results/test/<species>_sites.tsv` | every site with type, length and allele frequency per breed |
| `synteny_blocks.tsv`, `synteny_events.tsv` | blocks and the events read from them |
| `<species>_sv_polarised.tsv`, `<species>_polarise_calibration.json` | insertion or deletion for every SV, and the calibrated cut-off |
| `diversity_windows.tsv`, `sweep_candidates.tsv`, `fixed_differences.tsv` | diversity and Fst per window, sweeps, fixed sites |
| `<species>_sv_gene_effects.tsv`, `gene_comparison.tsv` | SVs in genes, and every chicken gene compared with turkey |
| `synteny_ribbons.png`, `synteny_interactive.html` | synteny figures |
| `sweep_haplotypes.png`, `sv_in_gene.png` | the sweep and the fixed SV |
| `results/real/` | site types, repeat copies and a figure for the LPA graph |

## Limitations

* The simulated genomes are random sequence without repeats or transposons. Real bird genomes have them, and they make both anchoring and site calling much harder. The real LPA graph shows a little of this, but only for one locus.
* Synteny is computed between the two reference paths, not between whole graphs. The graphs themselves are only used for calling sites and polarising SVs. A real graph-to-graph method would also align the alternative routes, which I have not done.
* My site calling only works between nodes that every path passes once. Nested and overlapping variants end up as one multi-allelic site, which is fine for counting but not for interpreting each variant.
* With 8 haplotypes per breed, alleles become fixed by chance quite often. Each run has a few fixed SNPs that nobody planted (8 in chicken with the default seed, two of them inside the sweep), so a single fixed site means little without a window around it or a functional effect.
* The gene comparison looks up exon k-mers in the other reference. It finds missing, moved and duplicated genes, but not smaller changes like a lost exon between species.

## Results on the simulated species

With the default seed, the chicken graph has 6,345 nodes and the turkey graph 5,961.

### Synteny

![synteny ribbons](results/test/synteny_ribbons.png)

The 353,652 k-mer anchors formed 12 synteny blocks. All five planted events were found, and nothing else.

| event | found (chicken coordinates) | planted |
| --- | --- | --- |
| inversion, chr1 | 100,725-149,092 | 100,725-149,118 |
| missing in turkey, chr1 | 218,874-233,907 | 218,907-233,907 |
| fission, chr2 into turkey chr2 + chr5 | break at 135,460 | 135,490 |
| translocation, chr3 to turkey chr4 | 61,727-100,986 | 61,718-101,007 |
| duplication in chicken, chr4 | 84,234-114,214 | 84,235-114,235 |

In my first version the translocation also showed up as "sequence missing in turkey", because from chr3's point of view the segment is simply gone. Now a gap that is explained by a translocation is not reported a second time. The duplication was also missed at first, and was about 2 kb off once found, until I took its edges from the anchors themselves instead of guessing them from the block ends.

The interactive dot plot (`synteny_interactive.html`) shows the same anchors. You can zoom into a breakpoint and see the position in both genomes on hover.

### Insertion or deletion?

All 79 chicken SVs and all 73 turkey SVs were polarised correctly. Calling them from the reference assembly alone ("present in the reference, so the others have a deletion") was right for only 38 of 79 and 35 of 73, so about half. The reason is that the reference carries the new allele about half the time. In a real pangenome this happens too, since a reference genome is just one individual.

For old sequence, about half of the 17-mers were also found in the other species. For new sequence, none were, so the calibrated cut-off came out at 0.25.

### Selection

![sweep](results/test/sweep_haplotypes.png)

There was one sweep candidate, in WL on chr1 at 40-80 kb, which is exactly the planted region (the windows are 20 kb). In the haplotype view the WL rows become identical there, while RIR stays mixed.

The planted exon deletion in G_fix was the only fixed SV. All 8 BB haplotypes skip the SV node, and all 8 HER haplotypes go through it.

![SV in gene](results/test/sv_in_gene.png)

### Genes

36 of 42 chicken genes were conserved in turkey. Of the other six, G_inv was inverted, G_del was missing from turkey, G_trans was translocated, and both chicken copies of G_dup hit the same turkey gene. G25 also came out as translocated. I had not planted it, but it happened to lie in the translocated segment, so that is correct. Within species, 17 chicken SVs and 16 turkey SVs remove or add exon sequence.

## Other simulated studies

I ran everything again with ten other seeds. The first time, nine of them passed all 21 checks. In seed 5, an extra SV came out as fixed between the breeds. It was inside the planted chicken sweep. The sweep fixes every allele in WL, and RIR happened to carry the other allele there. That is a real consequence of a sweep, so the check now allows fixed SVs inside the sweep window. Rerunning seed 5 later also crashed the figure step, because the first fixed SV was not inside a gene. That is fixed too, and all ten seeds now run to the end and pass.

Then I made the species more divergent, because chicken and turkey are further apart than 4%.

| difference between species | chicken SVs right | turkey SVs right | reference-only call | checks passed |
| --- | --- | --- | --- | --- |
| 4% | 62/62 | 60/60 | 28/62, 29/60 | 21/21 |
| 8% | 56/56 | 64/66 | 24/56, 29/66 | 21/21 |
| 12% | 64/68 | 67/69 | 35/68, 31/69 | 21/21 |
| 16% | 72/80 | 55/59 | 42/80, 26/59 | 21/21 |

This is where the fixed cut-off failed in my first version. At 12% divergence it got only 30 of 68 chicken SVs right, worse than the reference-only call. With the calibrated cut-off the accuracy goes down slowly as the species drift apart. That is what you would expect, since fewer k-mers survive and short SVs have less to go on. At 8% the duplication edge was also 3 kb off with the old method, and the short end window gave the false sweep mentioned above.

## How this was checked

The first checks only asked whether the planted signals were found. `scripts/controls.py`, also written with Claude, asks when the pipeline gets it wrong. Each control was run on five simulated pairs of species.

| Control | Expected | Result |
| --- | --- | --- |
| No rearrangements and no sweep | nothing found | 0 events, 0 sweeps, 0 genes flagged |
| Breed names shuffled between haplotypes | the sweep disappears | 0 sweeps |
| New insertions are copies of a repeat that both species carry | insertions still recognised | 0 of 324 correct |

The last control shows a real weakness. The method calls a sequence old if its k-mers occur anywhere in the other species. A new copy of a shared transposon also passes that test, so it is wrongly called a deletion. In real bird genomes this would matter. A better method would ask whether the sequence sits at the same place in the other species.

The checks also found two bugs, both fixed now. The pipeline crashed when there were no rearrangements to report, and the figure step crashed when the first fixed variant was not inside a gene (seed 5).

One earlier claim was too strong. In the LPA graph, path length is not an independent check of the copy number, because it is the sum of the same nodes that are counted as copies. An independent check would need another source, such as read depth or a published copy number for the same samples.

## Real data from the human LPA locus

![LPA](results/real/real_lpa_copy_number.png)

To check the graph code on something real, I used the LPA graph from the odgi test data. It holds the CHM13 assembly and two haplotypes each from six HPRC samples (13 paths, 3,751 nodes). LPA carries the KIV-2 repeat, a unit of about 5.5 kb that people carry in very different numbers of copies.

The site calling found 592 core anchors and 539 sites (412 SNPs, 123 small indels, 4 larger complex variants). 911 nodes are passed more than once by several paths, and these nodes are the repeat. Counting how often each haplotype passes through these nodes gives between 9 and 26 copies.

I also compared that count with the length of each haplotype path. This is a consistency check, not an independent one, because the path length is the sum of the same nodes that are counted as copies. An independent check would need another source, such as read depth. Each extra copy adds 5.36 kb (r = 0.92), and the repeat nodes in the graph add up to 5.72 kb. One HG00733 haplotype sits well below the line, with 24 copies but a short path. Most likely that contig does not cover the whole locus, so path length alone is not a safe measure.

## References

* Li H, Feng X, Chu C (2020) The design and construction of reference pangenome graphs with minigraph. *Genome Biology* 21:265.
* Guarracino A, Heumos S, Nahnsen S, Prins P, Garrison E (2022) ODGI: understanding pangenome graphs. *Bioinformatics* 38:3319-3326. The LPA test graph comes from the odgi repository.
* Hudson RR, Slatkin M, Maddison WP (1992) Estimation of levels of gene flow from DNA sequence data. *Genetics* 132:583-589.
* Dalloul RA, Long JA, Zimin AV, et al. (2010) Multi-platform next-generation sequencing of the domestic turkey (*Meleagris gallopavo*): genome assembly and analysis. *PLoS Biology* 8:e1000475.
