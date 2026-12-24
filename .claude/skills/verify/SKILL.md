---
name: verify
description: Check the pangenome-synteny analysis before calling a change finished. Use after any edit to scripts or settings, and before updating results or the README.
---

# Verify pangenome-synteny

Work through these steps in order and report the real numbers, including failures.

1. Planted signals (about 1 minute): run `./run_pipeline.sh`. All 23 checks should pass.
2. Other genomes: run `SEED=5 ./run_pipeline.sh` and `SEED=7 ./run_pipeline.sh`, then run the default seed again so that `results/test/` holds the default results.
3. Controls (about 4 minutes): run `python scripts/controls.py`.
   - `empty` must find 0 events, 0 sweeps and 0 flagged genes.
   - `labels` must find 0 sweeps.
   - `repeats` is a known weakness, not a pass or fail. Report the numbers.
4. Changed results: run `git diff --stat results/`. Explain every changed table. The interactive HTML can change without a change in the data.
5. README: check that each number in it still matches the files in `results/`.

## Rules

- Never change a cut-off in `config/settings.yaml` or a tolerance in the checks to make a check pass. Find the cause and ask first.
- The analysis scripts must never read `truth.json`. Only the checks may.
- Do not call the LPA path length check independent. Path length is the sum of the same nodes that are counted as repeat copies.
- Do not claim that insertion or deletion calls work on real genomes while the `repeats` control fails.

## Report

Finish with: what passed, what failed, what is still uncertain, and one result Nargess should look at herself.
