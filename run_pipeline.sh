#!/usr/bin/env bash
# Compare two pangenome graphs: synteny, SV polarisation, selection, gene effects.
#
#   ./run_pipeline.sh            default seed -> results/test/
#   SEED=7 ./run_pipeline.sh     another simulated pair of species
#
set -euo pipefail

SETTINGS=config/settings.yaml
DATA=data/test
OUT=results/test
REAL=results/real
SEED=${SEED:-2026}

echo "== 1. Simulate chicken and turkey pangenome graphs (seed $SEED)"
python scripts/simulate_pangenomes.py "$DATA" "$SEED"

echo "== 2. Call sites in each graph"
python scripts/01_sites.py "$SETTINGS" "$DATA" "$OUT"

echo "== 3. Synteny between the graphs and SV polarisation"
python scripts/02_synteny.py "$SETTINGS" "$DATA" "$OUT"

echo "== 4. Sweeps and fixed differences between breeds"
python scripts/03_selection.py "$SETTINGS" "$DATA" "$OUT"

echo "== 5. Effects on genes, within and between species"
python scripts/04_genes.py "$SETTINGS" "$DATA" "$OUT"

echo "== 6. Figures"
python scripts/05_visualize.py "$SETTINGS" "$DATA" "$OUT"

echo "== 7. Real graph: the human LPA locus"
python scripts/06_real_lpa.py "$SETTINGS" "$REAL"

echo "== 8. Check the results against the planted truth"
python scripts/check_test_results.py "$SETTINGS" "$DATA" "$OUT" "$REAL"
echo "Done."
