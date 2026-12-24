#!/bin/bash
# all pickers of both development files; writes results/diagnosis_*.txt
O=$HOME/Repos/uno-next/experiments/instruments; F=$O/diag/features; H=$(dirname "$(realpath "$0")"); mkdir -p $H/results; export POLARS_MAX_THREADS=4 OPENBLAS_NUM_THREADS=1
one() { a=""; for p in local gaussian segment profile; do [ -e $F/$p/$2/report.json ] && a="$a $p=$F/$p/$2/features.tsv"; done; uv run -q --no-project --with polars --with numpy python $H/diagnose.py $O/diag/ref_$1.tsv $a > $H/results/diagnosis_$1.txt; }
one TTOF_A LFQ_TTOF6600_DDA_Condition_A_Sample_Alpha_01; one Synapt_A LFQ_Waters_SynaptXS_DDA_Condition_A_Sample_Beta_01
