#!/bin/bash
set -euo pipefail
for p in inputs/*; do printf '%s\t%s\n' "$p" "$(readlink "$p")"; done >provenance/links.tsv
sha256sum inputs/*.tsv inputs/sample-info.txt inputs/expression_weighted_samples/{gene_ids.txt,gene_index.tsv,gene_embeddings.npy,summary.json,{cancer373,gut}/{expression_aligned.npy,sample_ids.txt,sample_vectors.npy}} inputs/binary_L2/{sample_labels_and_folds.tsv,oof_predictions.tsv,controls/gene_permutation*.npy,models/*full_data.joblib} inputs/original/{gut_predictions.tsv,thresholds.tsv,gut_metrics.tsv,models/C1.joblib} inputs/internal/{gene_features/{C2_*/gene*,C5a_*/pooled/gene*,C7/*},sample_features/{C2_*,C4_*,C5a_*,C7}/sample*,binary/{C2_*,C5a_*,C7}/LogisticRegression.tsv} >provenance/inputs.sha256
