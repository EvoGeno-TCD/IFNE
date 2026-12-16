#!/usr/bin/env bash
# Rerun of the IFNE topology tests with corrected constraints.
# Same model as the unconstrained run (from topology_test.iqtree), 5 independent
# searches per constraint; the best-scoring tree of each is kept.
set -euo pipefail
ALN=Large_IFN_Gene_Tree_LINSI_trimmed.fasta
MODEL="Q.BIRD+G4"

for H in H1_IFNE_IFNA H2_IFNE_IFNB H3_IFNE_IFNK H4_IFNE_IFNWT \
         H5_IFNE_IFNAWT_marsupial H5b_IFNE_IFNAWT; do
  iqtree2 -s "$ALN" -m "$MODEL" -g "$H.constraint" --runs 5 -pre "$H" -redo
done

# unconstrained.treefile = the existing ML tree (rerun it with --runs 5 too if possible)
cat unconstrained.treefile H1_IFNE_IFNA.treefile H2_IFNE_IFNB.treefile \
    H3_IFNE_IFNK.treefile H4_IFNE_IFNWT.treefile \
    H5_IFNE_IFNAWT_marsupial.treefile H5b_IFNE_IFNAWT.treefile > candidate_trees.tre

iqtree2 -s "$ALN" -m "$MODEL" -z candidate_trees.tre -n 0 -zb 10000 -au -pre topology_test_v2 -redo
# Results: USER TREES table in topology_test_v2.iqtree (tree order as in candidate_trees.tre)
