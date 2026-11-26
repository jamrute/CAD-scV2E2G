#!/bin/bash
# Submit one Poisson interaction job per peak chunk. Run from 02_qtl_discovery/07_dynamic_caqtl/.
# Jobs append to one results file, so remove any previous output first.

out_file=/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/interaction_test_scores_lead_only.txt
rm -f "${out_file}"

# The original run submitted the first 81 chunks of chunk_names.txt
head -n 81 /ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/chunks_pb_hits/chunk_names.txt | while read chunk
do
  sed -e "s/CHUNK/${chunk}/g" < 04_poisson_interaction.lsf.sh | bsub
  echo "${chunk}"
done
