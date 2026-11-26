#BSUB -G compute-ccdg
#BSUB -q ccdg
#BSUB -a "docker(pl92297/signac)"
#BSUB -J "l.paullee Poisson"
#BSUB -e /scratch1/fs1/ccdg/l.paullee/dynamic_qtl_pseudobulk_hits/error/Poisson_top_lead_only_scores_CHUNK.err
#BSUB -o /scratch1/fs1/ccdg/l.paullee/dynamic_qtl_pseudobulk_hits/out/Poisson_top_lead_only_scores_CHUNK.out
#BSUB -n 5
#BSUB -M 32GB
#BSUB -R 'select[mem>32GB] rusage[mem=32GB] span[hosts=1]'

# LSF job template for one chunk; CHUNK is filled in by 04_submit_chunks.sh
R --vanilla --quiet --args CHUNK < 04_poisson_interaction.R
