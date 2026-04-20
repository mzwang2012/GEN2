#!/bin/bash
# Submit phyML_local_stats_time.m for all scenarios.
# opt is fixed to 'lsdm' (the ML variant to evaluate against rd/cr);
# change OPT_LIST if you need to summarise a different ML variant.

OPT_LIST=("lsdm")
SCENARIO_LIST=("ssp585" "ssp126")

for opt in "${OPT_LIST[@]}"; do
    for scenario in "${SCENARIO_LIST[@]}"; do
        job_name="stats_time_${opt}_${scenario}"
        echo "Submitting: opt=${opt}, scenario=${scenario}"

        sbatch --job-name="${job_name}" \
               -o "slurm_files/stdout.%j" \
               -e "slurm_files/stderr.%j" \
               --time=04:00:00 \
               --partition=fdr \
               --nodes=1 \
               --ntasks-per-node=4 \
               --wrap="source /etc/profile.d/modules.sh && module load matlab/2023a && date && matlab -nodisplay -nosplash -nodesktop -r \"opt='${opt}'; scenario='${scenario}'; phyML_local_stats_time\" && date"
    done
done
