#!/bin/bash
# Submit phyML_local_stats_mollweid_map.m for every combination of
# scenario, variable, and metric.  Each combination becomes its own
# slurm job so they run in parallel.

# To plot additional scenarios, add them to SCENARIO_LIST, e.g.:
#   SCENARIO_LIST=("ssp585" "ssp126")
SCENARIO_LIST=("ssp585")
VAR_LIST=("U" "V" "T" "Q")
METRIC_LIST=("local_mean" "local_std" "qntl_975")

for scenario in "${SCENARIO_LIST[@]}"; do
    for var_name in "${VAR_LIST[@]}"; do
        for metric_name in "${METRIC_LIST[@]}"; do
            job_name="map_${scenario}_${var_name}_${metric_name}"
            echo "Submitting: scenario=${scenario}, var_name=${var_name}, metric_name=${metric_name}"

            sbatch --job-name="${job_name}" \
                   -o "slurm_files/stdout.%j" \
                   -e "slurm_files/stderr.%j" \
                   --time=02:00:00 \
                   --partition=fdr \
                   --nodes=1 \
                   --ntasks-per-node=4 \
                   --wrap="source /etc/profile.d/modules.sh && module load matlab/2023a && date && matlab -nodisplay -nosplash -nodesktop -r \"var_name='${var_name}'; metric_name='${metric_name}'; scenario='${scenario}'; phyML_local_stats_mollweid_map\" && date"
        done
    done
done
