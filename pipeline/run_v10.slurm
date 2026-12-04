#!/bin/bash
#SBATCH --job-name=xqtl_v10
#SBATCH -A pi_kruglyak
#SBATCH -p pi_kruglyak
#SBATCH --qos=highp
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=36:00:00
#SBATCH -o /u/project/kruglyak/bruni/projects/xQTLpaper/v8/runs/v10_slurm_%j.log
# V10: v9's settings run clean, with the §19 peak rules applied BEFORE §16-18
# and the two declared hold-out pools removed. Counts and AFDs are NOT
# recomputed: runs/v9/cache is hardlinked in, which is the documented warm
# start and is safe because the inputs and thresholds are v9's.   -Claude 2026-12-03
set -euo pipefail
export PATH=/u/home/b/bruni/.conda/envs/genomicsV2/bin:$PATH
# OpenBLAS grabs one arena per core and dies on this stack; the driver is
# single-threaded R anyway (the parallelism is data.table's).
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
P=/u/project/kruglyak/bruni/projects/xQTLpaper
RUN=$P/v8/runs/v10
mkdir -p "$RUN"
if [ ! -d "$RUN/cache" ]; then
  cp -al "$P/v8/runs/v9/cache" "$RUN/cache"
  echo "warm start: hardlinked $(ls "$RUN/cache" | wc -l) cache files from runs/v9"
fi
cd "$P/files_v10"
echo "host $(hostname) | R $(Rscript -e 'cat(R.version.string)') | start $(date)"
Rscript xQTL_analysis10.R
echo "end $(date)"
