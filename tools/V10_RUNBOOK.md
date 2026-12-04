# v10: peak rules applied before the downstream analyses   (run 2026-12-03)

v10 is the run of record for the journal version of the manuscript. It is v9's
analysis with one structural change and one declared hold-out.

**The change.** Section 19 (the peak rules) runs *before* sections 16 to 18
instead of after them. In v9 the rules were applied to finished output, so the
landscape, candidate and GO analyses all saw the unruled peak set; in v10 they
see the ruled one. Section 19b reads the ruled tables back and stops the run if
the rules were requested and did not succeed, so a run cannot quietly fall back
to the unruled peaks.

The three rules, unchanged from v9:

- `merge_valley` — of two summits on one chromosome in one pool, the lower is
  dropped unless the LOD between them falls below half the smaller summit's.
- `genotype_dead_area` — peaks over regions where the parents cannot be told
  apart are flagged and kept. Flag, never mask.
- `pool_off_wellmates` — a pool whose allele-frequency profile departs from its
  well-mates is flagged.

**The hold-out.** `drop_pools = c('Sample194','Sample204')`, both AAMxBBQ
caffeine, `drop_reason = 'off_wellmates_skew'`. Rule 3 flags Sample194 by
itself. Sample204 is named explicitly because it meets the far-allele-frequency
clause (excess 0.27 against 0.25) and misses the LOD-support clause (0.474
against 0.50). It is hard-coded on purpose: a declared hold-out visible in the
driver beats a threshold nudged until it caught both.

## Run it

    # on the cluster, from the project root
    cd /u/project/kruglyak/bruni/projects/xQTLpaper/v8
    mkdir -p runs/v10
    cp -al runs/v9/cache runs/v10/cache        # warm start: the AFDs are the expensive part
    sbatch pipeline/run_v10.slurm

Settings in the driver: `run_tag = 'v10'`, `go_perms = 1000`, everything else as
v9. Slurm: `-A pi_kruglyak -p pi_kruglyak --qos=highp`, conda env `genomicsV2`.

`OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` are not optional. Without them
R dies on the login node and thrashes on a compute node.

The cache keeps the `v9_` filename prefix — it is hardlinked from v9, and the
prefix travels with the files. Anything that reads the cache resolves it by
glob, not by run tag.

## What to expect

About two hours wall clock on one node with the warm start; GO is 1,288 s of it
and dominates everything after section 15. Six stages log separately:
`peakrules`, `landscape`, `candidates_fitness`, `candidates_stress`, `go`,
`lowdepth`. Each must exit 0.

The peak-rule line in the log reads:

    V10 peak tables: fitness main 1854 -> 1635, stress main 486 -> 373;
    held out Sample194, Sample204

**Acceptance test.** `contrasts/fit_peaks.csv` and `stress_peaks.csv`,
restricted to `databin == "main"` and to summits outside the MAT and HO mask
windows (chrIII 125,000-215,000 and chrIV 15,000-60,000), must give
**1,207 fitness and 313 stress QTL**. Anything else means the rules or the
hold-out did not apply, and the run should not be used.

The unruled counts (1,854 and 486 in main) must match v9's exactly. They are
printed before the rules run and are the check that nothing upstream moved.

## Bring it down

Tables only. Never the BAMs, the FASTQs or `contrasts/figures/`, which is
2.4 GB of per-pool diagnostic plots.

    rsync -a --prune-empty-dirs \
      --exclude 'cache/' --exclude 'figures/' --exclude '*.png' --exclude '*.pdf' \
      --include '*/' --include '*.csv' --include '*.tsv' --include '*.log' \
      --include '*.qs' --include '*.R' --include '*.md' --include '*.txt' --exclude '*' \
      <cluster>:.../runs/v10/ hoffmanDrop/notAF/v10/

Figures and the browser export also need the two per-pool caches
(`*_fit_results.qs`, `*_drug_results.qs`). Those are large; build the browser on
the cluster instead and bring back only `data.json` and `docs/v/`.
