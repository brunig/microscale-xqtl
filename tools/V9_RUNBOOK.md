# v9: pool-size input 500, clamp on, low-depth diagnostics   (staged 2026-10-30)

`pipeline/xQTL_analysis9.R` is `xQTL_analysis8b.R` plus three changes, nothing else:

1. **Pool-size input 500.** `afd_sample_size = 5000`, `afd_sel_strength = 0.1`
   (v8b: 1e4 x 0.9 = 9,000). calcAFD is unchanged, so each sample's
   n = min(500, reads/600). The `afdSE` clamp (defined at line 81, called at line 116 inside
   the driver's calcAFD) is unchanged too. It runs again because the AFDs are
   recomputed: its bound is 1/(2n), and n has changed.
2. **`go_perms = 50`.** A smoke-level GO run, not quotable.
3. **Low-depth diagnostics.**
   - §6c writes `nindv`, `ndepth_median`, `n_median`, `depth_limited`,
     `n_clamped` and `n_saturated` into `qc/results_key.csv`.
   - §20 writes `runs/v9/lowdepth/` (log: `runs/v9/lowdepth.log`):
     - `clamp_report.csv`: per sample, the clamped markers, how many are in
       MAT/HO, and how many are in or at the summit of that sample's own
       fitness or stress peaks.
     - `clamped_markers.csv`: every clamped marker.
     - `pool_diagnostics.csv`: per main pool, the fitness peak count, median
       width, share at the 20 kb floor and max LOD, each scored against depth
       within its condition. A pool is an outlier at |z| > 3.
     - `peaks_vs_depth.png`: v9 against v8b. v8b's count is read from
       `runs/v8b/contrasts/fit_peaks.csv`.

Nothing else differs from v8b: thresholds, peak rules, parents, both lanes.

## Run it

    # Mac
    scp ~/Desktop/AFxQTL/xqtl-v7/pipeline/xQTL_analysis9.R \
        bruni@hoffman2.idre.ucla.edu:/u/project/kruglyak/bruni/projects/xQTLpaper/files_v8/

    # Hoffman
    P=/u/project/kruglyak/bruni/projects/xQTLpaper; E=/u/home/b/bruni/.conda/envs/genomicsV2/bin
    mkdir -p $P/v8/runs/v9/cache
    ln -f $P/v8/runs/v8b/cache/v8b_countdfs.qs $P/v8/runs/v9/cache/v9_countdfs.qs   # counts only
    ls $P/v8/runs/v8b/contrasts/fit_peaks.csv                                        # §20 compares against it
    cd $P/files_v8
    qsub -cwd -o v9_driver.log -j y -l h_rt=48:00:00,h_data=8G,highp -pe shared 8 -N v9_driver -b y \
      "test -s $P/v8/runs/v9/cache/v9_countdfs.qs && env PATH=$E:/usr/bin:/bin $E/Rscript $P/files_v8/xQTL_analysis9.R"

**Link the counts only.** v8b's `afds`, `fit_results`, `drug_results` and
`peaks` caches carry the 9,000-based SE. If V9 found them, it would reuse them
silently and the new input would never take effect. The `v9_` cache prefix
makes them invisible to V9.

**Never `cp -al` the v8b cache.** `qs_save` rewrites a file in place, so a
hardlinked v8b file would be overwritten through the link. The counts link is
safe only because V9 reads it and never saves to it.

Progress: `tail -30 $P/files_v8/v9_driver.log`. The AFD step re-smooths all
384 samples. GO at 50 permutations is short.

## What to expect

Checked locally on 2026-10-30 by re-scoring v8b's AFDs at n = min(500,
reads/600), clamp on, with the driver's own calcContrastStats and
findQTLPeaks (`xQTLStats/examples/sims/15_v8b_N_sensitivity.R`, `CLAMP=1
NS=500`). The same harness at 9,000 reproduces v8b exactly. Counts are before
the §19 peak rules.

| | v8b (9,000) | v9 (500), expected |
|---|---|---|
| fitness peaks, main | 3,104 | **1,854** |
| fitness peaks, all | 5,713 | 4,228 |
| stress peaks, main | 1,012 | **486** |
| stress peaks, all | 2,416 | 1,700 |
| markers at LOD Inf | 0 | 0 |

Driver log lines to expect:

- **§6c:** `depth-limited samples (reads/600 < 500): 140 / 317 | samples with
  clamped markers: 148 (63459 markers)`
- **§20 (`lowdepth.log`):**
  - `clamp: 63459 markers in 148 samples; 8307 in MAT/HO; at a fitness summit
    591 (main 90), at a stress summit 553`
  - `main pools: 218 | depth-limited 68 | outliers 8`
  - Spearman of peaks per pool against depth, v9 vs v8b: glucose 0.05 vs 0.40,
    acetic acid 0.03 vs 0.49, caffeine 0.21 vs 0.45, NaCl 0.15 vs 0.57.

Different numbers mean something besides the input changed. Look before
trusting the downstream tables.

## Bring it down

    # Mac
    rsync -av --exclude cache bruni@hoffman2.idre.ucla.edu:/u/project/kruglyak/bruni/projects/xQTLpaper/v8/runs/v9/ \
          ~/Desktop/AFxQTL/hoffmanDrop/notAF/v9/
