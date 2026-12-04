# Driver history, removed from the published code

Stripped from xQTL_analysis10.R for publication. The code is unchanged: with all comments removed the two files are identical. Kept here so the reasoning is not lost.

**original line 1**
```
# ════════════════════════════════════════════════════════════════════
# V9 (2026-10-30) = v8b plus three changes, nothing else:
#   1. Pool-size input 500 = afd_sample_size 5000 x afd_sel_strength 0.1
#      (v8b: 1e4 x 0.9 = 9000). n = min(500, reads/600) per sample, Josh's
#      rule; calcAFD and the afdSE clamp below are unchanged and run fresh
#      (cache_prefix v9_, only the v8b count tables are linked in).
#   2. go_perms 50 (smoke level; not quotable).
#   3. Low-depth diagnostics: per-sample n / clamp columns in the results
#      key (§6c) and §20 (clamp report, peaks vs depth against v8b,
#      peak-shape outliers) under runs/v9/lowdepth/.
# Runbook: tools/V9_RUNBOOK.md.  -Claude generated
# ════════════════════════════════════════════════════════════════════
```

**original line 21**
```
# ════════════════════════════════════════════════════════════════════
# ══ PACKAGE OVERRIDES (V6.1) — read this before trusting any LOD ══
# ════════════════════════════════════════════════════════════════════
# xQTLStats is installed as a conda package on Hoffman, inside the env's
# own library, so its R sources cannot be edited in place and a fix means
# rebuilding the package. These six functions are therefore carried here
# instead, exactly as plot_overrides.R used to carry plotSummarySignedShade.
#
# WHY THIS WORKS: R resolves a name from the calling frame outward, and
# the global environment is searched before any attached package. Every
# one of these six is called DIRECTLY from this file, so these definitions
# win. It would NOT work for a function the package calls internally --
# those resolve inside the package namespace and would still get the
# installed version. If a future change needs one of those, it has to go
# through assignInNamespace() or a real reinstall; masking silently would
# not take effect, which is the dangerous failure.
#
# WHAT THEY CHANGE (all four are one bug or its consequence):
#   LODfromZ    NEW. The LOD in the installed package is
#               PvalToLOD(2*pnorm(-|z|)), and p underflows to exactly 0 at
#               |z| = 38.4674 -- an ordinary strong peak, not an extreme
#               one -- so qchisq() returns Inf. 594 of 2411 main fitness
#               peaks in v5. The damage is not the Inf itself but the TIE:
#               peak detection needs lod[i] > lod[i-1], Inf > Inf is FALSE,
#               so the summit pins to the leftmost marker of the plateau
#               and the "3-LOD interval" becomes the width of a
#               floating-point artefact. Evaluated in log space the same
#               function stays finite past |z| = 1e154. The log(4)
#               reproduces the package's existing double-two-sided
#               convention ON PURPOSE, so every currently-finite LOD is
#               preserved against LOD_threshold = 5; fixing that is a
#               separate change that moves every peak call.
#   afdSE       NEW. The second Inf source: afd.se = sqrt(afd*(1-afd)/n)
#               is exactly 0 where the loess allele frequency saturates at
#               0 or 1, so z = beta/0. Clamps afd to 1/(2n) .. 1-1/(2n).
#               ONLY BITES WHEN THE AFDs ARE RECOMPUTED -- a run off a
#               cached AFD still carries the zeros. See the note at
#               `force` in §0.
#   calcAFD     identical to the installed version except afd.se=afdSE(afd,n)
#   calcContrastStats  identical except LOD=LODfromZ(z). `p` is untouched
#               and still underflows; nothing downstream reads it.
#   findQTLPeaks  fixed LOD drop replaced by LOD.drop.frac of the peak's
#               own height, floored and capped (§0). Guards a non-finite
#               peak, which would otherwise make drop_level NaN and abort
#               the walk on NA.
#   plotSummarySignedShade  what plot_overrides.R carried: signed statistic
#               capped at +/-50 so one underflowed p cannot flatten the
#               panel, off-scale runs marked with a dashed line.
#
# SOURCE OF TRUTH: ~/Documents/Git/xQTLStats/R/xQTL_stats.R. These are
# verbatim copies. When that version is what conda installs, DELETE this
# whole section -- two live copies of a statistic, one of which silently
# wins, is how a figure stops matching its own caption.
# -Claude generated
```

**original line 440**
```
# ════════════════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════════════════
# xQTLpaper — stress-vs-glucose xQTL analysis (V7)
# ══════════════════════════════════════════════════════════════════════
# V7 is V6.1 with five changes. None of them touches §1-15, so a V7 run
# at v6b's thresholds reproduces v6b's tables; that equality is the
# acceptance test and should be checked before v6b stops being the run
# of record. Verified on the Mac 2026-09-21: every landscape CSV byte-
# identical except last-digit float noise in p_pois / q_bh / p_binom.
#
#   1. The `which_cond` protoF fix, ported in from the standalone
#      qtl_landscape.R. It was made there on 2026-09-18, one day AFTER
#      V6.1 inlined that file, so it had never reached the driver: the
#      published overlay was being drawn on glucose and acetate panels,
#      which Treusch et al. never assayed. This is why v6b's
#      protoF_surface_*.png cannot be used as rendered.
#
#   2. §18, GO-term enrichment (qtl_go_run). The one downstream child
#      V6.1 did not absorb. Reads the peak tables and the GFF only.
#
#   3. The published-concordance tests run on BOTH peak sets and BOTH
#      units of detection, written as *_bysets.csv beside the originals.
#      Treusch et al. mapped with MULTIPOOL in `-m contrast` mode, so
#      the comparable set here is the stress contrast, not the fitness
#      peaks against 0.5. Nothing above that block changed.
#
#   4. Two stale things fixed: protoD's hardcoded "LOD is Inf for
#      816/3308 peaks" subtitle (both numbers from a superseded run),
#      and the uniform-rank expectations for the candidate-gene
#      self-check, which the draft quoted but no code emitted.
#
#   5. run_inline() now handles the message condition directly. Tested
#      2026-09-21: the sink DOES capture message() under Rscript, so the
#      old note claiming run_inline "swallows" it was a misdiagnosis --
#      but v6b's logs really did lose those lines, so the run happened
#      somewhere the sink did not apply (IRkernel is the likely path).
#      Handling the condition makes the log right either way.
#
# ---- V6's changes, unchanged -----------------------------------------
# V6 is V5 with two changes and no change to the analysis itself. The
# thresholds, the flag-and-fork architecture and every number this
# script computes are V5's; a V6 run of an unchanged tag reproduces V5
# exactly. What changed is WHERE the outputs go and WHAT runs after.
#
#   1. Run umbrella (§0). V5 wrote every run into the same contrasts/,
#      cache/ and qc/ directories. Nothing on disk recorded which run
#      made it, so a half-finished re-run left fit_peaks.csv from today
#      next to qtl_variants_fitness.csv from last week and the two were
#      indistinguishable. V6 writes everything under runs/<run_tag>/ and
#      writes nothing outside it. A table's directory is now its
#      provenance.
#
#   2. Downstream scripts (§16-17). qtl_landscape.R and qtl_candidates.R
#      previously found their input by SEARCHING the filesystem two
#      directory levels deep for fit_peaks.csv — which is exactly how a
#      figure ends up describing a peak table nobody can identify. They
#      now run at the end of this script, in their own R processes, with
#      QTL_PEAK_DIR pinned to this run's contrasts/.
#
# One consequence worth stating: the cache lives inside the run tree, so
# a NEW run_tag recomputes counts and AFDs from scratch. That is the
# point — a tag means "these tables were all made by one invocation".
# To warm-start anyway, see the hardlink note at the end of §0.
#
# ---- V5's architecture, unchanged ------------------------------------
# V5 is V4 with one architectural change: NOTHING IS REMOVED.
#
# V4 gated. Each QC step subset `samples`, so a sample that failed a
# threshold vanished and left only a line in an attrition ledger. That
# is wrong for a published pipeline for two reasons. The samples nearest
# a threshold are exactly the ones whose classification is least
# certain, and a gate deletes precisely those. And a reader cannot
# audit a cut whose casualties were never computed — "what did the
# excluded ones look like?" has no answer.
#
# V5 runs everything and LABELS it. Every sample that can produce a
# result does produce one; each check writes a flag instead of removing
# a row; and one wide results key (qc/results_key.csv, one row per
# keyfile row, keyfile columns carried verbatim so it merges straight
# back) records where each sample landed and why. Plots for flagged
# samples are written to figures/flagged/ mirroring the main tree, so
# they can be looked at rather than imagined.
#
#   databin == 'main'     ran, no flags. The analysis dataset.
#   databin == 'flagged'  ran, >=1 flag. Peaks ARE called and tagged,
#                         plots go to figures/flagged/. Held separate
#                         from main; see flag_reasons for why.
#   databin == 'no_data'  no analysable result exists (no parseable
#                         count table, parent absent from Z, or AFD did
#                         not converge). Row still present in the key.
#
# The distinction that matters: 'flagged' is a judgement — the sample
# ran and you may disagree with the call. 'no_data' is structural —
# there is no number to disagree with. Do not collapse them.
#
# Peaks are called ONCE over everything and carry a `databin` column;
# the fork is a filter at the point of use, not a second pipeline.
# Downstream consumers (reproducibility, variants, CNV, enrichment)
# restrict to main; the peak CSVs contain both, labelled.
#
# Threshold changes in V5 (see §0): `min_depth` no longer removes
# anything, it only raises flag_low_depth; a sample too thin to fit
# falls out on its own as afd_failed, which is the honest reason.
#
# Pipeline stages, each cached to disk so a re-run resumes rather than
# recomputing (see `stages` / `force` / `cache_prefix` in §0):
#    counts   phase allele counts per sample against its parents
#    afd      smooth allele frequency per chromosome (loess)
#    contrast fitness (vs 0.5) and stress-vs-control contrasts
#    peaks    LOD peaks + intervals, tagged with databin
#    figures  per-pair / per-sample panels and summary grids
#    repro    cross-level reproducibility heatmaps and dot-plots (main)
#    variants segregating variants under each interval (main)
#    cnv      parental CNVs under each interval (main)
#    enrich   gene-set enrichment in intervals (main, optional)
#
# Original single-cross workflow and the xQTLStats calls are Josh
# Bloom's; the batch driver, flags and caching are -Claude generated.
# ══════════════════════════════════════════════════════════════════════
```

**original line 610**
```
# ---- Run umbrella ----------------------------------------------------
# run_tag is the only thing to change between runs. Reusing a tag
# RESUMES that run from its own cache; a new tag is a clean run. For one
# tree per invocation:  run_tag = format(Sys.time(), '%Y%m%d_%H%M')
# -Claude generated
# V7: 'v7', NOT 'v6'. This file was copied from the working V6 driver,
# which was sitting in comparator configuration (run_tag 'v6',
# min_med_depth 5). Running it unchanged would have written into
# runs/v6 and destroyed the min_med_depth = 5 comparator that the
# sensitivity analysis depends on.
```

**original line 666**
```
# V6.1: the downstream analysis is inlined below (§16-17), so the code
# this run executed is this file. script_dir is otherwise unused now.
# V7: this MUST name the file you are actually running. It was still
# 'xQTL_analysis6.R' in the first V7 draft, which would have archived V6
# into runs/v7/scripts/ as "the code that produced this run" -- the exact
# provenance failure the run umbrella exists to prevent.
```

**original line 705**
```
# For the V6.1 rerun off the v6 cache:
#     force = c('fit_results', 'drug_results')
# recomputes the contrasts (new LOD) and the peaks (new interval rule)
# while reusing the cached counts and AFDs. That fixes the pnorm-underflow
# Inf, which is the one that affects 594 of 2411 peaks.
#
# It does NOT fix the second Inf source: afd.se is already 0 in the cached
# AFDs wherever the loess saturated, and afdSE() only clamps when calcAFD
# actually runs. Those summits stay at LOD = Inf and findQTLPeaks falls
# back to the fixed drop for them. Add 'afds' to force as well to clear
# them -- that re-smooths every sample but reuses the phased counts, which
# is the expensive half. It affected 2 peak summits and ~100 markers in v5,
# so it is a judgement call, not a blocker.
```

**original line 719**
```
# The prefix is vestigial in V6 — each run_tag has its own cache
# directory, so there is nothing to collide with. It is kept so the V5
# regression check below can still read a V4/V5 cache by path.
#
# V7: LEAVE THIS AT 'v6_'. It looks wrong next to run_tag = 'v7' and it is
# not: the prefix is NOT the run tag, it is the cache filename convention,
# and it is what makes a cache interchangeable between tags. A hardlinked
# cache carries files named v6_countdfs.qs / v6_afds.qs / v6_drug_results.qs;
# setting this to 'v7_' would make V7 look for v7_*.qs, miss every one of
# them, and silently recompute the whole pipeline from scratch — which on
# 2026-09-21 is exactly what killed 142 forked workers in §8. The only cost
# of leaving it is that runs/v7/cache/ holds files whose names start v6_.
# Clear a whole run with one line:   rm -r <proj>/runs/<run_tag>
```

**original line 921**
```
#
# V7: KILLED WORKERS ARE RETRIED SERIALLY. Two kinds of failure reach this
# function and they are not the same thing:
#
#   a caught error   every call site wraps its body in tryCatch and returns
#                    list(.failed = TRUE, msg = ...). That is a DATA failure --
#                    this sample has no parseable count file, this AFD did not
#                    converge -- and it is a legitimate result that ok() routes
#                    to the no_data bin. Keep it.
#
#   a killed worker  the child died by signal, so the tryCatch inside it never
#                    ran and mclapply hands back a try-error. That is an
#                    ENVIRONMENT failure -- the OOM killer, or a fork that
#                    inherited a notebook's ZMQ socket -- and it says nothing
#                    about the data.
#
# Before V7 the second was indistinguishable from the first downstream: ok()
# filtered both, the run carried on, and §9 called peaks over the survivors.
# On 2026-09-21 a from-scratch run lost 142 of the stress pairs that way and
# would have written a stress_peaks.csv missing them, with one line in a log
# as the only trace. A published table must never be quietly partial.
#
# Retrying in the parent is the fix rather than a workaround: there is one
# process, so whatever memory the forks could not have is available, and the
# answer is identical because FUN is deterministic. It costs wall-clock on a
# run that was going to be wrong otherwise. It is also agnostic to WHICH of
# the two environment causes bit, which matters because one run cannot tell
# them apart. If everything dies, the stop() below is the honest outcome --
# better than a table nobody can reproduce.
# -Claude generated
```

**original line 2015**
```
# ════════════════════════════════════════════════════════════════════
# ══ 16-17. Downstream analysis, INLINED (V6.1) ══
# ════════════════════════════════════════════════════════════════════
# Until V6.0 these two sections shelled out to qtl_landscape.R and
# qtl_candidates.R in <script_dir> via system2(). That is how the v6
# run produced no landscape figure and no candidate tables: neither
# file had been copied to Hoffman, and a missing child script is a
# one-line `!!` in the log, not an error — the run still exited
# `complete`. The code now lives here, so the driver is the unit that
# gets copied and there is nothing left to forget.
#
# The bodies below are VERBATIM copies of those two scripts from their
# first line of real code onward, at their original indentation, so a
# diff against the originals shows only the configuration headers.
# What was dropped in each case:
#   qtl_landscape.R  lines 1-38  — QTL_PEAK_DIR/QTL_OUT_DIR env vars
#                                  and find_peaks(), the two-levels-
#                                  deep search for fit_peaks.csv that
#                                  gave this project figures and tables
#                                  from different runs. The driver
#                                  knows the path, so the search is
#                                  deleted rather than pinned.
#   qtl_candidates.R lines 1-101 — QTL_* env vars and its own
#                                  paths_by_env; peak_dir, gff and
#                                  keep_chr7 now arrive as arguments
#                                  from §0, so the manifest and the
#                                  tables cannot disagree about them.
#
# Isolation used to come from a separate R process. Function scope is
# enough: neither body assigns with <<-, and none calls quit(),
# setwd() or rm(list=), so their objects die with the call. What does
# change is that an error in either one is now an error in THIS
# process — hence run_inline()'s tryCatch, which keeps the old
# contract that a failed section returns non-zero into the manifest
# and the run carries on to save it.
#
# Memory: these bodies now run alongside the driver's own objects
# instead of in a fresh process. The peak tables and the variant dump
# are the large inputs and both were already being read by the child,
# so the ceiling is roughly unchanged, but a job sized tightly with
# -l h_data has less headroom here than it did.
# -Claude generated
```

**original line 2086**
```
    # V7: catch message() explicitly rather than trusting the message sink.
    # TESTED 2026-09-21: sink(con, type='message') does capture message() under
    # Rscript, with or without an outer sink already in place -- so run_inline
    # was never broken, and the earlier note in CLAUDE.md saying it "swallows
    # message()" misread the symptom. But v6b's candidates_*.log and
    # landscape.log really do contain only cat()/print() output, which means
    # that run was invoked somewhere the message stream did not reach the sink
    # (the IRkernel path this file detects at `in_jupyter` is the likely one).
    # Those logs lost every "peaks in / masked / remaining / N loci /
    # consensus IQR" line and the counts had to be rebuilt from the CSVs.
    # Handling the condition directly makes the log correct however the driver
    # is invoked; muffleMessage stops the sink from writing it a second time.
```

**original line 2687**
```
## ═══════════════════════════════════════════════════════════════════════════
## V7: the same published tests on BOTH peak sets and BOTH units of detection
## ═══════════════════════════════════════════════════════════════════════════
## WHY. Treusch et al. mapped with MULTIPOOL in `-m contrast` mode -- each
## selected pool against its matched YPD control (their Methods; our peaks
## against 0.5 have no equivalent in that paper).  So the set of ours that is
## comparable to theirs is the STRESS contrast, treated minus its paired glucose
## pool, not the fitness peaks.  A fitness peak carries every locus that also
## acts in glucose, which is precisely what their control subtraction removes.
##
## Everything above this block is UNCHANGED and still runs on `fit`, so a v7 run
## reproduces v6b's tables exactly and the two answers can be read side by side.
## Nothing here overwrites anything there -- these files all end in `_bysets`.
##
## UNIT.  `sample` counts pools, `cross` counts distinct crosses.  Pools of one
## cross share parents and segregant material, so three replicate wells of one
## cross agreeing is not the evidence that three crosses agreeing is.  Both
## pub_enrich() and pub_recovery() already take samp_col, and pub_cov() then
## builds the null from each cross's own union coverage, which is the right
## denominator for a by-cross test.
##
## TWO CONSEQUENCES, to carry into the prose as facts rather than as bugs:
##   - glucose leaves the published comparison entirely.  It is the control on
##     both sides, so there is no contrast to test and no Treusch set to test it
##     against.  Their only YPD QTL are the six MAT-dependent ones in S8 Table.
##   - acetate has no Treusch counterpart at all; they never assayed it.
## Only caffeine and NaCl are testable on contrast peaks.  That is a narrowing
## of what the section can claim, and it is the correct narrowing.
```

**original line 3539**
```
## BUG FIX 2026-09-22.  min_provean and max_phylop are NA whenever a gene has
## no wild MISSENSE variant to score -- PROVEAN scores missense only.  Those two
## NAs propagated through the sum, and the `is.na(score) := 0` below then turned
## the whole composite into a hard zero.  4,173 of 5,160 rows (81%) were scored
## 0 for that reason alone, INCLUDING 36 of the 65 rows carrying a wild
## loss-of-function allele -- so the term weighted 1.0 for "outright loss of
## function" could never fire on its own, and the most damaging allele class was
## the one most reliably discarded.  WHI2, whose confirmed allele in Treusch
## et al. is a frameshift, was zeroed in both instances where one of our wild
## parents (ABP) carries a LOF allele.
## A missing term means "no evidence of this kind", which on the z() scale is 0,
## not "no evidence of any kind".  fcoalesce gives each term its own neutral
## value instead of letting one NA erase the other six.
```

**original line 3613**
```
  ## V7: the uniform-rank expectations for rank1 and top5.  These were quoted in
  ## the draft (0.89 and 4.44 for v6b fitness) but emitted by nothing -- they had
  ## to be reconstructed by hand, and an earlier prose value of 4.47 came from a
  ## different run.  Under a uniform rank within each locus, the chance an
  ## instance lands first is 1/n_i and the chance it lands in the top five is
  ## min(5, n_i)/n_i, with n_i the gene count of that instance's locus; the
  ## expected counts are the sums over instances.
```

**original line 3648**
```
# ════════════════════════════════════════════════════════════════════
# qtl_go.R — GO-term enrichment of the genes under our loci  (V7, §18)
# ════════════════════════════════════════════════════════════════════
# Inlined the way §16-17 were, so the driver is again the unit that gets
# copied. Body is qtl_go.R from its first line of real code onward, with
# four changes, all marked "V7:" below:
#
#   1. config by argument instead of QTL_* environment variables, so the
#      run manifest records which annotation ran;
#   2. it runs over BOTH peak sets. Figures 4D and 5D ask CONDITION-
#      SPECIFIC questions -- cell-wall genes in caffeine, salt genes in
#      NaCl, acetate stress -- and by this project's own rule only the
#      matched contrast supports a per-locus condition-specific claim.
#      Fitness loci carry every locus that also acts in glucose, which is
#      the opposite of what those panels are asking. Both are written;
#      quote the contrast one for 4D/5D.
#   3. a dead `expanded <- ... # placeholder` line removed;
#   4. the ancestor expansion rewritten. It built one data.table per
#      (orf, GO) pair and rbindlist-ed tens of thousands of them, which
#      is minutes of work for a one-line result.
#
# TWO STATISTICS, AND THEY ARE NOT INTERCHANGEABLE.
#   p_hyper  the usual hypergeometric. It assumes genes are exchangeable.
#            They are not: our loci are contiguous intervals, so the genes
#            under one are physical neighbours and a single interval over
#            a gene family gives a small p on its own. Ranking only.
#   p_perm   the positional null -- the whole locus set shifted rigidly on
#            a gapless concatenation of the sixteen chromosomes, wrapping
#            at the end. Count, width, spacing and local gene density are
#            preserved and only position is randomised. THIS is the
#            quotable one, and it is the same null the landscape section
#            uses for published-locus recovery.
# -Claude generated
```

