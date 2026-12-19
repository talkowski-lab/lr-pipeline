# Pipeline - lrGS depth
This document organizes the read-depth workflows of the long-read CNV work into one numbered pipeline, from raw
alignments through per-base coverage, binned matrices and depth CNV calling. It is the depth-side companion to
[pipeline.gnomAD_LR.md](pipeline.gnomAD_LR.md).

Workflows are numbered `LR_depth_NN`. The number is the pipeline position, not part of the WDL name. Each
**Terra method configuration** is named `LR_depth_NN_<WorkflowName>`, so the workflow list in
[LR_GNOMAD-AoU_TALK_CNV-Benchmarking](https://app.terra.bio/#workspaces/LR_GNOMAD_1_CO-AoU_TALK/LR_GNOMAD-AoU_TALK_CNV-Benchmarking/workflows)
sorts into run order. A config that pins a parameter keeps it as a further suffix, e.g.
`LR_depth_03_CreateSampleReadCounts_5k_chr12`. The one off-sequence number is `LR_depth_01b_ConcatenateMosDepth`,
an optional tidy-up of LR_depth_01's output rather than a step of its own.

Everything runs in the workspace above, on the `LR_sample_30x` table (292 samples) and its
`LR_sample_30x_set` sets; `LR_sample_15x` holds the downsampled parallel cohort.


---


## Overview

| # | Workflow | Level | In | Out |
|---|---|---|---|---|
| LR_depth_01 | MosDepth | sample | BAM | per-base BED + summary, per contig |
| LR_depth_02 | SummarizeMosdepthCoverage | sample | per-contig summaries | genome mean / median depth |
| LR_depth_03 | CreateSampleReadCounts | sample | per-base BEDs | binned counts at one bin size |
| LR_depth_04 | CreateCohortDepthFiles | cohort | per-base BEDs | cohort RD matrix + median coverage + ploidy |
| LR_depth_05 | CreateRegionDepthMatrix | cohort | per-base BEDs + regions | RD matrix over target regions only |
| LR_depth_06 | EstimateKIV2CopyNumber | cohort | per-base BEDs | LPA KIV-2 copy number per sample |
| LR_depth_07 | CreateDepthIntervals | cohort | ref index | gCNV interval list at one bin size |
| LR_depth_08 | LongReadCNVs | cohort | intervals + RD matrix | gCNV raw depth CNV calls |
| LR_depth_09 | EdgeScanCnv | cohort | RD matrix | edge-scan DEL / DUP candidates |
| LR_depth_10 | FilterDepthCalls | cohort | raw calls + RD matrix | breakpoint-refined, filtered calls |
| LR_depth_11 | ClusterDepthCnvs | cohort | filtered calls | one record per CNV, carriers assigned |
| LR_depth_12 | DepthCnvMergeGenotype | cohort | both callers' calls | merged sites, genotyped, scored |
| LR_depth_13 | ScoreCnvBreakpoints | cohort | genotyped carriers | per-carrier breakpoint scores |
| LR_depth_14 | BinDepthWindows | cohort | RD matrix | window-level copy number for chosen samples |
| LR_depth_15 | PlotCnvDepthProfiles | cohort | site BEDs + RD matrix | depth profile PDFs per site |
| LR_depth_16 | GDBreakpointProfiles | cohort | GD loci + RD matrix | breakpoint figures per GD locus |
| LR_depth_17 | CreateCohortCoverageSummary | cohort | per-base BEDs | coverage breadth at depth thresholds |
| LR_depth_18 | PlotRegionDepthProfiles | cohort | regions + RD matrices | region depth figures with gene and SD tracks |


---


## 1. Per-Sample Coverage
Every downstream step reads from the per-base coverage produced once here.

**LR_depth_01 - [MosDepth](../wdl/tools/MosDepth.wdl)** ([docs](workflow.gnomAD_LR.md#mosdepth))
Runs mosdepth on the 30x aligned reads, one task per contig (`single_contig = true`), writing the per-base
depth BED, its index and the per-contig summary. **Run without a MAPQ cut** (`-Q 0`): near-identical reference
copies in segmental duplications carry low MAPQ, and filtering them silently erases depth exactly where the CNV
work needs it. Outputs land in `LR_sample_30x` as `mosdepth_per_base` (24-element array, one per contig),
`mosdepth_per_base_csi` and `mosdepth_summary`; `ConcatenateMosDepth` optionally collapses the per-contig BEDs
into the single `mosdepth_per_base_combined` + `_idx`.

**LR_depth_02 - [SummarizeMosdepthCoverage](../wdl/annotation_utils/SummarizeMosdepthCoverage.wdl)**
Runs on **one sample**, pooling its per-contig summary files into a genome-wide `mean_depth` and
`median_depth`, each contig weighted by its length, plus `n_contigs`. In a summary file `bases` is the aligned
sequence on that contig, so `mean_depth` is total bases / total length; `median_depth` sorts the per-contig
means and takes the one whose running length crosses half the genome, which makes it a median **across
contigs**, not across bases. The `total` and `<contig>_region` rows are skipped and a repeated contig counted
once. `n_contigs` is the check that matters: a sample short a contig has a shorter genome and a mean not
comparable with the rest of the cohort. Pass `contigs` to restrict the genome to the autosomes when comparing
samples of different karyotype. Those three scalars are the only outputs, so a run adds three columns and no
files. A batched form was tried so one VM could cover many samples, but Terra flattens a per-sample array
attribute, so `this.<set>s.mosdepth_summary` cannot supply the `Array[Array[File]]` it needs; the per-sample
form is what runs.

**LR_depth_03 - [CreateSampleReadCounts](../wdl/annotation_utils/CreateSampleReadCounts.wdl)**
Per-sample binned depth at one `bin_size`, sorted against `ref_dict`. Takes either one genome-wide per-base BED
in `mosdepth_bed_genome`, binned in a single task with the contig read from each row, or the per-contig
`mosdepth_bed_files` with their matching `contigs`, one shard each. Run once per bin size in use - 100 bp for
the depth matrix, 1 kb and above for gCNV - with the bin size in the config name (`LR_depth_03_100`,
`LR_depth_03_1k`, `LR_depth_03_2k`) and the output written to a matching column
(`binned_read_counts_1k`, `binned_read_counts_2k`).

**LR_depth_04 - [CreateCohortDepthFiles](../wdl/annotation_utils/CreateCohortDepthFiles.wdl)**
Builds the cohort read-depth matrix every calling and plotting step reads: bins each sample's per-base BED
(`BinMosdepth`, `bin_size = 100`), pastes the columns (`ZPaste`) into `#Chr Start End <sample1> ...`, bgzips and
tabix-indexes it, and alongside it computes per-sample median coverage (`MedianCov`) and the ploidy matrix and
estimated copy numbers (`PloidyScore`). The current cohort matrix and medians are

```
gs://fc-56cbbaa7-87bd-454f-aedf-4e923a9f3e0d/submissions/1db32d64-.../call-ZPaste/all_samples.RD.txt.gz
gs://fc-56cbbaa7-87bd-454f-aedf-4e923a9f3e0d/submissions/1db32d64-.../call-MedianCov/all_samples_medianCov.transposed.bed
```

Every downstream workflow reads this matrix **in place over `gs://`** with pysam and an OAuth token from the VM
metadata server; it is never localized.


---


## 3. Region-Restricted Depth
Side branch off LR_depth_01: the same grid and the same binning rule, but only over target regions, so the cost
follows the regions rather than the genome. Neither step needs the cohort matrix to exist.

**LR_depth_05 - [CreateRegionDepthMatrix](../wdl/annotation_utils/CreateRegionDepthMatrix.wdl)**
([figure](../wdl/annotation_utils/CreateRegionDepthMatrix.workflow.pdf))
Slices each sample's per-base BED by tabix to every region in `regions_bed` plus `flank_bp`, bins at
`bin_size`, and pastes the samples into one matrix in two stages (`PasteBatch` over batches of
`paste_batch_size`, then `PasteColumns`), so a cohort of any size stays within the open-file limit. Output is
grid-identical to LR_depth_04 and usable wherever that matrix is. Locally the same matrix is built by
[region_cohort_bincov_from_mosdepth.py](../scripts/miscellaneous/region_cohort_bincov_from_mosdepth.py), and
per-sample binned files are pasted by
[paste_binned_depth_columns.py](../scripts/miscellaneous/paste_binned_depth_columns.py).

**LR_depth_06 - [EstimateKIV2CopyNumber](../wdl/05_CNV_depth_calling/EstimateKIV2CopyNumber.wdl)**
([figure](../wdl/05_CNV_depth_calling/EstimateKIV2CopyNumber.workflow.pdf))
LPA KIV-2 repeat copy number per sample, from KIV-2 depth against a local diploid baseline taken from the rest
of the LPA window, so the comparison never leaves the locus.


---


## 4. Depth CNV Calling
Two callers run on the cohort matrix and are merged.

**LR_depth_07 - [CreateDepthIntervals](../wdl/annotation_utils/CreateDepthIntervals.wdl)**
Fixed-width interval list over the requested contigs at one `bin_size`, the interval set gCNV is trained and
called on. Run once per bin size.

**LR_depth_08 - [LongReadCNVs](../wdl/tools/LongReadCNVs.wdl)** ([docs](workflow.gnomAD_LR.md#longreadcnvs))
GATK gCNV on long-read depth: preprocessing, contig ploidy, cohort or case model, calling and postprocessing,
against `intervals` (LR_depth_07), the per-sample counts (LR_depth_03) and the cohort matrix and medians
(LR_depth_04). The parameter sweep behind the current settings is in the `gcnvopt_*` submissions.

**LR_depth_09 - [EdgeScanCnv](../wdl/05_CNV_depth_calling/EdgeScanCnv.wdl)**
Independent discovery by depth edge scan: sharp drops and rises of cohort-relative depth found with a step
scan, paired into DEL / DUP candidates, breakpoints refined by shrinking each edge's window. One task per
contig and sample group.

**LR_depth_10 - [FilterDepthCalls](https://github.com/talkowski-lab/lr-annotation/blob/gcnv-depth-refinement/wdl/annotation_utils/FilterDepthCalls.wdl)**
Per-sample breakpoint refinement of the raw calls, the sharpness GBM at 0.5 and the SD majority rule, with a
size floor (>= 10 kb in the runs to date). Lives on the `gcnv-depth-refinement` branch.

**LR_depth_11 - [ClusterDepthCnvs](../wdl/05_CNV_depth_calling/ClusterDepthCnvs.wdl)**
Clusters overlapping records that share most carriers, scores every carrier against every record of its cluster
from depth (one-copy step at both breakpoints), and assigns each sample to its best-scoring record, so one CNV
ends up as one record.

**LR_depth_12 - [DepthCnvMergeGenotype](../wdl/05_CNV_depth_calling/DepthCnvMergeGenotype.wdl)**
The end-to-end merge: gCNV raw and edge-scan calls -> breakpoint check -> hierarchical merge across the two
callers -> breakpoint check of the merged calls -> sites -> depth genotyping in the chosen samples ->
breakpoint check of every genotyped carrier.

**LR_depth_13 - [ScoreCnvBreakpoints](../wdl/05_CNV_depth_calling/ScoreCnvBreakpoints.wdl)**
The breakpoint check on its own, for re-scoring an existing call set: SD-aware, size-scaled windows, sharpness
model plus a minimum copy-number step at both ends, one task per region.


---


## 5. QC and Visualization
Read the cohort matrix; none of them feed back into calling.

**LR_depth_14 - [BinDepthWindows](../wdl/05_CNV_depth_calling/BinDepthWindows.wdl)**
Aggregates the 100 bp matrix into fixed windows per contig for chosen samples, as copy number relative to each
sample's genome-wide median and relative to the cohort median of each window.

**LR_depth_15 - [PlotCnvDepthProfiles](../wdl/05_CNV_depth_calling/PlotCnvDepthProfiles.wdl)**
One depth-profile PDF per site BED, all carriers coloured, sites flanked by `max(flank_mult x size,
min_flank)`, depth normalized as `RD / sample median coverage x 2`.

**LR_depth_16 - [GDBreakpointProfiles](../wdl/05_CNV_depth_calling/GDBreakpointProfiles.wdl)**
Per genomic-disorder locus: both breakpoint SDs profiled with depth, BAF and LD, under a full-width copy-number
overview of the whole locus.

**LR_depth_17 - [CreateCohortCoverageSummary](../wdl/annotation_utils/CreateCohortCoverageSummary.wdl)**
Coverage **breadth** rather than depth: the fraction of each window covered at each of `thresholds`. Distinct
from LR_depth_02, which summarizes depth.

**LR_depth_18 - [PlotRegionDepthProfiles](../wdl/05_CNV_depth_calling/PlotRegionDepthProfiles.wdl)**
Depth figure for a region list rather than a call set: a gene-structure track, a segmental-duplication track and
the cohort depth profile stacked per region, one column per cohort matrix. The matrices are sliced where they
sit on `gs://`, so nothing is localized. `PlotRegionDepthProfiles.inputs.json` next to the WDL is a runnable
example built from the public GATK-SV 1KGP reference panel.


---


## Open Items
1. **One matrix per contig.** LR_depth_04 emits a single genome-wide `all_samples.RD.txt.gz`. Sharding `ZPaste`
   by contig would give `<prefix>.<contig>.RD.txt.gz` + index, which is what the downstream steps actually slice
   and would cut what each one has to open. Needs a change to `CreateCohortDepthFiles`.
2. **1 kb cohort matrix.** LR_depth_03 is run at 1 kb and 2 kb, but LR_depth_04 only builds the 100 bp matrix;
   there is no cohort matrix at 1 kb.
3. **Branch split.** `main` has LR_depth_03, 04, 07 and 17; `xz_analyses` has LR_depth_02, 05, 06, 09, 11, 12,
   13, 14, 15, 16; LR_depth_10 is only on `gcnv-depth-refinement`. `main` also renamed
   `CreateReadCountsFile` -> `CreateSampleReadCounts` and `CreateCoverageFile` -> `CreateCohortCoverageSummary`,
   which `xz_analyses` still carries under the old names. The Dockstore configs follow suit
   (`CreateSampleReadCounts` @ `main`, `BinDepthWindows` @ `xz_analyses`). Merging `xz_analyses` into `main`
   would put the whole pipeline on one branch.
4. **Method configs.** LR_depth_02 has a config per sample table: `LR_depth_02_SummarizeMosdepthCoverage`
   (`LR_sample_15x`), `_30x` (`LR_sample_30x`) and `_full` (`LR_sample_full`). All three ran on 2026-12-18,
   leaving `mosdepth_mean_depth`, `mosdepth_median_depth` and `mosdepth_n_contigs` on each table.
5. **Renaming.** Done on 2026-12-18: all 29 depth configs in the workspace were renamed in place to
   `LR_depth_NN_<WorkflowName>`, so the Terra workflow list now sorts into run order. `Automop`, `Sawfish` and
   `HiFiCNV` are not part of this pipeline and kept their names. Terra renames configs in place, so no config
   was copied or deleted and the submission history is unchanged.
