# 08_target_gene_analyses

Workflow series for analysing long-read variants in and around a target gene set (first use: blood-lipid genes).
Workflows are named `TGA<NN>_<Name>` (TGA = target gene analysis, NN = step), so the series sorts together.

## TGA01_ExtractTargetGeneVariants.wdl
Extracts every variant within or near the target genes from one or more VCFs, adds the annotations each VCF is
missing, and concatenates the results. Figure: `TGA01_ExtractTargetGeneVariants.workflow.pdf` (made by
`plot_extract_target_gene_variants_workflow_diagram.R` in the lipid_genes study `scripts/`).

Steps:
1. `PrepareGeneWindows` (once): gene spans from `gtf` (`gene` rows; matched on gene_name, gene_id or unversioned
   gene_id), +/- `flank` bp (default 50,000), overlapping windows merged. Genes not in the GTF go to `missing_genes`.
2. `ExtractGeneWindowVariants` (per input VCF): `bcftools view -R` index jump (gs:// VCFs are streamed with the VM
   token, not localized); records overlapping a window are kept (SVs whose END reaches into a window count). Adds
   `INFO/GENE_WINDOW` (genes whose span +/- flank the record overlaps) and `INFO/GENE_BODY` (genes whose span it
   overlaps), then checks the header for frequencies (AC, AN and AF), VEP (`vep_info_field`, default CSQ) and
   GATK SVAnnotate (any `PREDICTED_*`).
3. Only what is missing is added:
   - `AddFrequencies`: cohort AC / AN / AF (`bcftools +fill-tags`); skipped for sites-only VCFs.
   - `StripGenotypes` -> `RunVep` -> `TransferInfoFields`: VEP on a sites-only copy with the pipeline's flags
     (`--everything --merged --flag_pick --allele_number --minimal`), CSQ copied back by CHROM / POS / REF / ALT.
   - `PrepareSvAnnotateSites` -> `AnnotateFunctionalConsequences` (from AnnotateSVAnnotate.wdl) -> `RestoreSvAlleles`
     -> `TransferInfoFields`: runs when SV-sized records exist (>= `min_sv_length` allele length change, symbolic ALT,
     or SVTYPE). Sequence-resolved records become symbolic DEL / INS sites (the ALT with the largest length change for
     multiallelic records); the `PREDICTED_*` fields are copied back to the original records.
4. `ConcatAnnotatedVcfs`: `bcftools concat --allow-overlaps` across inputs (inputs must share one sample set, e.g.
   per-contig shards or SNV / SV callsets of one cohort) plus `annotation_status_tsv`.

Inputs: `vcfs` / `vcf_idxs`, `gene_list` (one gene per line, or a TSV with a `gene` column), `prefix`, `gtf`
(any GENCODE / Ensembl GTF with `gene` rows; use a full annotation so non-coding genes and pseudogenes are found),
`flank`, `min_sv_length` (50), `vep_info_field` (CSQ); VEP runs with `--assembly GRCh38` (matches the GRCh38 cache); needed only when the step runs:
`ref_vep_cache` (VEP cache tarball, merged), `ref_fa` / `ref_fai`, `vep_docker` (e.g. the repo's VEPHail image),
`svannotate_noncoding_bed`, `svannotate_coding_gtf` (defaults to `gtf`; SVAnnotate needs a protein-coding GTF with
transcripts / CDS), `gatk_docker`; `utils_docker` (bcftools, tabix, pysam, gcloud).

Outputs: `target_gene_vcf` / `target_gene_vcf_idx`, `annotation_status_tsv` (input_vcf, n_samples, n_records,
n_sv_records, had_freq, had_vep, had_svannotate, added), `gene_windows_tsv`, `regions_bed`, `missing_genes`.

Tested locally (miniwdl + podman): HG00096 lrGS VCF split into two inputs, 50 lipid genes +/- 50 kb -> 10,931
records; AC / AN / AF added; 71 SV-sized records annotated by SVAnnotate. The VEP step was not run locally (cache
size).
