version 1.0

import "../utils/Structs.wdl"
import "../utils/Helpers.wdl"
import "../00_annotate_SV/AnnotateSVAnnotate.wdl"

workflow TGA01_ExtractTargetGeneVariants {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        File gene_list
        String prefix

        Int flank = 50000
        Int min_sv_length = 50
        String vep_info_field = "CSQ"

        File gtf
        File? svannotate_coding_gtf
        File? svannotate_noncoding_bed
        File? ref_fa
        File? ref_fai
        File? ref_vep_cache

        String utils_docker
        String? vep_docker
        String? gatk_docker

        RuntimeAttr? runtime_attr_prepare_gene_windows
        RuntimeAttr? runtime_attr_extract_variants
        RuntimeAttr? runtime_attr_add_frequencies
        RuntimeAttr? runtime_attr_strip_genotypes
        RuntimeAttr? runtime_attr_run_vep
        RuntimeAttr? runtime_attr_transfer_vep
        RuntimeAttr? runtime_attr_prepare_sv_sites
        RuntimeAttr? runtime_attr_svannotate
        RuntimeAttr? runtime_attr_restore_sv_alleles
        RuntimeAttr? runtime_attr_transfer_svannotate
        RuntimeAttr? runtime_attr_concat
        RuntimeAttr? runtime_attr_vcf_to_bed
    }

    call PrepareGeneWindows {
        input:
            gene_list = gene_list,
            gtf = gtf,
            flank = flank,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_prepare_gene_windows
    }

    scatter (i in range(length(vcfs))) {
        String input_prefix = "~{prefix}.input~{i}"

        call ExtractGeneWindowVariants {
            input:
                vcf = vcfs[i],
                vcf_idx = vcf_idxs[i],
                regions_bed = PrepareGeneWindows.regions_bed,
                gene_annotation_tsv = PrepareGeneWindows.gene_annotation_tsv,
                gene_annotation_tsv_idx = PrepareGeneWindows.gene_annotation_tsv_idx,
                gene_annotation_header = PrepareGeneWindows.gene_annotation_header,
                vep_info_field = vep_info_field,
                min_sv_length = min_sv_length,
                prefix = input_prefix,
                docker = utils_docker,
                runtime_attr_override = runtime_attr_extract_variants
        }

        if (ExtractGeneWindowVariants.needs_freq) {
            call AddFrequencies {
                input:
                    vcf = ExtractGeneWindowVariants.extracted_vcf,
                    vcf_idx = ExtractGeneWindowVariants.extracted_vcf_idx,
                    prefix = "~{input_prefix}.freq",
                    docker = utils_docker,
                    runtime_attr_override = runtime_attr_add_frequencies
            }
        }

        File freq_vcf = select_first([AddFrequencies.freq_vcf, ExtractGeneWindowVariants.extracted_vcf])
        File freq_vcf_idx = select_first([AddFrequencies.freq_vcf_idx, ExtractGeneWindowVariants.extracted_vcf_idx])

        if (ExtractGeneWindowVariants.needs_vep) {
            call Helpers.StripGenotypes {
                input:
                    vcf = freq_vcf,
                    vcf_idx = freq_vcf_idx,
                    prefix = "~{input_prefix}.sites",
                    docker = utils_docker,
                    runtime_attr_override = runtime_attr_strip_genotypes
            }

            call RunVep {
                input:
                    vcf = StripGenotypes.stripped_vcf,
                    ref_vep_cache = select_first([ref_vep_cache]),
                    ref_fa = select_first([ref_fa]),
                    ref_fai = select_first([ref_fai]),
                    vep_info_field = vep_info_field,
                    prefix = "~{input_prefix}.vep",
                    docker = select_first([vep_docker]),
                    runtime_attr_override = runtime_attr_run_vep
            }

            call TransferInfoFields as TransferVep {
                input:
                    vcf = freq_vcf,
                    vcf_idx = freq_vcf_idx,
                    annotation_vcf = RunVep.vep_vcf,
                    prefix = "~{input_prefix}.vep_annotated",
                    docker = utils_docker,
                    runtime_attr_override = runtime_attr_transfer_vep
            }
        }

        File vep_vcf = select_first([TransferVep.annotated_vcf, freq_vcf])
        File vep_vcf_idx = select_first([TransferVep.annotated_vcf_idx, freq_vcf_idx])

        if (ExtractGeneWindowVariants.needs_svannotate) {
            call PrepareSvAnnotateSites {
                input:
                    vcf = vep_vcf,
                    vcf_idx = vep_vcf_idx,
                    min_sv_length = min_sv_length,
                    prefix = "~{input_prefix}.sv_sites",
                    docker = utils_docker,
                    runtime_attr_override = runtime_attr_prepare_sv_sites
            }

            call AnnotateSVAnnotate.AnnotateFunctionalConsequences {
                input:
                    vcf = PrepareSvAnnotateSites.sv_sites_vcf,
                    vcf_idx = PrepareSvAnnotateSites.sv_sites_vcf_idx,
                    noncoding_bed = select_first([svannotate_noncoding_bed]),
                    coding_gtf = select_first([svannotate_coding_gtf, gtf]),
                    prefix = "~{input_prefix}.svannotate",
                    docker = select_first([gatk_docker]),
                    runtime_attr_override = runtime_attr_svannotate
            }

            call RestoreSvAlleles {
                input:
                    svannotate_vcf = AnnotateFunctionalConsequences.anno_vcf,
                    sv_sites_map = PrepareSvAnnotateSites.sv_sites_map,
                    prefix = "~{input_prefix}.svannotate_restored",
                    docker = utils_docker,
                    runtime_attr_override = runtime_attr_restore_sv_alleles
            }

            call TransferInfoFields as TransferSvAnnotate {
                input:
                    vcf = vep_vcf,
                    vcf_idx = vep_vcf_idx,
                    annotation_vcf = RestoreSvAlleles.restored_vcf,
                    prefix = "~{input_prefix}.svannotate_annotated",
                    docker = utils_docker,
                    runtime_attr_override = runtime_attr_transfer_svannotate
            }
        }

        File annotated_vcf = select_first([TransferSvAnnotate.annotated_vcf, vep_vcf])
        File annotated_vcf_idx = select_first([TransferSvAnnotate.annotated_vcf_idx, vep_vcf_idx])
    }

    call ConcatAnnotatedVcfs {
        input:
            vcfs = annotated_vcf,
            vcf_idxs = annotated_vcf_idx,
            status_tsvs = ExtractGeneWindowVariants.status_tsv,
            prefix = "~{prefix}.target_gene_variants",
            docker = utils_docker,
            runtime_attr_override = runtime_attr_concat
    }

    call VcfToCarrierBed {
        input:
            vcf = ConcatAnnotatedVcfs.concat_vcf,
            vcf_idx = ConcatAnnotatedVcfs.concat_vcf_idx,
            vep_info_field = vep_info_field,
            prefix = "~{prefix}.target_gene_variants",
            docker = utils_docker,
            runtime_attr_override = runtime_attr_vcf_to_bed
    }

    output {
        File target_gene_vcf = ConcatAnnotatedVcfs.concat_vcf
        File target_gene_vcf_idx = ConcatAnnotatedVcfs.concat_vcf_idx
        File target_gene_bed = VcfToCarrierBed.bed
        File target_gene_bed_idx = VcfToCarrierBed.bed_idx
        File annotation_status_tsv = ConcatAnnotatedVcfs.status_tsv
        File gene_windows_tsv = PrepareGeneWindows.gene_windows_tsv
        File regions_bed = PrepareGeneWindows.regions_bed
        File missing_genes = PrepareGeneWindows.missing_genes
    }
}

task PrepareGeneWindows {
    input {
        File gene_list
        File gtf
        Int flank
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat > prepare_gene_windows.py <<'PYEOF'
import gzip
import re
import sys

gene_list, gtf, flank, prefix = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]


def chrom_key(c):
    x = c.replace("chr", "")
    return (0, int(x), "") if x.isdigit() else (1, 0, x)


wanted = []
with open(gene_list) as f:
    lines = [ln.rstrip("\n") for ln in f if ln.strip() and not ln.startswith("#")]
col = 0
if lines and "gene" in lines[0].split("\t"):
    col = lines[0].split("\t").index("gene")
    lines = lines[1:]
for ln in lines:
    g = ln.split("\t")[col].strip()
    if g and g not in wanted:
        wanted.append(g)
wanted_set = set(wanted)

opener = gzip.open if gtf.endswith(".gz") else open
found = {}
with opener(gtf, "rt") as f:
    for ln in f:
        if ln.startswith("#"):
            continue
        p = ln.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "gene":
            continue
        name = re.search(r'gene_name "([^"]+)"', p[8])
        gid = re.search(r'gene_id "([^"]+)"', p[8])
        name = name.group(1) if name else ""
        gid = gid.group(1) if gid else ""
        gid_base = gid.split(".")[0]
        for key in (name, gid, gid_base):
            if key in wanted_set:
                found.setdefault(key, []).append((p[0], int(p[3]) - 1, int(p[4]), p[6], name, gid))
                break

genes = []
for g in wanted:
    for c, s, e, strand, name, gid in found.get(g, []):
        genes.append((c, s, e, strand, g, name, gid, max(0, s - flank), e + flank))
genes.sort(key=lambda x: (chrom_key(x[0]), x[1], x[4]))

with open(prefix + ".missing_genes.txt", "w") as f:
    for g in wanted:
        if g not in found:
            f.write(g + "\n")

with open(prefix + ".gene_windows.tsv", "w") as f:
    f.write("gene\tchrom\tstart\tend\tstrand\tgene_name\tgene_id\twindow_start\twindow_end\n")
    for c, s, e, strand, g, name, gid, ws, we in genes:
        f.write(f"{g}\t{c}\t{s}\t{e}\t{strand}\t{name}\t{gid}\t{ws}\t{we}\n")

regions = []
for c, s, e, strand, g, name, gid, ws, we in sorted(genes, key=lambda x: (chrom_key(x[0]), x[7])):
    if regions and regions[-1][0] == c and ws <= regions[-1][2]:
        regions[-1][2] = max(regions[-1][2], we)
        regions[-1][3].append(g)
    else:
        regions.append([c, ws, we, [g]])
with open(prefix + ".regions.bed", "w") as f:
    for c, s, e, gs in regions:
        f.write(f"{c}\t{s}\t{e}\t{','.join(gs)}\n")

rows = [(c, ws + 1, we, g, ".") for c, s, e, strand, g, name, gid, ws, we in genes]
rows += [(c, s + 1, e, ".", g) for c, s, e, strand, g, name, gid, ws, we in genes]
rows.sort(key=lambda x: (chrom_key(x[0]), x[1], x[2]))
with open(prefix + ".gene_annotation.tsv", "w") as f:
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")

with open(prefix + ".gene_annotation.hdr", "w") as f:
    f.write(f'##INFO=<ID=GENE_WINDOW,Number=.,Type=String,Description="Target genes whose span +/- {flank} bp '
            'the record overlaps">\n')
    f.write('##INFO=<ID=GENE_BODY,Number=.,Type=String,Description="Target genes whose span the record overlaps">\n')

print(f"{len(wanted)} genes requested, {len(found)} found in the GTF, {len(regions)} merged regions", file=sys.stderr)
if not genes:
    sys.exit("no requested gene was found in the GTF")
PYEOF

        python3 prepare_gene_windows.py ~{gene_list} ~{gtf} ~{flank} ~{prefix}

        bgzip -f ~{prefix}.gene_annotation.tsv
        tabix -f -s1 -b2 -e3 ~{prefix}.gene_annotation.tsv.gz
    >>>

    output {
        File regions_bed = "~{prefix}.regions.bed"
        File gene_windows_tsv = "~{prefix}.gene_windows.tsv"
        File gene_annotation_tsv = "~{prefix}.gene_annotation.tsv.gz"
        File gene_annotation_tsv_idx = "~{prefix}.gene_annotation.tsv.gz.tbi"
        File gene_annotation_header = "~{prefix}.gene_annotation.hdr"
        File missing_genes = "~{prefix}.missing_genes.txt"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 2 * ceil(size(gtf, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task ExtractGeneWindowVariants {
    input {
        File vcf
        File vcf_idx
        File regions_bed
        File gene_annotation_tsv
        File gene_annotation_tsv_idx
        File gene_annotation_header
        String vep_info_field
        Int min_sv_length
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    parameter_meta {
        vcf: { localization_optional: true }
        vcf_idx: { localization_optional: true }
    }

    command <<<
        set -euo pipefail

        if [[ "~{vcf}" == gs://* ]]; then
            export GCS_OAUTH_TOKEN=$(gcloud auth application-default print-access-token)
        fi

        bcftools view \
            -R ~{regions_bed} \
            -Ou \
            ~{vcf} \
        | bcftools annotate \
            -a ~{gene_annotation_tsv} \
            -h ~{gene_annotation_header} \
            -c CHROM,FROM,TO,INFO/GENE_WINDOW,INFO/GENE_BODY \
            -l GENE_WINDOW:unique \
            -l GENE_BODY:unique \
            -Oz -o ~{prefix}.vcf.gz
        tabix -f -p vcf ~{prefix}.vcf.gz

        cat > check_annotations.py <<'PYEOF'
import sys

import pysam

vcf_path, source, vep_field, min_sv_length, prefix = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
sv_types = {"DEL", "DUP", "INS", "INV", "CPX", "BND", "CTX", "CNV"}
vcf = pysam.VariantFile(vcf_path)
info = set(vcf.header.info.keys())
n_samples = len(vcf.header.samples)
has_freq = {"AC", "AN", "AF"} <= info
has_vep = vep_field in info
has_svannotate = any(k.startswith("PREDICTED_") for k in info)

n_records, n_sv = 0, 0
for rec in vcf:
    n_records += 1
    alts = rec.alts or ()
    svtype = rec.info.get("SVTYPE") if "SVTYPE" in info else None
    symbolic = any(a.startswith("<") or "[" in a or "]" in a for a in alts)
    long_alt = any(abs(len(a) - len(rec.ref)) >= min_sv_length for a in alts if not a.startswith("<"))
    if svtype in sv_types or symbolic or long_alt:
        n_sv += 1

needs_freq = n_samples > 0 and not has_freq
needs_vep = n_records > 0 and not has_vep
needs_svannotate = n_sv > 0 and not has_svannotate
for name, val in (("needs_freq", needs_freq), ("needs_vep", needs_vep), ("needs_svannotate", needs_svannotate)):
    with open(name + ".txt", "w") as f:
        f.write("true\n" if val else "false\n")

added = [a for a, v in (("AC/AN/AF", needs_freq), (vep_field, needs_vep), ("PREDICTED_*", needs_svannotate)) if v]
with open(prefix + ".status.tsv", "w") as f:
    f.write("\t".join(map(str, [source, n_samples, n_records, n_sv, has_freq, has_vep, has_svannotate,
                                ",".join(added) if added else "none"])) + "\n")
print(f"{source}: {n_records} records ({n_sv} SV-sized), {n_samples} samples, freq={has_freq}, "
      f"vep={has_vep}, svannotate={has_svannotate}", file=sys.stderr)
PYEOF

        python3 check_annotations.py ~{prefix}.vcf.gz ~{vcf} ~{vep_info_field} ~{min_sv_length} ~{prefix}
    >>>

    output {
        File extracted_vcf = "~{prefix}.vcf.gz"
        File extracted_vcf_idx = "~{prefix}.vcf.gz.tbi"
        File status_tsv = "~{prefix}.status.tsv"
        Boolean needs_freq = read_boolean("needs_freq.txt")
        Boolean needs_vep = read_boolean("needs_vep.txt")
        Boolean needs_svannotate = read_boolean("needs_svannotate.txt")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 50,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task AddFrequencies {
    input {
        File vcf
        File vcf_idx
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        bcftools +fill-tags \
            ~{vcf} \
            -Oz -o ~{prefix}.vcf.gz \
            -- -t AC,AN,AF
        tabix -f -p vcf ~{prefix}.vcf.gz
    >>>

    output {
        File freq_vcf = "~{prefix}.vcf.gz"
        File freq_vcf_idx = "~{prefix}.vcf.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(vcf, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task RunVep {
    input {
        File vcf
        File ref_vep_cache
        File ref_fa
        File ref_fai
        String vep_info_field
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        mkdir -p cache
        tar xzf ~{ref_vep_cache} -C ./cache

        /opt/vep/src/ensembl-vep/vep \
            --input_file ~{vcf} \
            --format vcf \
            --vcf \
            --vcf_info_field ~{vep_info_field} \
            --everything \
            --allele_number \
            --no_stats \
            --cache \
            --offline \
            --minimal \
            --merged \
            --flag_pick \
            --assembly GRCh38 \
            --fasta ~{ref_fa} \
            --dir_cache $(pwd)/cache \
            --fork ~{select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])} \
            --output_file ~{prefix}.vcf
    >>>

    output {
        File vep_vcf = "~{prefix}.vcf"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 4,
        mem_gb: 16,
        disk_gb: 10 * ceil(size(vcf, "GB")) + 3 * ceil(size(ref_vep_cache, "GB")) + ceil(size(ref_fa, "GB")) + 20,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task PrepareSvAnnotateSites {
    input {
        File vcf
        File vcf_idx
        Int min_sv_length
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat > prepare_sv_sites.py <<'PYEOF'
import sys

import pysam

vcf_path, min_sv_length, prefix = sys.argv[1], int(sys.argv[2]), sys.argv[3]
sv_types = {"DEL", "DUP", "INS", "INV", "CPX", "BND", "CTX", "CNV"}
carry = ["CHR2", "END2", "CPX_TYPE", "CPX_INTERVALS", "STRANDS"]
vcf = pysam.VariantFile(vcf_path)
info = set(vcf.header.info.keys())
carry = [k for k in carry if k in info]

header = ["##fileformat=VCFv4.2"]
header += [str(r).rstrip("\n") for r in vcf.header.records if r.type == "CONTIG"]
header += ['##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
           '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">',
           '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">']
header += [str(vcf.header.info[k].record).rstrip("\n") for k in carry]
header += [f'##ALT=<ID={t},Description="{t}">' for t in ("DEL", "DUP", "INS", "INV", "CPX", "CNV", "CTX")]
header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

out = open(prefix + ".vcf", "w")
out.write("\n".join(header) + "\n")
mapf = open(prefix + ".map.tsv", "w")
n = 0
for i, rec in enumerate(vcf):
    alts = rec.alts or ()
    if not alts:
        continue
    svtype = rec.info.get("SVTYPE") if "SVTYPE" in info else None
    if isinstance(svtype, tuple):
        svtype = svtype[0]
    alt = max(alts, key=lambda a: 0 if a.startswith("<") else abs(len(a) - len(rec.ref)))
    symbolic = alt.startswith("<") or "[" in alt or "]" in alt
    diff = 0 if symbolic else len(alt) - len(rec.ref)
    if svtype not in sv_types:
        if symbolic and alt.strip("<>").split(":")[0] in sv_types:
            svtype = alt.strip("<>").split(":")[0]
        elif not symbolic and abs(diff) >= min_sv_length:
            svtype = "DEL" if diff < 0 else "INS"
        else:
            continue
    end = rec.stop if svtype in ("DEL", "DUP", "INV", "CNV", "CPX") else rec.pos
    if svtype == "INS":
        svlen = abs(diff)
        if not svlen and "SVLEN" in info and rec.info.get("SVLEN") is not None:
            v = rec.info["SVLEN"]
            svlen = abs(int(v[0] if isinstance(v, tuple) else v))
    else:
        svlen = end - rec.pos
    new_alt = alt if svtype in ("BND", "CTX") and symbolic else f"<{svtype}>"
    fields = [f"SVTYPE={svtype}", f"SVLEN={svlen}", f"END={max(end, rec.pos)}"]
    for k in carry:
        if k in rec.info:
            v = rec.info[k]
            fields.append(f"{k}={','.join(map(str, v)) if isinstance(v, tuple) else v}")
    sid = f"sv{i}"
    out.write(f"{rec.chrom}\t{rec.pos}\t{sid}\t{rec.ref[0]}\t{new_alt}\t.\tPASS\t{';'.join(fields)}\n")
    mapf.write(f"{sid}\t{rec.chrom}\t{rec.pos}\t{rec.ref}\t{','.join(alts)}\n")
    n += 1
out.close()
mapf.close()
print(f"{n} SV records written for SVAnnotate", file=sys.stderr)
PYEOF

        python3 prepare_sv_sites.py ~{vcf} ~{min_sv_length} ~{prefix}
        bgzip -f ~{prefix}.vcf
        tabix -f -p vcf ~{prefix}.vcf.gz
    >>>

    output {
        File sv_sites_vcf = "~{prefix}.vcf.gz"
        File sv_sites_vcf_idx = "~{prefix}.vcf.gz.tbi"
        File sv_sites_map = "~{prefix}.map.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 2 * ceil(size(vcf, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task RestoreSvAlleles {
    input {
        File svannotate_vcf
        File sv_sites_map
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat > restore_sv_alleles.py <<'PYEOF'
import sys

import pysam

vcf_path, map_path, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
orig = {}
with open(map_path) as f:
    for ln in f:
        sid, chrom, pos, ref, alts = ln.rstrip("\n").split("\t")
        orig[sid] = (chrom, pos, ref, alts)

vcf = pysam.VariantFile(vcf_path)
keys = [k for k in vcf.header.info.keys() if k.startswith("PREDICTED_")]
header = ["##fileformat=VCFv4.2"]
header += [str(r).rstrip("\n") for r in vcf.header.records if r.type == "CONTIG"]
header += [str(vcf.header.info[k].record).rstrip("\n") for k in keys]
header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

with open(prefix + ".vcf", "w") as out:
    out.write("\n".join(header) + "\n")
    for rec in vcf:
        chrom, pos, ref, alts = orig[rec.id]
        fields = []
        for k in keys:
            if k not in rec.info:
                continue
            v = rec.info[k]
            if v is True:
                fields.append(k)
            elif isinstance(v, tuple):
                fields.append(f"{k}={','.join(map(str, v))}")
            else:
                fields.append(f"{k}={v}")
        out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alts}\t.\t.\t{';'.join(fields) if fields else '.'}\n")
PYEOF

        python3 restore_sv_alleles.py ~{svannotate_vcf} ~{sv_sites_map} ~{prefix}
        bcftools sort -Oz -o ~{prefix}.vcf.gz ~{prefix}.vcf
        tabix -f -p vcf ~{prefix}.vcf.gz
    >>>

    output {
        File restored_vcf = "~{prefix}.vcf.gz"
        File restored_vcf_idx = "~{prefix}.vcf.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(svannotate_vcf, "GB") + size(sv_sites_map, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task TransferInfoFields {
    input {
        File vcf
        File vcf_idx
        File annotation_vcf
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        bcftools view -Oz -o annotation.vcf.gz ~{annotation_vcf}
        tabix -f -p vcf annotation.vcf.gz

        bcftools view -h ~{vcf} | grep '^##INFO=<ID=' | sed 's/^##INFO=<ID=\([^,]*\),.*/\1/' | sort -u > target_ids.txt
        bcftools view -h annotation.vcf.gz | grep '^##INFO=<ID=' | sed 's/^##INFO=<ID=\([^,]*\),.*/\1/' | sort -u > annotation_ids.txt
        new_ids=$(comm -13 target_ids.txt annotation_ids.txt | sed 's/^/INFO\//' | paste -sd, -)
        echo "Transferring: ${new_ids}" >&2

        if [[ -n "${new_ids}" ]]; then
            bcftools annotate \
                -a annotation.vcf.gz \
                -c "${new_ids}" \
                -Oz -o ~{prefix}.vcf.gz \
                ~{vcf}
        else
            cp ~{vcf} ~{prefix}.vcf.gz
        fi
        tabix -f -p vcf ~{prefix}.vcf.gz
    >>>

    output {
        File annotated_vcf = "~{prefix}.vcf.gz"
        File annotated_vcf_idx = "~{prefix}.vcf.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(vcf, "GB") + size(annotation_vcf, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task ConcatAnnotatedVcfs {
    input {
        Array[File] vcfs
        Array[File] vcf_idxs
        Array[File] status_tsvs
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        bcftools concat \
            --allow-overlaps \
            --file-list ~{write_lines(vcfs)} \
            -Oz -o ~{prefix}.vcf.gz
        tabix -f -p vcf ~{prefix}.vcf.gz

        printf "input_vcf\tn_samples\tn_records\tn_sv_records\thad_freq\thad_vep\thad_svannotate\tadded\n" > ~{prefix}.annotation_status.tsv
        cat ~{sep=' ' status_tsvs} >> ~{prefix}.annotation_status.tsv
    >>>

    output {
        File concat_vcf = "~{prefix}.vcf.gz"
        File concat_vcf_idx = "~{prefix}.vcf.gz.tbi"
        File status_tsv = "~{prefix}.annotation_status.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(vcfs, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}

task VcfToCarrierBed {
    input {
        File vcf
        File vcf_idx
        String vep_info_field
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        cat > vcf_to_carrier_bed.py <<'PYEOF'
import re
import subprocess
import sys

import pysam

vcf_path, vep_field, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
impact_rank = {"HIGH": 3, "MODERATE": 2, "LOW": 1, "MODIFIER": 0}
lof_terms = {"transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained",
             "frameshift_variant", "start_lost"}

vcf = pysam.VariantFile(vcf_path)
info = vcf.header.info
samples = list(vcf.header.samples)
csq_fields = []
if vep_field in info:
    m = re.search(r"Format: (\S+)", info[vep_field].description)
    csq_fields = m.group(1).split("|") if m else []
csq_idx = {k: i for i, k in enumerate(csq_fields)}
predicted = sorted(k for k in info.keys() if k.startswith("PREDICTED_"))


def per_allele(rec, key, a):
    if key not in info or key not in rec.info:
        return "."
    v = rec.info[key]
    if isinstance(v, tuple):
        v = v[a - 1] if info[key].number == "A" and len(v) >= a else ",".join(map(str, v))
    if isinstance(v, float):
        return f"{v:.6g}"
    return "." if v is None else str(v)


def joined(rec, key):
    if key not in rec.info:
        return "."
    v = rec.info[key]
    return ",".join(map(str, v)) if isinstance(v, tuple) else str(v)


def vep_columns(rec, a, n_alts):
    empty = [".", ".", ".", ".", ".", ".", "."]
    if not csq_fields or vep_field not in rec.info:
        return empty
    genes, cons, max_rank = [], [], -1
    coding, lof, missense, synonymous = [], [], [], []
    for entry in rec.info[vep_field]:
        p = entry.split("|")
        if "ALLELE_NUM" in csq_idx and p[csq_idx["ALLELE_NUM"]]:
            if p[csq_idx["ALLELE_NUM"]] != str(a):
                continue
        elif n_alts > 1:
            continue
        gene = p[csq_idx["SYMBOL"]] if "SYMBOL" in csq_idx and p[csq_idx["SYMBOL"]] else ""
        if not gene and "Gene" in csq_idx:
            gene = p[csq_idx["Gene"]]
        terms = p[csq_idx["Consequence"]].split("&") if "Consequence" in csq_idx else []
        impact = p[csq_idx["IMPACT"]] if "IMPACT" in csq_idx else ""
        max_rank = max(max_rank, impact_rank.get(impact, -1))
        if gene and gene not in genes:
            genes.append(gene)
        cons += [t for t in terms if t and t not in cons]
        if gene and "BIOTYPE" in csq_idx and p[csq_idx["BIOTYPE"]] == "protein_coding":
            for lst, hit in ((coding, True), (lof, lof_terms & set(terms)),
                             (missense, "missense_variant" in terms), (synonymous, "synonymous_variant" in terms)):
                if hit and gene not in lst:
                    lst.append(gene)
    if max_rank < 0 and not genes and not cons:
        return empty
    impacts = [k for k, r in impact_rank.items() if r == max_rank]
    cols = (genes, impacts, cons, coding, lof, missense, synonymous)
    return [",".join(x) if x else "." for x in cols]


query = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS\t[%GT\t]\n", vcf_path],
                         stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
header = ["#chrom", "start", "end", "id", "ref", "alt", "het_samples", "hom_samples", "n_het", "n_hom",
          "AC", "AN", "AF", "gene_window", "gene_body", "vep_genes", "vep_max_impact", "vep_consequences",
          "vep_protein_coding_genes", "vep_lof_genes", "vep_missense_genes", "vep_synonymous_genes"]
if predicted:
    header.append("svannotate")
n_rows = 0
with open(out_path, "w") as out:
    out.write("\t".join(header) + "\n")
    for rec, line in zip(vcf, query.stdout):
        f = line.rstrip("\n").split("\t")
        if f[0] != rec.chrom or int(f[1]) != rec.pos:
            sys.exit(f"bcftools query and pysam out of step at {rec.chrom}:{rec.pos}")
        gts = [re.split(r"[/|]", g) for g in f[2:2 + len(samples)]]
        alts = rec.alts or (".",)
        sv = ";".join(f"{k}={joined(rec, k)}" for k in predicted if k in rec.info) or "."
        for a, alt in enumerate(alts, start=1):
            al = str(a)
            het, hom = [], []
            for s, g in zip(samples, gts):
                n = g.count(al)
                if n == 0:
                    continue
                if n == len(g):
                    hom.append(s)
                else:
                    het.append(s)
            row = [rec.chrom, rec.start, rec.stop, rec.id or ".", rec.ref, alt,
                   ",".join(het) or ".", ",".join(hom) or ".", len(het), len(hom),
                   per_allele(rec, "AC", a), per_allele(rec, "AN", a), per_allele(rec, "AF", a),
                   joined(rec, "GENE_WINDOW"), joined(rec, "GENE_BODY")]
            row += vep_columns(rec, a, len(alts))
            if predicted:
                row.append(sv)
            out.write("\t".join(map(str, row)) + "\n")
            n_rows += 1
if query.wait() != 0:
    sys.exit("bcftools query failed")
print(f"{n_rows} allele rows, {len(samples)} samples, VEP fields: {len(csq_fields)}", file=sys.stderr)
PYEOF

        python3 vcf_to_carrier_bed.py ~{vcf} ~{vep_info_field} ~{prefix}.bed
        bgzip -f ~{prefix}.bed
        tabix -f -p bed ~{prefix}.bed.gz
    >>>

    output {
        File bed = "~{prefix}.bed.gz"
        File bed_idx = "~{prefix}.bed.gz.tbi"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 10 * ceil(size(vcf, "GB")) + 10,
        boot_disk_gb: 10,
        preemptible_tries: 2,
        max_retries: 0
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu: select_first([runtime_attr.cpu_cores, default_attr.cpu_cores])
        memory: select_first([runtime_attr.mem_gb, default_attr.mem_gb]) + " GiB"
        disks: "local-disk " + select_first([runtime_attr.disk_gb, default_attr.disk_gb]) + " HDD"
        bootDiskSizeGb: select_first([runtime_attr.boot_disk_gb, default_attr.boot_disk_gb])
        docker: docker
        preemptible: select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries: select_first([runtime_attr.max_retries, default_attr.max_retries])
    }
}
