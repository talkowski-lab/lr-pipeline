version 1.0

# Genome-wide coverage for one sample from mosdepth's per-contig summary files. Each summary has a header and
# one row per contig (plus a 'total' row and, when mosdepth was run with --by, '<contig>_region' rows, both
# skipped):
#   chrom  length  bases  mean  min  max
# where 'bases' is the aligned sequence on that contig, so bases / length is its mean depth. The contig rows
# are pooled into one genome-wide row, each contig weighted by its length: mean_depth is the bases-weighted
# mean (total bases / total length) and median_depth is the length-weighted median of the per-contig means.
# Runs on one sample, so the outputs map straight back onto that sample's table columns.

import "../utils/Structs.wdl"

workflow SummarizeMosdepthCoverage {
    input {
        Array[File] mosdepth_summaries
        String sample_id
        String prefix

        Array[String] contigs = []

        String utils_docker

        RuntimeAttr? runtime_attr_summarize
    }

    parameter_meta {
        mosdepth_summaries: "This sample's mosdepth summary files, one per contig"
        sample_id: "Sample ID, written into the coverage row"
        contigs: "Restrict the genome to these contigs; empty means every contig found in the summaries"
        prefix: "Prefix for the output file"
    }

    call SummarizeSampleCoverage {
        input:
            mosdepth_summaries = mosdepth_summaries,
            sample_id = sample_id,
            contigs = contigs,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_summarize
    }

    output {
        File coverage_row = SummarizeSampleCoverage.coverage_row
        Int n_contigs = SummarizeSampleCoverage.n_contigs
        Float genome_length = SummarizeSampleCoverage.genome_length
        Float mean_depth = SummarizeSampleCoverage.mean_depth
        Float median_depth = SummarizeSampleCoverage.median_depth
    }
}

task SummarizeSampleCoverage {
    input {
        Array[File] mosdepth_summaries
        String sample_id
        Array[String] contigs
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 <<CODE
import sys

keep = set(line.strip() for line in open("~{write_lines(contigs)}") if line.strip())

# One (contig, length, bases, mean, min, max) per contig, taken from whichever summary file holds it. The
# 'total' row repeats what the contig rows already carry and the '_region' rows describe --by windows, not
# the genome, so both are skipped; a contig seen twice is counted once.
rows = {}
for path in open("~{write_lines(mosdepth_summaries)}"):
    for line in open(path.rstrip("\n")):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or f[0] in ("chrom", "total") or f[0].endswith("_region"):
            continue
        if keep and f[0] not in keep:
            continue
        rows.setdefault(f[0], (int(f[1]), int(f[2]), float(f[3]), float(f[4]), float(f[5])))
if not rows:
    sys.exit("no contig rows read for ~{sample_id}")
if keep - set(rows):
    sys.exit("contigs missing from the summaries of ~{sample_id}: %s" % ", ".join(sorted(keep - set(rows))))

genome_length = sum(r[0] for r in rows.values())
total_bases = sum(r[1] for r in rows.values())
mean_depth = total_bases / genome_length

# Length-weighted median of the per-contig mean depths: the contig means sorted, each weighted by how much of
# the genome it covers, and the one that crosses half the genome taken.
by_depth = sorted((r[2], r[0]) for r in rows.values())
half, seen = genome_length / 2.0, 0
median_depth = by_depth[-1][0]
for depth, length in by_depth:
    seen += length
    if seen >= half:
        median_depth = depth
        break

with open("~{prefix}.coverage_row.tsv", "w") as out:
    out.write("~{sample_id}\t%d\t%d\t%d\t%.2f\t%.2f\t%g\t%g\n"
              % (len(rows), genome_length, total_bases, mean_depth, median_depth,
                 min(r[3] for r in rows.values()), max(r[4] for r in rows.values())))
with open("n_contigs.txt", "w") as out:
    out.write("%d\n" % len(rows))
# Float, not Int: a genome is over 2^31 bases and Cromwell's Int is 32-bit signed.
with open("genome_length.txt", "w") as out:
    out.write("%d\n" % genome_length)
with open("mean_depth.txt", "w") as out:
    out.write("%.2f\n" % mean_depth)
with open("median_depth.txt", "w") as out:
    out.write("%.2f\n" % median_depth)
CODE
    >>>

    output {
        File coverage_row = "~{prefix}.coverage_row.tsv"
        Int n_contigs = read_int("n_contigs.txt")
        Float genome_length = read_float("genome_length.txt")
        Float mean_depth = read_float("mean_depth.txt")
        Float median_depth = read_float("median_depth.txt")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: ceil(size(mosdepth_summaries, "GB")) + 10,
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
