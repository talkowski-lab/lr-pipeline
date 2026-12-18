version 1.0

# Genome-wide coverage per sample from mosdepth's per-contig summary files. Each summary has a header and one
# row per contig (plus a 'total' row and, when mosdepth was run with --by, '<contig>_region' rows, both
# skipped):
#   chrom  length  bases  mean  min  max
# where 'bases' is the aligned sequence on that contig, so bases / length is its mean depth. Per sample the
# contig rows are pooled genome-wide, each contig weighted by its length: mean_depth is the bases-weighted
# mean (total bases / total length) and median_depth is the length-weighted median of the per-contig means.
# The work is a fraction of a second per sample, so samples are handled batch_size at a time on one VM rather
# than one VM each; the batch rows are concatenated into a single cohort table.

import "../utils/Structs.wdl"

workflow SummarizeMosdepthCoverage {
    input {
        Array[Array[File]] mosdepth_summaries
        Array[String] sample_ids
        String prefix

        Int batch_size = 200
        Array[String] contigs = []

        String utils_docker

        RuntimeAttr? runtime_attr_summarize
        RuntimeAttr? runtime_attr_concat
    }

    parameter_meta {
        mosdepth_summaries: "Per-sample mosdepth summary files, one inner array per sample, same order as sample_ids"
        sample_ids: "Sample IDs, in the order of mosdepth_summaries"
        batch_size: "Samples handled by one task; the per-sample work is sub-second, so the VM is the cost"
        contigs: "Restrict the genome to these contigs; empty means every contig found in the summaries"
        prefix: "Prefix for the output table"
    }

    Int n_samples = length(sample_ids)
    Int n_batches = (n_samples + batch_size - 1) / batch_size

    scatter (b in range(n_batches)) {
        scatter (i in range(n_samples)) {
            if (i / batch_size == b) {
                Array[File] batch_member_files = mosdepth_summaries[i]
                String batch_member_id = sample_ids[i]
            }
        }
        call SummarizeBatch {
            input:
                batch_summaries = select_all(batch_member_files),
                batch_sample_ids = select_all(batch_member_id),
                contigs = contigs,
                prefix = prefix + ".batch_" + b,
                docker = utils_docker,
                runtime_attr_override = runtime_attr_summarize
        }
    }

    call ConcatCoverageRows {
        input:
            batch_tables = SummarizeBatch.coverage_rows,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_concat
    }

    output {
        File coverage_summary_table = ConcatCoverageRows.coverage_table
    }
}

task SummarizeBatch {
    input {
        Array[Array[File]] batch_summaries
        Array[String] batch_sample_ids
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

# write_tsv puts one sample per line, that sample's localized summary paths tab separated, in the same order
# as write_lines gives the sample IDs.
paths = [line.rstrip("\n").split("\t") for line in open("~{write_tsv(batch_summaries)}")]
ids = [line.rstrip("\n") for line in open("~{write_lines(batch_sample_ids)}")]
if len(paths) != len(ids):
    sys.exit("%d sample path rows but %d sample IDs" % (len(paths), len(ids)))

out = open("~{prefix}.coverage_rows.tsv", "w")
for sample_id, sample_paths in zip(ids, paths):
    # One (contig, length, bases, mean, min, max) per contig, taken from whichever summary file holds it. The
    # 'total' row repeats what the contig rows already carry and the '_region' rows describe --by windows, not
    # the genome, so both are skipped; a contig seen twice is counted once.
    rows = {}
    for path in sample_paths:
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or f[0] in ("chrom", "total") or f[0].endswith("_region"):
                continue
            if keep and f[0] not in keep:
                continue
            rows.setdefault(f[0], (int(f[1]), int(f[2]), float(f[3])))
    if not rows:
        sys.exit("no contig rows read for %s" % sample_id)
    if keep - set(rows):
        sys.exit("contigs missing from the summaries of %s: %s" % (sample_id, ", ".join(sorted(keep - set(rows)))))

    genome_length = sum(r[0] for r in rows.values())
    mean_depth = sum(r[1] for r in rows.values()) / genome_length

    # Length-weighted median of the per-contig mean depths: the contig means sorted, each weighted by how much
    # of the genome it covers, and the one that crosses half the genome taken.
    by_depth = sorted((r[2], r[0]) for r in rows.values())
    half, seen = genome_length / 2.0, 0
    median_depth = by_depth[-1][0]
    for depth, length in by_depth:
        seen += length
        if seen >= half:
            median_depth = depth
            break

    out.write("%s\t%.2f\t%.2f\t%d\n" % (sample_id, mean_depth, median_depth, len(rows)))
out.close()
CODE
    >>>

    output {
        File coverage_rows = "~{prefix}.coverage_rows.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: ceil(size(batch_summaries, "GB")) + 10,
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

task ConcatCoverageRows {
    input {
        Array[File] batch_tables
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        printf 'sample\tmean_depth\tmedian_depth\tn_contigs\n' > ~{prefix}.coverage_summary.tsv
        cat $(cat ~{write_lines(batch_tables)}) >> ~{prefix}.coverage_summary.tsv
    >>>

    output {
        File coverage_table = "~{prefix}.coverage_summary.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: ceil(size(batch_tables, "GB")) + 10,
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
