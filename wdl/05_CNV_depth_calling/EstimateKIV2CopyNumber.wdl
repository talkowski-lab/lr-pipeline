version 1.0

# LPA KIV-2 repeat copy number per sample from per-base mosdepth coverage. Every KIV-2 unit a sample carries
# collapses onto the copies present in the reference, so depth over the KIV-2 interval rises in proportion to the
# sample's total unit count. Each sample's per-base BED is tabix-sliced to the LPA gene plus a flank and binned in
# place (per-bin median of per-base depth, as CreateCohortDepthFiles bins it), the bins overlapping KIV-2 are set
# aside, and the rest of the window gives a local diploid baseline, so the comparison never leaves the locus:
#   total KIV-2 units (both alleles) = 2 * (median KIV-2 depth / median local depth) * ref_units
# Medians are used throughout, and the per-unit medians are reported as a QC: the reference units are near identical,
# so a unit far from the others means the interval or the alignment is off. The estimate is the sum over both
# alleles; separating them needs allele-specific variants inside the repeat.

import "../utils/Structs.wdl"

workflow EstimateKIV2CopyNumber {
    input {
        Array[File] per_base_beds
        Array[File] per_base_bed_idxs
        Array[String] sample_ids
        String prefix

        String lpa_region = "chr6:160531482-160664275"
        String kiv2_region = "chr6:160611568-160646868"
        String kiv2_array_region = "chr6:160613619-160646930"
        Int bin_size = 1000
        Int flank_bp = 50000
        Int unit_bp = 5552
        Float ref_units = 6
        Int edge_margin_bp = 1000

        String utils_docker

        RuntimeAttr? runtime_attr_bin
        RuntimeAttr? runtime_attr_merge
    }

    parameter_meta {
        per_base_beds: "Per-sample mosdepth per-base coverage, one bgzipped BED per sample, same order as sample_ids. Run mosdepth without -Q: the reference KIV-2 copies are near identical, so a MAPQ filter removes the signal."
        per_base_bed_idxs: "The tabix index (.csi or .tbi) of each per-base BED, same order"
        bin_size: "Width of the bins the window is reduced to, each bin the median of its per-base depths"
        lpa_region: "LPA gene, 1-based inclusive; GRCh38 default"
        kiv2_region: "KIV-2 repeat array, 1-based inclusive; GRCh38 default, the interval the DRAGEN LPA caller counts over"
        kiv2_array_region: "The ref_units reference units themselves, 1-based inclusive, used for the area estimate; GRCh38 default is six units of unit_bp from the first unit at chr6:160613619"
        flank_bp: "Flank added to each side of lpa_region, part of the local baseline"
        unit_bp: "Length of one KIV-2 unit, for the per-unit QC"
        ref_units: "Copies of the unit in the reference; 6 in GRCh38. Some pipelines use 6.2, an empirical adjustment that centres estimates closer to integers"
        edge_margin_bp: "Bins within this distance of a KIV-2 boundary are left out of both the repeat and the baseline, so partially overlapping bins do not pull either one"
    }

    scatter (i in range(length(per_base_beds))) {
        call BinRegionAndEstimate {
            input:
                per_base_bed = per_base_beds[i],
                per_base_bed_idx = per_base_bed_idxs[i],
                sample_id = sample_ids[i],
                prefix = prefix + "." + sample_ids[i],
                lpa_region = lpa_region,
                kiv2_region = kiv2_region,
                kiv2_array_region = kiv2_array_region,
                bin_size = bin_size,
                flank_bp = flank_bp,
                unit_bp = unit_bp,
                ref_units = ref_units,
                edge_margin_bp = edge_margin_bp,
                docker = utils_docker,
                runtime_attr_override = runtime_attr_bin
        }
    }

    call MergeEstimates {
        input:
            estimates = BinRegionAndEstimate.estimate,
            unit_tables = BinRegionAndEstimate.unit_profile,
            region_tables = BinRegionAndEstimate.region_coverage,
            prefix = prefix,
            docker = utils_docker,
            runtime_attr_override = runtime_attr_merge
    }

    output {
        Array[Int] LPA_KIV2_copy = BinRegionAndEstimate.LPA_KIV2_copy
        Array[Float] kiv2_units = BinRegionAndEstimate.kiv2_units
        File kiv2_copy_number = MergeEstimates.merged_estimates
        File kiv2_unit_profiles = MergeEstimates.merged_units
        File lpa_region_coverage = MergeEstimates.merged_regions
    }
}

task BinRegionAndEstimate {
    input {
        File per_base_bed
        File per_base_bed_idx
        String sample_id
        String prefix
        String lpa_region
        String kiv2_region
        String kiv2_array_region
        Int bin_size
        Int flank_bp
        Int unit_bp
        Float ref_units
        Int edge_margin_bp
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        ln -s ~{per_base_bed} per_base.bed.gz
        ln -s ~{per_base_bed_idx} per_base.bed.gz.~{sub(basename(per_base_bed_idx), ".*\\.", "")}

        python3 <<CODE
import re
import subprocess
import sys
from statistics import median

def parse(text):
    m = re.fullmatch(r"([^:]+):(\d+)-(\d+)", text.strip())
    if not m:
        sys.exit("cannot parse region %s" % text)
    return m.group(1), int(m.group(2)), int(m.group(3))

chrom, lpa_start, lpa_end = parse("~{lpa_region}")
kchrom, kiv2_start, kiv2_end = parse("~{kiv2_region}")
achrom, array_start, array_end = parse("~{kiv2_array_region}")
if kchrom != chrom or achrom != chrom:
    sys.exit("lpa_region, kiv2_region and kiv2_array_region must be on one contig")
flank = ~{flank_bp}
margin = ~{edge_margin_bp}
unit_bp = ~{unit_bp}
ref_units = ~{ref_units}
win_start, win_end = lpa_start - flank, lpa_end + flank

bin_bp = ~{bin_size}

def weighted_median(pairs):
    """Median depth of a stretch of bases given as (depth, number of bases) runs."""
    pairs.sort()
    half = sum(n for _, n in pairs) / 2.0
    seen = 0
    for depth, n in pairs:
        seen += n
        if seen >= half:
            return depth
    return pairs[-1][0]

# mosdepth per-base BED is bgzipped and indexed, so only the window is read: chrom, 0-based start, end exclusive,
# depth, one row per run of constant depth. Bins are anchored at multiples of bin_bp, the way CreateCohortDepthFiles
# bins the same files, and each bin is the median of its per-base depths.
text = subprocess.run(["tabix", "per_base.bed.gz", "%s:%d-%d" % (chrom, win_start, win_end)],
                      check=True, capture_output=True, text=True).stdout
runs = {}
for line in text.splitlines():
    f = line.split("\t")
    start, end, depth = int(f[1]), int(f[2]), float(f[3])
    start, end = max(start, win_start - 1), min(end, win_end)
    pos = start
    while pos < end:
        b = pos // bin_bp
        stop = min((b + 1) * bin_bp, end)
        runs.setdefault(b, []).append((depth, stop - pos))
        pos = stop

if not runs:
    sys.exit("no per-base coverage in %s:%d-%d" % (chrom, win_start, win_end))
# 1-based inclusive bin coordinates, as the binned read-count tables carry them.
rows = [(b * bin_bp + 1, (b + 1) * bin_bp, weighted_median(pairs)) for b, pairs in sorted(runs.items())]

kiv2, local = [], []
for start, end, depth in rows:
    if end >= kiv2_start + margin and start <= kiv2_end - margin:
        kiv2.append((start, end, depth))
    elif end < kiv2_start - margin or start > kiv2_end + margin:
        local.append((start, end, depth))

if not kiv2:
    sys.exit("no bins inside the KIV-2 interval")
if not local:
    sys.exit("no bins left for the local baseline")

kiv2_med = median([d for _, _, d in kiv2])
local_med = median([d for _, _, d in local])
ratio = kiv2_med / local_med if local_med else float("nan")
units = 2 * ratio * ref_units

# Second estimate, from the depth integral over the reference units. The total read mass over a collapsed array
# is the sample's unit count times the unit length times the per-haplotype depth, whatever the aligner does with
# reads inside the array, so this one does not depend on coverage being flat across the units.
area = sum(d * (min(e, array_end) - max(s, array_start) + 1)
           for s, e, d in rows if e >= array_start and s <= array_end)
units_area = area / (unit_bp * (local_med / 2)) if local_med else float("nan")

# LPA_KIV2_copy is the reported copy number: the median-ratio estimate rounded to a whole number of units,
# since a sample carries an integer number of them. kiv2_units and kiv2_units_area keep the raw estimates.
lpa_kiv2_copy = int(round(units))

with open("~{prefix}.kiv2_estimate.tsv", "w") as out:
    out.write("sample\tLPA_KIV2_copy\tkiv2_units\tkiv2_units_area\tkiv2_median_depth\tlocal_median_depth\t"
              "depth_ratio\tref_units\tbin_bp\tn_bins_kiv2\tn_bins_local\tregion\n")
    out.write("~{sample_id}\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.4f\t%s\t%d\t%d\t%d\t%s:%d-%d\n"
              % (lpa_kiv2_copy, units, units_area, kiv2_med, local_med, ratio, ref_units, bin_bp, len(kiv2),
                 len(local), chrom, win_start, win_end))

with open("kiv2_copy.txt", "w") as out:
    out.write("%d\n" % lpa_kiv2_copy)

with open("kiv2_units.txt", "w") as out:
    out.write("%.2f\n" % units)

with open("~{prefix}.kiv2_units.tsv", "w") as out:
    out.write("sample\tunit\tchrom\tstart\tend\tmedian_depth\tn_bins\tratio_to_local\n")
    for i, us in enumerate(range(kiv2_start, kiv2_end, unit_bp), 1):
        ue = min(us + unit_bp - 1, kiv2_end)
        vals = [d for s, e, d in kiv2 if s <= ue and e >= us]
        if not vals:
            continue
        um = median(vals)
        out.write("~{sample_id}\t%d\t%s\t%d\t%d\t%.2f\t%d\t%.4f\n"
                  % (i, chrom, us, ue, um, len(vals), um / local_med if local_med else float("nan")))

with open("~{prefix}.lpa_region_coverage.tsv", "w") as out:
    out.write("sample\tchrom\tstart\tend\tdepth\tin_kiv2\n")
    for start, end, depth in rows:
        flag = "KIV2" if (end >= kiv2_start and start <= kiv2_end) else "flank"
        out.write("~{sample_id}\t%s\t%d\t%d\t%.2f\t%s\n" % (chrom, start, end, depth, flag))
CODE
    >>>

    output {
        Int LPA_KIV2_copy = read_int("kiv2_copy.txt")
        Float kiv2_units = read_float("kiv2_units.txt")
        File estimate = "~{prefix}.kiv2_estimate.tsv"
        File unit_profile = "~{prefix}.kiv2_units.tsv"
        File region_coverage = "~{prefix}.lpa_region_coverage.tsv"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: ceil(size(per_base_bed, "GB")) + 10,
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

task MergeEstimates {
    input {
        Array[File] estimates
        Array[File] unit_tables
        Array[File] region_tables
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        head -1 ~{estimates[0]} > ~{prefix}.kiv2_copy_number.tsv
        for f in ~{sep=' ' estimates}; do
            tail -n +2 "$f" >> ~{prefix}.kiv2_copy_number.tsv
        done

        head -1 ~{unit_tables[0]} > ~{prefix}.kiv2_unit_profiles.tsv
        for f in ~{sep=' ' unit_tables}; do
            tail -n +2 "$f" >> ~{prefix}.kiv2_unit_profiles.tsv
        done

        head -1 ~{region_tables[0]} > ~{prefix}.lpa_region_coverage.tsv
        for f in ~{sep=' ' region_tables}; do
            tail -n +2 "$f" >> ~{prefix}.lpa_region_coverage.tsv
        done
        gzip ~{prefix}.lpa_region_coverage.tsv
    >>>

    output {
        File merged_estimates = "~{prefix}.kiv2_copy_number.tsv"
        File merged_units = "~{prefix}.kiv2_unit_profiles.tsv"
        File merged_regions = "~{prefix}.lpa_region_coverage.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: 2 * ceil(size(region_tables, "GB")) + 10,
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
