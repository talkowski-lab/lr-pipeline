version 1.0

# Read-depth profiles of a set of regions with the depth-outlier samples drawn in colour: a sample whose
# in-region median falls below del_max is a DEL case and is drawn red, one above dup_min is a DUP case and
# is drawn blue, and every other sample stays grey. Cases are taken per region from a
# RegionFlankDepthMatrix table ('region,left,right' per cell), so the coloured set differs region by region.
# BuildDepthProfileCases turns that table into the regions TSV and the sample/class table that
# plot_region_rd_profile.R reads, and PlotRegionDepthProfiles draws the panels, one region per shard.

import "../utils/Structs.wdl"
import "PlotRegionDepthProfiles.wdl"

workflow PlotRegionDepthCases {
    input {
        File depth_table
        Array[String] rd_matrices
        Array[String] matrix_labels
        Array[File] median_coverages
        String prefix

        Float del_max = 0.6
        Float dup_min = 1.4
        Int min_cases = 0
        Int flank_bp = 50000
        Int target_bins = 3000
        Float cn_max = 6
        Float? min_depth
        String title = "Read depth across the cohort"
        Float column_width = 11
        Float row_height = 7
        Boolean write_cn_table = true
        String extra_args = ""

        File? segdup_bed
        File? genes
        File? samples
        File? plot_script
        File? concat_script

        String docker

        RuntimeAttr? runtime_attr_build_cases
        RuntimeAttr? runtime_attr_split
        RuntimeAttr? runtime_attr_plot
        RuntimeAttr? runtime_attr_concat
    }

    parameter_meta {
        depth_table: "RegionFlankDepthMatrix output: the CNV BED's first six columns, then one column per sample holding 'region,left,right' medians"
        rd_matrices: "Cohort RD matrices ('#Chr Start End <samples>', bgzipped + tabix-indexed), gs:// paths, read in place"
        matrix_labels: "Panel label per matrix, same order, e.g. ['lrGS', 'srGS']"
        median_coverages: "Median coverage per matrix, same order: two rows, sample IDs then medians"
        del_max: "A sample whose in-region median is below this is a DEL case, drawn red"
        dup_min: "A sample whose in-region median is above this is a DUP case, drawn blue"
        min_cases: "Regions with fewer cases than this are not plotted"
        flank_bp: "Base pairs shown each side of a region; the flank is shaded in the depth panel"
        target_bins: "Most bins drawn per panel; a wider region is coarsened to fit"
        samples: "Optional file of sample IDs, one per line: only these are drawn"
        plot_script: "Overrides the copy of plot_region_rd_profile.R baked into the image at /opt/gd_scripts"
        concat_script: "Overrides the copy of concat_region_pdfs.py baked into the image at /opt/gd_scripts"
        extra_args: "Extra arguments appended to the plot_script call"
    }

    call BuildDepthProfileCases {
        input:
            depth_table = depth_table,
            prefix = prefix,
            del_max = del_max,
            dup_min = dup_min,
            min_cases = min_cases,
            docker = docker,
            runtime_attr_override = runtime_attr_build_cases
    }

    call PlotRegionDepthProfiles.PlotRegionDepthProfiles {
        input:
            rd_matrices = rd_matrices,
            matrix_labels = matrix_labels,
            median_coverages = median_coverages,
            regions_bed = BuildDepthProfileCases.regions,
            prefix = prefix,
            flank_bp = flank_bp,
            target_bins = target_bins,
            cn_max = cn_max,
            min_depth = min_depth,
            title = title,
            column_width = column_width,
            row_height = row_height,
            write_cn_table = write_cn_table,
            extra_args = extra_args,
            segdup_bed = segdup_bed,
            genes = genes,
            samples = samples,
            highlight_classes = BuildDepthProfileCases.case_classes,
            plot_script = plot_script,
            concat_script = concat_script,
            docker = docker,
            runtime_attr_split = runtime_attr_split,
            runtime_attr_plot = runtime_attr_plot,
            runtime_attr_concat = runtime_attr_concat
    }

    output {
        File depth_profiles = PlotRegionDepthProfiles.depth_profiles
        File regions = BuildDepthProfileCases.regions
        File case_classes = BuildDepthProfileCases.case_classes
        File case_summary = BuildDepthProfileCases.summary
        File? copy_number_table = PlotRegionDepthProfiles.copy_number_table
        Array[File] region_profiles = PlotRegionDepthProfiles.region_profiles
    }
}

task BuildDepthProfileCases {
    input {
        File depth_table
        String prefix
        Float del_max
        Float dup_min
        Int min_cases
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 <<CODE
import gzip

# A sample's first number in a cell is its in-region median; the two flank medians are not used here. Cases
# go to the classes file and are drawn in colour, everything else is left out and stays grey.
path = "~{depth_table}"
opener = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
handle = opener(path, "rt")
header = handle.readline().lstrip("#").rstrip("\n").split("\t")
samples = header[6:]
if not samples:
    raise SystemExit("depth table header has no sample columns")

regions, classes, seen = [], [], {}
n_del = n_dup = n_missing = 0
for line in handle:
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    cells = f[6:]
    if len(cells) != len(samples):
        raise SystemExit("record %s has %d sample columns, header has %d" % (f[3], len(cells), len(samples)))
    # the same region name can carry a DEL and a DUP row, so make the plotting ID unique
    seen[f[3]] = seen.get(f[3], 0) + 1
    region_id = f[3] if seen[f[3]] == 1 else "%s_%s" % (f[3], f[4] or seen[f[3]])
    cases = []
    for sample, cell in zip(samples, cells):
        value = cell.split(",")[0]
        if value in ("", ".", "NA", "nan"):
            n_missing += 1
            continue
        value = float(value)
        if value < ~{del_max}:
            cases.append((region_id, sample, "DEL"))
        elif value > ~{dup_min}:
            cases.append((region_id, sample, "DUP"))
    if len(cases) < ~{min_cases}:
        continue
    n_del += sum(1 for c in cases if c[2] == "DEL")
    n_dup += sum(1 for c in cases if c[2] == "DUP")
    regions.append((f[0], f[1], f[2], region_id))
    classes.extend(cases)
handle.close()
if not regions:
    raise SystemExit("no regions left to plot; lower min_cases")

with open("~{prefix}.profile_regions.tsv", "w") as out:
    out.write("chrom\tstart\tend\tID\n")
    for r in regions:
        out.write("\t".join(r) + "\n")
with open("~{prefix}.case_classes.tsv", "w") as out:
    out.write("ID\tsample\tclass\n")
    for c in classes:
        out.write("\t".join(c) + "\n")
with open("~{prefix}.case_summary.txt", "w") as out:
    out.write("samples\t%d\nregions\t%d\nDEL_cases\t%d\nDUP_cases\t%d\nmissing_region_values\t%d\n"
              % (len(samples), len(regions), n_del, n_dup, n_missing))
print(open("~{prefix}.case_summary.txt").read())
CODE
    >>>

    output {
        File regions = "~{prefix}.profile_regions.tsv"
        File case_classes = "~{prefix}.case_classes.tsv"
        File summary = "~{prefix}.case_summary.txt"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 8,
        disk_gb: 2 * ceil(size(depth_table, "GB")) + 10,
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
