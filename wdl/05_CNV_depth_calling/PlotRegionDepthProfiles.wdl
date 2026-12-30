version 1.0

# Cohort read-depth profile of a set of regions, with a gene-structure track and a segmental-duplication track
# above each depth panel (plot_region_rd_profile.R). Each cohort RD matrix ('#Chr Start End <samples>',
# bgzipped + tabix-indexed) is read in place over gs:// with pysam (OAuth token from the VM metadata server)
# and sliced to one region plus a flank, so a genome-wide matrix is never localized. Depth becomes copy
# number with each sample's median coverage (cn = depth / median x 2). One column of panels per matrix, so a
# long-read and a short-read cohort can be plotted side by side.
# Regions are scattered one per shard and each shard picks its own bin size, coarsening the slice so a panel
# never holds more than target_bins points per sample: a 16 Mb region costs a shard no more than a 1 Mb one,
# which is what keeps the plot off the memory ceiling it hits when every region is drawn in one job.

import "../utils/Structs.wdl"

workflow PlotRegionDepthProfiles {
    input {
        Array[String] rd_matrices
        Array[String] matrix_labels
        Array[File] median_coverages
        File regions_bed
        String prefix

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
        File? highlight
        File? highlight_classes
        File? plot_script
        File? concat_script
        File font = "gs://fc-56cbbaa7-87bd-454f-aedf-4e923a9f3e0d/XZ/depth_profiles/inputs/Arial.ttf"

        String docker

        RuntimeAttr? runtime_attr_split
        RuntimeAttr? runtime_attr_plot
        RuntimeAttr? runtime_attr_concat
    }

    parameter_meta {
        rd_matrices: "Cohort RD matrices ('#Chr Start End <samples>', bgzipped + tabix-indexed), gs:// paths, read in place"
        matrix_labels: "Panel label per matrix, same order, e.g. ['lrGS', 'srGS']"
        median_coverages: "Median coverage per matrix, same order: two rows, sample IDs then medians"
        regions_bed: "Regions to plot: chrom, start, end, ID, with a header line and an optional per-region flank column"
        flank_bp: "Base pairs shown each side of a region without its own flank column; the flank is shaded in the depth panel"
        target_bins: "Most bins drawn per panel; a region wider than this times its matrix bin size is coarsened to fit"
        segdup_bed: "Segmental duplications (chrom, start, end in the first three columns); unmerged shows the most"
        genes: "Gene track (chrom, start, end, gene, strand, feature) or a GENCODE GTF, which is converted"
        samples: "Optional file of sample IDs, one per line: only these are drawn"
        min_depth: "Optional coverage cutoff: samples below this in median_coverages are dropped"
        highlight: "Optional file of sample IDs drawn in colour over the grey lines"
        highlight_classes: "Optional TSV with a header holding sample and class, and optionally ID to apply the classes per region: DEL samples are drawn red and DUP samples blue"
        plot_script: "Overrides the copy of plot_region_rd_profile.R baked into the image at /opt/gd_scripts"
        font: "Arial TTF installed for cairo_pdf; defaults to the copy staged in the CNV workspace bucket"
        write_cn_table: "Write the per-sample copy-number TSV alongside each PDF, and the concatenated table"
        concat_script: "Overrides the copy of concat_region_pdfs.py baked into the image at /opt/gd_scripts"
        extra_args: "Extra arguments appended to the plot_script call"
    }

    call SplitRegions {
        input:
            regions_bed = regions_bed,
            prefix = prefix,
            docker = docker,
            runtime_attr_override = runtime_attr_split
    }

    scatter (region in SplitRegions.region_files) {
        call PlotDepthProfiles {
            input:
                rd_matrices = rd_matrices,
                matrix_labels = matrix_labels,
                median_coverages = median_coverages,
                regions_bed = region,
                prefix = basename(region, ".region.tsv"),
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
                highlight = highlight,
                highlight_classes = highlight_classes,
                plot_script = plot_script,
                font = font,
                docker = docker,
                runtime_attr_override = runtime_attr_plot
        }
    }

    call ConcatRegionOutputs {
        input:
            profiles = PlotDepthProfiles.profiles,
            tables = select_all(PlotDepthProfiles.cn_table),
            concat_script = concat_script,
            prefix = prefix,
            docker = docker,
            runtime_attr_override = runtime_attr_concat
    }

    output {
        File depth_profiles = ConcatRegionOutputs.merged_profiles
        File? copy_number_table = ConcatRegionOutputs.merged_table
        Array[File] region_profiles = PlotDepthProfiles.profiles
        Array[File] region_matrices = flatten(PlotDepthProfiles.region_matrices)
        Array[File] plot_logs = PlotDepthProfiles.log
    }
}

task SplitRegions {
    input {
        File regions_bed
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 <<CODE
import re

# One file per region, header kept, so every shard reads the same format the plot script expects. The index
# prefix keeps the shards in the order of the input file, and the ID is made safe for a file name.
lines = [l.rstrip("\n") for l in open("~{regions_bed}") if l.strip()]
header = lines[0].lstrip("#")
cols = header.split("\t")
if "chrom" not in cols or "start" not in cols:
    raise SystemExit("--regions needs a header line with chrom, start, end, ID; got: %s" % header)
id_col = cols.index("ID") if "ID" in cols else 3
for i, line in enumerate(lines[1:], start=1):
    f = line.split("\t")
    name = re.sub(r"[^A-Za-z0-9._-]", "_", f[id_col] if id_col < len(f) else "region_%d" % i)
    with open("~{prefix}.%03d_%s.region.tsv" % (i, name), "w") as out:
        out.write(header + "\n" + line + "\n")
print("%d regions" % (len(lines) - 1))
CODE
    >>>

    output {
        Array[File] region_files = glob("*.region.tsv")
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 2,
        disk_gb: 10,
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

task PlotDepthProfiles {
    input {
        Array[String] rd_matrices
        Array[String] matrix_labels
        Array[File] median_coverages
        File regions_bed
        String prefix
        Int flank_bp
        Int target_bins
        Float cn_max
        Float? min_depth
        String title
        Float column_width
        Float row_height
        Boolean write_cn_table
        String extra_args
        File? segdup_bed
        File? genes
        File? samples
        File? highlight
        File? highlight_classes
        File? plot_script
        File font = "gs://fc-56cbbaa7-87bd-454f-aedf-4e923a9f3e0d/XZ/depth_profiles/inputs/Arial.ttf"
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        mkdir -p ~/.fonts && cp ~{font} ~/.fonts/ && fc-cache -f > /dev/null

        export GCS_OAUTH_TOKEN=$(curl -sS -H "Metadata-Flavor: Google" \
            http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token \
            | python3 -c 'import json,sys; print(json.load(sys.stdin)["access_token"])')

        # The shard's window, and the bin size that keeps it under target_bins points per sample.
        python3 <<CODE
lines = [l.rstrip("\n") for l in open("~{regions_bed}") if l.strip()]
cols = lines[0].lstrip("#").split("\t")
f = lines[1].split("\t")
r = dict(zip(cols, f))
flank = int(r["flank"]) if r.get("flank", "").isdigit() else ~{flank_bp}
lo = max(0, int(r["start"]) - flank)
hi = int(r["end"]) + flank
span = hi - lo
step = -(-span // ~{target_bins})
with open("window.txt", "w") as out:
    out.write("%s\t%d\t%d\t%d\n" % (r["chrom"], lo, hi, step))
CODE
        IFS=$'\t' read -r ctg lo hi step < window.txt
        echo "window: $ctg:$lo-$hi ($(( (hi - lo) / 1000 )) kb); target step: $step bp" | tee ~{prefix}.plot.log

        # Each matrix sliced to the window through pysam (the image's tabix has no gs:// support) and
        # coarsened on the way out: consecutive input bins are pooled by median until a pooled bin is at
        # least `step` wide, so a panel never carries more than ~target_bins points per sample.
        paste ~{write_lines(rd_matrices)} ~{write_lines(matrix_labels)} > matrices.tsv
        i=0
        while IFS=$'\t' read -r matrix label; do
            i=$((i + 1))
            out=$(printf '%s.%02d_%s.region_matrix.bed' "~{prefix}" "$i" "$label")
            python3 - "$matrix" "$ctg" "$lo" "$hi" "$step" "$out" <<'PY'
import sys
import time
from statistics import median
import pysam
path, ctg, lo, hi, step, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), \
    int(sys.argv[5]), sys.argv[6]
tbx = pysam.TabixFile(path)
for attempt in range(5):
    try:
        rows = list(tbx.fetch(ctg, lo, hi))
        break
    except (OSError, ValueError):
        time.sleep(5 * (attempt + 1))
else:
    sys.exit("could not fetch %s:%d-%d from %s" % (ctg, lo, hi, path))

def fmt(v):
    return "%d" % v if float(v).is_integer() else "%.2f" % v

n_in = n_out = 0
with open(out, "w") as fo:
    fo.write("\n".join(tbx.header) + "\n")
    pool = []
    span = None

    def flush():
        if not pool:
            return
        cols = [median(p[c] for p in pool) for c in range(len(pool[0]))]
        fo.write("%s\t%d\t%d\t%s\n" % (span[0], span[1], span[2], "\t".join(fmt(v) for v in cols)))

    for line in rows:
        f = line.split("\t")
        chrom, start, end = f[0], int(f[1]), int(f[2])
        n_in += 1
        if span is not None and (chrom != span[0] or end - span[1] > step):
            flush()
            n_out += 1
            pool, span = [], None
        if span is None:
            span = [chrom, start, end]
        span[2] = max(span[2], end)
        pool.append([float(v) for v in f[3:]])
    flush()
    if pool:
        n_out += 1
print("%d bins -> %d bins" % (n_in, n_out))
PY
            echo "$label: $(grep -vc '^#' "$out") bins from $matrix" | tee -a ~{prefix}.plot.log
            echo "$out" >> matrix_files.txt
        done < matrices.tsv

        # A GENCODE GTF is turned into the track the plot script reads; a track file is passed through.
        ~{if defined(genes) then "cp ~{genes} genes_in" else "touch genes_in"}
        if [ -s genes_in ] && [ "$(head -c 2 genes_in | xxd -p)" = "1f8b" ]; then
            mv genes_in genes_in.gz && gzip -cd genes_in.gz > genes_in
        fi
        if grep -qm1 'gene_name "' genes_in 2>/dev/null; then
            awk -F'\t' -v OFS='\t' '$3 == "transcript" || $3 == "exon" {
                if (match($9, /gene_name "[^"]+"/)) {
                    g = substr($9, RSTART + 11, RLENGTH - 12)
                    print $1, $4 - 1, $5, g, $7, $3
                }}' genes_in | gzip -c > gene_track.tsv.gz
            echo "gene track: $(gzip -cd gene_track.tsv.gz | wc -l) features from a GTF" | tee -a ~{prefix}.plot.log
        elif [ -s genes_in ]; then
            gzip -c genes_in > gene_track.tsv.gz
        fi

        Rscript ~{default="/opt/gd_scripts/plot_region_rd_profile.R" plot_script} \
            --matrix "$(paste -sd, matrix_files.txt)" \
            --labels "$(paste -sd, ~{write_lines(matrix_labels)})" \
            --median-cov "$(paste -sd, ~{write_lines(median_coverages)})" \
            --regions ~{regions_bed} \
            --flank ~{flank_bp} \
            --cn-max ~{cn_max} \
            ~{if defined(min_depth) then "--min-depth " + min_depth else ""} \
            --width ~{column_width} \
            --row-height ~{row_height} \
            --rows-per-page 1 \
            ~{if write_cn_table then "--out-table " + prefix + ".copy_number.tsv.gz" else ""} \
            --title "~{title}" \
            ~{if defined(segdup_bed) then "--sd " + segdup_bed else ""} \
            ~{if defined(samples) then "--samples " + samples else ""} \
            ~{if defined(highlight) then "--highlight " + highlight else ""} \
            ~{if defined(highlight_classes) then "--highlight-classes " + highlight_classes else ""} \
            $([ -s gene_track.tsv.gz ] && echo "--genes gene_track.tsv.gz") \
            ~{extra_args} \
            -o ~{prefix}.region_depth_profiles.pdf 2>&1 | tee -a ~{prefix}.plot.log

        gzip $(cat matrix_files.txt)
    >>>

    output {
        File profiles = "~{prefix}.region_depth_profiles.pdf"
        File? cn_table = "~{prefix}.copy_number.tsv.gz"
        Array[File] region_matrices = glob("*.region_matrix.bed.gz")
        File log = "~{prefix}.plot.log"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 8,
        disk_gb: 2 * ceil(size(median_coverages, "GB")) + 20,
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

task ConcatRegionOutputs {
    input {
        Array[File] profiles
        Array[File] tables
        File? concat_script
        String prefix
        String docker
        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euo pipefail

        python3 ~{default="/opt/gd_scripts/concat_region_pdfs.py" concat_script} \
            --input ~{write_lines(profiles)} \
            --output ~{prefix}.region_depth_profiles.pdf

        if [ -s ~{write_lines(tables)} ]; then
            first=true
            while read -r t; do
                if $first; then
                    gzip -cd "$t"
                    first=false
                else
                    gzip -cd "$t" | tail -n +2
                fi
            done < ~{write_lines(tables)} | gzip -c > ~{prefix}.copy_number.tsv.gz
        fi
    >>>

    output {
        File merged_profiles = "~{prefix}.region_depth_profiles.pdf"
        File? merged_table = "~{prefix}.copy_number.tsv.gz"
    }

    RuntimeAttr default_attr = object {
        cpu_cores: 1,
        mem_gb: 4,
        disk_gb: 3 * ceil(size(profiles, "GB") + size(tables, "GB")) + 10,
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
