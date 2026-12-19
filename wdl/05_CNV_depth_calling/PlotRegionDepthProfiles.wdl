version 1.0

# Cohort read-depth profile of a set of regions, with a gene-structure track and a segmental-duplication track
# above each depth panel (plot_region_rd_profile.R). Each cohort RD matrix ('#Chr Start End <samples>',
# bgzipped + tabix-indexed) is read in place over gs:// with pysam (OAuth token from the VM metadata server)
# and sliced to the regions plus a flank, so a genome-wide matrix is never localized. Depth becomes copy
# number with each sample's median coverage (cn = depth / median x 2). One column of panels per matrix, so a
# long-read and a short-read cohort can be plotted side by side, and one three-panel row per region.

import "../utils/Structs.wdl"

workflow PlotRegionDepthProfiles {
    input {
        Array[String] rd_matrices
        Array[String] matrix_labels
        Array[File] median_coverages
        File regions_bed
        String prefix

        Int flank_bp = 50000
        Float cn_max = 6
        Float? min_depth
        String title = "Read depth across the cohort"
        Float column_width = 11
        Float row_height = 7
        Int rows_per_page = 0
        Boolean write_cn_table = true
        String extra_args = ""

        File? segdup_bed
        File? genes
        File? samples
        File? highlight
        File? plot_script
        File font = "gs://fc-56cbbaa7-87bd-454f-aedf-4e923a9f3e0d/XZ/depth_profiles/inputs/Arial.ttf"

        String docker

        RuntimeAttr? runtime_attr_plot
    }

    parameter_meta {
        rd_matrices: "Cohort RD matrices ('#Chr Start End <samples>', bgzipped + tabix-indexed), gs:// paths, read in place"
        matrix_labels: "Panel label per matrix, same order, e.g. ['lrGS', 'srGS']"
        median_coverages: "Median coverage per matrix, same order: two rows, sample IDs then medians"
        regions_bed: "Regions to plot: chrom, start, end, ID, with a header line"
        flank_bp: "Base pairs shown each side of every region; the flank is shaded in the depth panel"
        segdup_bed: "Segmental duplications (chrom, start, end in the first three columns); unmerged shows the most"
        genes: "Gene track (chrom, start, end, gene, strand, feature) or a GENCODE GTF, which is converted"
        samples: "Optional file of sample IDs, one per line: only these are drawn"
        min_depth: "Optional coverage cutoff: samples below this in median_coverages are dropped"
        highlight: "Optional file of sample IDs drawn in colour over the grey lines"
        plot_script: "Overrides the copy of plot_region_rd_profile.R baked into the image at /opt/gd_scripts"
        font: "Arial TTF installed for cairo_pdf; defaults to the copy staged in the CNV workspace bucket"
        rows_per_page: "Region rows per PDF page; 0 puts every region on one tall page"
        write_cn_table: "Write the per-sample copy-number TSV alongside the PDF"
        extra_args: "Extra arguments appended to the plot_script call"
    }

    call PlotDepthProfiles {
        input:
            rd_matrices = rd_matrices,
            matrix_labels = matrix_labels,
            median_coverages = median_coverages,
            regions_bed = regions_bed,
            prefix = prefix,
            flank_bp = flank_bp,
            cn_max = cn_max,
            min_depth = min_depth,
            title = title,
            column_width = column_width,
            row_height = row_height,
            rows_per_page = rows_per_page,
            write_cn_table = write_cn_table,
            extra_args = extra_args,
            segdup_bed = segdup_bed,
            genes = genes,
            samples = samples,
            highlight = highlight,
            plot_script = plot_script,
            font = font,
            docker = docker,
            runtime_attr_override = runtime_attr_plot
    }

    output {
        File depth_profiles = PlotDepthProfiles.profiles
        File? copy_number_table = PlotDepthProfiles.cn_table
        Array[File] region_matrices = PlotDepthProfiles.region_matrices
        File plot_log = PlotDepthProfiles.log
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
        Float cn_max
        Float? min_depth
        String title
        Float column_width
        Float row_height
        Int rows_per_page
        Boolean write_cn_table
        String extra_args
        File? segdup_bed
        File? genes
        File? samples
        File? highlight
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

        # Plotting windows: every region widened by its own flank column, or by flank_bp when it has none,
        # then sorted and merged so no bin is fetched twice.
        awk -F'\t' -v OFS='\t' -v f=~{flank_bp} \
            '$2 ~ /^[0-9]+$/ {w = ($5 ~ /^[0-9]+$/) ? $5 : f; s = $2 - w; if (s < 0) s = 0
                print $1, int(s), int($3 + w)}' ~{regions_bed} \
            | sort -k1,1 -k2,2n \
            | awk -F'\t' -v OFS='\t' 'NR == 1 {c = $1; s = $2; e = $3; next}
                $1 == c && $2 <= e {if ($3 > e) e = $3; next}
                {print c, s, e; c = $1; s = $2; e = $3}
                END {if (NR) print c, s, e}' > windows.bed
        echo "regions: $(awk -F'\t' '$2 ~ /^[0-9]+$/' ~{regions_bed} | wc -l); windows: $(wc -l < windows.bed)" \
            | tee ~{prefix}.plot.log

        # Each matrix sliced to the windows through pysam: the image's tabix binary has no gs:// support.
        paste ~{write_lines(rd_matrices)} ~{write_lines(matrix_labels)} > matrices.tsv
        i=0
        while IFS=$'\t' read -r matrix label; do
            i=$((i + 1))
            out=$(printf '%s.%02d_%s.region_matrix.bed' "~{prefix}" "$i" "$label")
            python3 - "$matrix" windows.bed "$out" <<'PY'
import sys
import time
import pysam
path, windows, out = sys.argv[1:4]
tbx = pysam.TabixFile(path)
with open(out, "w") as fo:
    fo.write("\n".join(tbx.header) + "\n")
    for line in open(windows):
        c, s, e = line.split()[:3]
        for attempt in range(5):
            try:
                rows = list(tbx.fetch(c, int(s), int(e)))
                break
            except (OSError, ValueError):
                time.sleep(5 * (attempt + 1))
        else:
            sys.exit("could not fetch %s:%s-%s from %s" % (c, s, e, path))
        fo.write("".join(r + "\n" for r in rows))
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
            --rows-per-page ~{rows_per_page} \
            ~{if write_cn_table then "--out-table " + prefix + ".copy_number.tsv.gz" else ""} \
            --title "~{title}" \
            ~{if defined(segdup_bed) then "--sd " + segdup_bed else ""} \
            ~{if defined(samples) then "--samples " + samples else ""} \
            ~{if defined(highlight) then "--highlight " + highlight else ""} \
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
