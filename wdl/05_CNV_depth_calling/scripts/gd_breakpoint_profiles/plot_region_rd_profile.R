#!/usr/bin/env Rscript
# Read-depth profile across a region, straight from a cohort depth matrix (#Chr Start End <sample> ...), with
# a gene-structure track and a segmental-duplication track stacked above it. One column per matrix, so a
# long-read and a short-read cohort can be put side by side; one row of panels per region. Depth is turned
# into copy number with each sample's median coverage (cn = depth / median x 2) when --median-cov is given.
# PDF: the Quartz device on macOS, cairo_pdf elsewhere (Arial must be installed), so the same script runs
# locally and inside the PlotRegionDepthProfiles WDL container.
suppressPackageStartupMessages({
    library(optparse)
    library(ggplot2)
    library(data.table)
    library(patchwork)
})

opt <- parse_args(OptionParser(
    usage = "%prog --matrix cohort.RD.txt.gz --regions r.tsv --sd sd.bed.gz --genes gencode.tsv.gz -o out.pdf",
    description = paste("Cohort read-depth profile per region from a cohort depth matrix, under a gene",
                        "structure track and a segmental duplication track."),
    option_list = list(
        make_option("--matrix", help = "cohort depth matrix/matrices, comma-separated [required]"),
        make_option("--labels", help = "panel label per matrix, comma-separated [matrix file names]"),
        make_option("--median-cov", dest = "median_cov",
                    help = "median-coverage file per matrix, comma-separated: two rows, sample IDs then medians"),
        make_option("--regions", help = "TSV with chrom, start, end, ID (regions without flanks) [required]"),
        make_option("--flank", type = "double", default = 0,
                    help = paste("bp shown each side of the region; 0 plots everything the matrix holds;",
                                 "a 'flank' column in --regions overrides it per region [%default]")),
        make_option("--sd", help = "segmental duplication BED (chrom, start, end), gzipped or not"),
        make_option("--genes", help = "gene track TSV: chrom, start, end, gene, strand, feature (exon/transcript)"),
        make_option("--samples", help = "file of sample IDs, one per line: only these are drawn"),
        make_option("--min-depth", dest = "min_depth", type = "double",
                    help = "drop samples whose coverage in --median-cov is below this [keep all]"),
        make_option("--highlight", help = "file of sample IDs drawn in colour on top of the grey lines"),
        make_option("--highlight-classes", dest = "highlight_classes",
                    help = paste("TSV with a header holding sample and class, and optionally ID to apply the",
                                 "classes per region: DEL samples are drawn red and DUP samples blue over the",
                                 "grey lines")),
        make_option("--cn-max", dest = "cn_max", type = "double", default = 6, help = "y axis max [%default]"),
        make_option("--title", default = "Read depth across the cohort", help = "page title"),
        make_option("--width", type = "double", default = 11, help = "width of one column, inches [%default]"),
        make_option("--row-height", dest = "row_height", type = "double", default = 7,
                    help = "height of one region row, inches [%default]"),
        make_option("--rows-per-page", dest = "rows_per_page", type = "integer", default = 0,
                    help = "region rows per PDF page; 0 puts every region on one tall page [%default]"),
        make_option("--out-table", dest = "out_table",
                    help = "also write a per-sample copy-number table (TSV, gzipped if the name ends .gz)"),
        make_option(c("-o", "--out"), help = "output PDF [required]"))))
for (k in c("matrix", "regions", "out")) if (is.null(opt[[k]])) stop("--", k, " is required (-h for help)")

split_opt <- function(x) if (is.null(x)) NULL else trimws(strsplit(x, ",")[[1]])
mats <- split_opt(opt$matrix)
labs <- if (is.null(opt$labels)) sub("\\.(bed|txt|tsv)(\\.gz)?$", "", basename(mats)) else split_opt(opt$labels)
meds <- split_opt(opt$median_cov)
if (length(labs) != length(mats)) stop("--labels must have one entry per --matrix")
if (!is.null(meds) && length(meds) != length(mats)) stop("--median-cov must have one entry per --matrix")

read_ids <- function(path) if (is.null(path)) NULL else fread(path, header = FALSE)$V1
keep <- read_ids(opt$samples)
hi <- read_ids(opt$highlight)

# Per-region case sets drawn in a fixed colour per class, unlike --highlight, which gives each sample its own.
hc <- NULL
if (!is.null(opt$highlight_classes)) {
    hc <- fread(opt$highlight_classes)
    miss <- setdiff(c("sample", "class"), names(hc))
    if (length(miss)) stop("--highlight-classes needs a header with sample and class; missing: ",
                           paste(miss, collapse = ", "))
}
class_colours <- c(DEL = "#D62728", DUP = "#1F77B4")

# Median coverage per sample: two rows, sample IDs then medians.
read_medians <- function(path) {
    m <- fread(path, header = FALSE)
    setNames(as.numeric(unlist(m[2])), as.character(unlist(m[1])))
}
medians <- if (is.null(meds)) NULL else lapply(meds, read_medians)
if (!is.null(opt$min_depth) && is.null(medians)) stop("--min-depth needs --median-cov")

indexed <- function(p) grepl("^gs://|^https?://", p) ||
    file.exists(paste0(p, ".tbi")) || file.exists(paste0(p, ".csi"))

# One matrix sliced to a window, melted long. Indexed matrices are sliced with tabix so a genome-wide one is
# never read whole; anything else is read and filtered.
read_window <- function(path, ctg, lo, hi) {
    if (indexed(path)) {
        hdr <- fread(cmd = sprintf("tabix -H '%s' | tail -1", path), header = FALSE, sep = "\t")
        d <- fread(cmd = sprintf("tabix '%s' '%s:%.0f-%.0f'", path, ctg, lo + 1, hi), header = FALSE)
        if (nrow(d) == 0) return(NULL)
        setnames(d, as.character(unlist(hdr)))
    } else {
        d <- fread(cmd = sprintf("gzip -cdf '%s'", path))
        d <- d[d[[1]] == ctg & d[[3]] > lo & d[[2]] < hi]
        if (nrow(d) == 0) return(NULL)
    }
    setnames(d, 1:3, c("chrom", "start", "end"))
    long <- melt(d, id.vars = c("chrom", "start", "end"), variable.name = "sample", value.name = "depth")
    long[, sample := as.character(sample)]
    long[, depth := as.numeric(depth)]
    long[]
}

# BED-like track reader. No header is assumed and '#' lines are dropped, so a plain BED and one carrying a
# '#chrom ...' header line (UCSC genomicSuperDups, for one) both read correctly; coordinates are coerced
# because such a header otherwise makes the whole column character.
read_track <- function(path, ctg, lo, hi, cols) {
    t <- fread(cmd = sprintf("gzip -cdf '%s'", path), header = FALSE, sep = "\t")
    setnames(t, seq_along(cols), cols)
    t <- t[!startsWith(as.character(chrom), "#")]
    t[, `:=`(start = as.numeric(start), end = as.numeric(end))]
    t[chrom == ctg & end > lo & start < hi]
}

read_bed <- function(path, ctg, lo, hi) {
    if (is.null(path)) return(NULL)
    b <- read_track(path, ctg, lo, hi, c("chrom", "start", "end"))
    b[, .(chrom, start = pmax(start, lo), end = pmin(end, hi))]
}

font <- "Arial"
th_depth <- theme_bw(base_size = 22, base_family = font) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 18))
th_track <- theme_bw(base_size = 22, base_family = font) +
    theme(panel.grid = element_blank(), axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.title = element_blank(), plot.margin = margin(2, 5, 0, 5))

# Gene track: one row per gene, transcripts as a line, exons as boxes; genes packed onto as few rows as fit.
gene_panel <- function(g, xlim, show_y_title) {
    if (is.null(g) || nrow(g) == 0) {
        return(ggplot() + scale_x_continuous(limits = xlim, expand = c(0, 0)) +
               labs(y = if (show_y_title) "genes" else NULL) + th_track +
               theme(axis.title.y = element_text(size = 15)))
    }
    span <- g[, .(s = min(start), e = max(end)), by = gene][order(s)]
    span[, row := 0L]
    rows <- numeric(0)
    for (i in seq_len(nrow(span))) {
        free <- which(rows < span$s[i])
        j <- if (length(free)) free[1] else length(rows) + 1
        rows[j] <- span$e[i]
        span$row[i] <- j
    }
    g <- merge(g, span[, .(gene, row)], by = "gene")
    lo <- xlim[1] * 1e6
    hi <- xlim[2] * 1e6
    tx <- g[feature == "transcript"][, `:=`(start = pmax(start, lo), end = pmin(end, hi))]
    ex <- g[feature == "exon"][, `:=`(start = pmax(start, lo), end = pmin(end, hi))]
    ggplot() +
        geom_segment(data = tx, aes(x = start / 1e6, xend = end / 1e6, y = row, yend = row),
                     colour = "grey30", linewidth = 0.5) +
        geom_rect(data = ex, aes(xmin = start / 1e6, xmax = end / 1e6, ymin = row - 0.3, ymax = row + 0.3),
                  fill = "#2C5F8A", colour = NA) +
        geom_text(data = span, aes((pmax(s / 1e6, xlim[1]) + pmin(e / 1e6, xlim[2])) / 2, row + 0.55, label = gene),
                  family = font, size = 5.2, vjust = 0) +
        scale_x_continuous(limits = xlim, expand = c(0, 0)) +
        scale_y_continuous(limits = c(0.3, max(span$row) + 1.1), expand = c(0, 0)) +
        labs(y = if (show_y_title) "genes" else NULL) + th_track +
        theme(axis.title.y = element_text(size = 15))
}

sd_panel <- function(s, xlim, show_y_title) {
    p <- ggplot() +
        scale_x_continuous(limits = xlim, expand = c(0, 0)) +
        scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        labs(y = if (show_y_title) "SD" else NULL) + th_track +
        theme(axis.title.y = element_text(size = 15))
    if (is.null(s) || nrow(s) == 0) return(p)
    p + geom_rect(data = s, aes(xmin = start / 1e6, xmax = end / 1e6, ymin = 0.15, ymax = 0.85),
                  fill = "#C77B2B", colour = NA)
}

depth_panel <- function(p, r, lab, xlim, show_y_title) {
    p[, x := (start + end) / 2e6]
    md <- p[, .(cn = median(cn, na.rm = TRUE)), by = x]
    g <- ggplot() +
        annotate("rect", xmin = xlim[1], xmax = r$start / 1e6, ymin = -Inf, ymax = Inf, fill = "grey93") +
        annotate("rect", xmin = r$end / 1e6, xmax = xlim[2], ymin = -Inf, ymax = Inf, fill = "grey93") +
        geom_hline(yintercept = if (is.null(medians)) NA_real_ else 2, colour = "grey40", linetype = "dotted") +
        geom_line(data = p, aes(x, pmin(cn, opt$cn_max), group = sample), colour = "grey55",
                  linewidth = 0.25, alpha = 0.5)
    if (!is.null(hi) && any(p$sample %in% hi)) {
        g <- g + geom_line(data = p[sample %in% hi], aes(x, pmin(cn, opt$cn_max), colour = sample),
                           linewidth = 0.8) +
            scale_colour_brewer(palette = "Set1", name = NULL)
    }
    cases <- NULL
    if (!is.null(hc)) {
        cases <- if ("ID" %in% names(hc)) hc[ID == r$ID] else hc
        cases <- cases[sample %in% p$sample]
        if (nrow(cases) > 0) {
            d <- merge(p, cases[, .(sample, class)], by = "sample")
            g <- g + geom_line(data = d, aes(x, pmin(cn, opt$cn_max), group = sample, colour = class),
                               linewidth = 0.8) +
                scale_colour_manual(values = class_colours, name = NULL, drop = TRUE)
        }
    }
    g + geom_line(data = md, aes(x, pmin(cn, opt$cn_max)), colour = "black", linewidth = 1) +
        geom_vline(xintercept = c(r$start, r$end) / 1e6, linetype = "dotted", colour = "#B2182B",
                   linewidth = 0.8) +
        scale_x_continuous(limits = xlim, expand = c(0, 0), n.breaks = 5) +
        coord_cartesian(ylim = c(0, opt$cn_max)) +
        labs(x = sprintf("%s (Mb)", r$chrom),
             y = if (show_y_title) (if (is.null(medians)) "depth" else "copy number") else NULL,
             title = sprintf("%s  -  %s  (n = %d)", r$ID, lab, uniqueN(p$sample))) +
        th_depth + theme(legend.position =
            if (!is.null(hi) || (!is.null(cases) && nrow(cases) > 0)) "bottom" else "none")
}

rg <- fread(opt$regions)
miss <- setdiff(c("chrom", "start", "end", "ID"), names(rg))
if (length(miss)) stop("--regions needs a header line with chrom, start, end, ID; missing: ",
                       paste(miss, collapse = ", "))
sub <- sprintf(paste0("grey: one sample%s   black: cohort median   red dotted: region ends%s\n",
                      "gene track: exons as boxes on the transcript line   SD track: segmental duplications"),
               if (is.null(medians)) " (raw depth)" else " (depth / sample median x 2)",
               if (!is.null(rg$flank)) "   flank shaded (per region)"
               else if (opt$flank > 0) sprintf("   %.0f kb flank shaded", opt$flank / 1e3) else "")
panels <- list()
stats <- list()
heights <- NULL
n_rows <- 0
page_rows <- 0
pages <- 0
ncol <- length(mats)

open_device <- function(h) {
    dir.create(dirname(opt$out), showWarnings = FALSE, recursive = TRUE)
    if (capabilities("aqua")) quartz(type = "pdf", file = opt$out, width = opt$width * ncol, height = h) else
        cairo_pdf(filename = opt$out, width = opt$width * ncol, height = h, onefile = TRUE)
}

# One page of region rows drawn and dropped, so only a page's worth of data is ever held.
flush_page <- function() {
    print(wrap_plots(panels, ncol = ncol, heights = heights) +
          plot_annotation(title = opt$title, subtitle = sub,
                          theme = theme(plot.title = element_text(size = 24, family = font),
                                        plot.subtitle = element_text(size = 15, family = font))))
    panels <<- list()
    heights <<- NULL
    page_rows <<- 0
    pages <<- pages + 1
    gc()
}
for (i in seq_len(nrow(rg))) {
    r <- rg[i]
    fl <- if (is.null(rg$flank)) opt$flank else r$flank
    win <- c(r$start - fl, r$end + fl)
    wins <- list()
    for (j in seq_along(mats)) {
        d <- read_window(mats[j], r$chrom, win[1], win[2])
        if (is.null(d)) next
        if (!is.null(keep)) d <- d[sample %in% keep]
        if (nrow(d) == 0) next
        if (is.null(medians)) {
            d[, cn := depth]
        } else {
            m <- medians[[j]]
            if (!is.null(opt$min_depth)) {
                d <- d[sample %in% names(m)[m >= opt$min_depth]]
                if (nrow(d) == 0) next
            }
            d[, cn := depth / m[sample] * 2]
        }
        wins[[j]] <- d
    }
    if (!length(wins)) next
    got <- which(!vapply(wins, is.null, logical(1)))
    xlim <- range(unlist(lapply(wins[got], function(d) c(min(d$start), max(d$end))))) / 1e6
    if (fl > 0) xlim <- win / 1e6

    g <- if (is.null(opt$genes)) NULL else
        read_track(opt$genes, r$chrom, win[1], win[2],
                   c("chrom", "start", "end", "gene", "strand", "feature"))
    s <- read_bed(opt$sd, r$chrom, win[1], win[2])

    if (!is.null(opt$out_table)) {
        for (k in seq_along(got)) {
            j <- got[k]
            b <- wins[[j]][end > r$start & start < r$end]
            if (!nrow(b)) next
            stats[[length(stats) + 1]] <- b[, .(chrom = r$chrom, start = r$start, end = r$end, ID = r$ID,
                                                matrix = labs[j], n_bins = .N,
                                                median_cn = round(median(cn, na.rm = TRUE), 3),
                                                mean_cn = round(mean(cn, na.rm = TRUE), 3),
                                                sd_cn = round(sd(cn, na.rm = TRUE), 3)), by = sample]
        }
    }

    for (k in seq_along(got)) panels[[length(panels) + 1]] <- gene_panel(g, xlim, k == 1)
    for (k in seq_along(got)) panels[[length(panels) + 1]] <- sd_panel(s, xlim, k == 1)
    for (k in seq_along(got)) {
        j <- got[k]
        panels[[length(panels) + 1]] <- depth_panel(wins[[j]], r, labs[j], xlim, k == 1)
    }
    heights <- c(heights, 1.3, 0.35, 4)
    n_rows <- n_rows + 1
    page_rows <- page_rows + 1
    if (opt$rows_per_page > 0) {
        if (pages == 0) open_device(opt$row_height * opt$rows_per_page + 1.4)
        if (page_rows == opt$rows_per_page) flush_page()
    }
}
if (!n_rows) stop("no region had data in any matrix")

if (opt$rows_per_page > 0) {
    if (page_rows > 0) flush_page()
} else {
    open_device(opt$row_height * n_rows + 1.4)
    flush_page()
}
invisible(dev.off())
if (!is.null(opt$out_table)) {
    tb <- rbindlist(stats)
    setcolorder(tb, c("chrom", "start", "end", "ID", "matrix", "sample"))
    setorder(tb, chrom, start, matrix, sample)
    fwrite(tb, opt$out_table, sep = "\t")
    cat(nrow(tb), "rows ->", opt$out_table, "\n")
}
cat(n_rows, "regions x", ncol, "matrices on", pages, "page(s) ->", opt$out, "\n")
