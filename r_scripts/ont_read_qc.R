#!/usr/bin/env Rscript
# Standalone rendering from compact, sequence-free tables.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- args[[1L]]
read_table <- function(file) read.delim(file.path(root, file), check.names = FALSE,
                                      stringsAsFactors = FALSE, colClasses = c(sample = "character"))
summary_data <- read_table("summary.tsv")
bins <- read.delim(file.path(root, "plot_bins.tsv"))
grid <- read.delim(file.path(root, "thresholds.tsv"))
stopifnot(nrow(summary_data) == 1L, sum(bins$reads) == summary_data$reads,
          sum(bins$bases) == summary_data$bases, !anyDuplicated(grid[c("min_bp", "min_read_q")]))
sample_id <- summary_data$sample
ink <- "#16334B"
teal <- "#00796F"
blue <- "#255A86"
amber <- "#BC4A15"
number <- scales::label_comma(accuracy = 1)
style <- theme_minimal(base_size = 12) +
  theme(plot.title.position = "plot", plot.title = element_text(face = "bold", colour = ink, size = 14),
        plot.subtitle = element_text(colour = "#43596B", size = 11, margin = margin(b = 9)),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#E5EBEF", linewidth = .35),
        axis.text = element_text(colour = ink), axis.title = element_text(colour = ink),
        axis.title.x = element_text(margin = margin(t = 7)), axis.title.y = element_text(margin = margin(r = 7)),
        legend.position = "bottom", legend.title = element_text(size = 10),
        plot.margin = margin(8, 14, 8, 10), plot.background = element_rect(fill = "white", colour = NA))
theme_set(style)

save_pair <- function(p, stem, w, h) {
  ggsave(file.path(root, paste0(stem, ".png")), p, width = w, height = h, dpi = 180,
         device = "png", type = "cairo", bg = "white")
  ggsave(file.path(root, paste0(stem, ".pdf")), p, width = w, height = h,
         device = grDevices::cairo_pdf, bg = "white")
}
length_axis <- function() {
  scale_x_log10(breaks = scales::breaks_log(n = 5), labels = scales::label_comma(),
                limits = range(bins$length_min, bins$length_max), expand = expansion(mult = .01))
}
count_axis <- function() scale_y_continuous(labels = number, expand = expansion(mult = c(0, .05)))
by_length <- aggregate(reads ~ length_min + length_max, bins, sum)
by_q <- aggregate(reads ~ q_min, bins, sum)
q_limit <- max(by_q$q_min) + 0.5
length_plot <- ggplot(by_length) +
  geom_rect(aes(xmin = length_min, xmax = length_max, ymin = 0, ymax = reads), fill = teal) +
  geom_vline(xintercept = summary_data$n50_bp, colour = amber, linewidth = .85) +
  length_axis() + count_axis() +
  labs(title = "Read length", subtitle = paste("N50", number(summary_data$n50_bp), "bp"),
       x = "Length (bp, log scale)", y = "Reads per log bin")
quality_plot <- ggplot(by_q) +
  geom_rect(aes(xmin = q_min, xmax = q_min + .5, ymin = 0, ymax = reads), fill = blue) +
  geom_vline(xintercept = summary_data$median_read_q, colour = amber, linewidth = .85) +
  scale_x_continuous(limits = c(0, q_limit), expand = expansion(mult = .01)) + count_axis() +
  labs(title = "Read quality", subtitle = sprintf("Median Q%.2f", summary_data$median_read_q),
       x = "Mean read quality (Phred)", y = "Reads per 0.5 Q")
joint <- ggplot(subset(bins, reads > 0)) +
  geom_rect(aes(xmin = length_min, xmax = length_max, ymin = q_min, ymax = q_min + .5, fill = reads)) +
  length_axis() + scale_y_continuous(limits = c(0, q_limit)) +
  scale_fill_gradientn(colours = c("#A9DED9", "#35A793", "#126981", "#172D50"),
                       transform = "log10", labels = number,
                       limits = c(1, max(2, max(bins$reads))), name = "Reads per bin",
                       guide = guide_colourbar(barwidth = 11, barheight = .65)) +
  labs(title = "Length and quality", x = "Length (bp, log scale)", y = "Mean read quality (Phred)")
cuts <- c(0, 10, 15, 20)
curves <- do.call(rbind, lapply(cuts, function(min_q) {
  y <- aggregate(bases ~ length_min, bins[bins$q_min >= min_q, ], sum)
  y <- y[order(y$length_min), ]
  data.frame(bp = c(y$length_min, max(bins$length_max)), cutoff = min_q,
             pct = 100 * c(rev(cumsum(rev(as.numeric(y$bases)))), 0) / summary_data$bases)
}))
stopifnot(all(abs(curves$pct[curves$bp == min(curves$bp)] -
                    grid$yield_pct[match(cuts, grid$min_read_q)]) < .0001))
curves$cutoff <- factor(curves$cutoff, levels = cuts, labels = c("All", "Q10+", "Q15+", "Q20+"))
retention <- ggplot(curves, aes(bp, pct, colour = cutoff)) +
  geom_step(linewidth = .85) + length_axis() +
  scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 100), labels = scales::label_percent(scale = 1)) +
  scale_colour_manual(values = c(ink, teal, amber, "#865E9E"), name = NULL) +
  labs(title = "Yield retained by minimum length", x = "Minimum length (bp, log scale)", y = "Share of all bases")
overview <- (length_plot + quality_plot + joint + retention) +
  plot_layout(ncol = 2) +
  plot_annotation(title = sprintf("%s   /   Oxford Nanopore reads", sample_id),
                  subtitle = sprintf("%s reads   ·   %.2f Gb   ·   Orange lines mark N50 and median read quality",
                                     number(summary_data$reads), summary_data$bases / 1e9),
                  theme = theme(plot.title = element_text(size = 18, face = "bold", colour = ink),
                                plot.subtitle = element_text(size = 12, colour = "#43596B"),
                                plot.margin = margin(12, 16, 8, 12)))
save_pair(overview, "reads", 12.6, 8.7)

has_depth <- !is.na(summary_data$haploid_max_bp)
grid$value <- if (has_depth) grid$depth_min else grid$yield_pct
stopifnot(all(is.finite(grid$value)), all(grid$value >= 0))
grid$length <- factor(grid$min_bp, levels = rev(sort(unique(grid$min_bp))))
grid$quality <- factor(grid$min_read_q, levels = sort(unique(grid$min_read_q)))
grid$text <- ifelse(grid$value > 0 & grid$value < .05, "<0.1", sprintf("%.1f", grid$value))
grid$label_color <- ifelse(grid$value >= max(grid$value)*.52 & grid$value > 0, "white", ink)
subtitle <- if (has_depth) {
  sprintf("All qualifying bases divided by %s bp  ·  %s", number(summary_data$haploid_max_bp), summary_data$size_source)
} else {
  "Percentage of input bases remaining at each cutoff combination"
}
heatmap <- ggplot(grid, aes(quality, length)) +
  geom_tile(aes(fill = value), colour = "white", linewidth = .6) +
  geom_text(aes(label = text, colour = label_color), size = 3.85) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#F0F7F9", "#B4DFD9", "#409E96", "#087569", "#175775", "#112F4A"),
                       values = c(0, .25, .51, .52, .8, 1), limits = c(0, max(.0001, grid$value)), guide = "none") +
  scale_x_discrete(position = "top", labels = function(x) ifelse(x == "0", "Any", paste0("Q", x))) +
  scale_y_discrete(labels = function(x) ifelse(x == "0", "Any", paste(as.numeric(x)/1000, "kb"))) +
  labs(title = paste(sample_id, if (has_depth) " /  Estimated nominal depth (×)" else " /  Retained yield (%)"),
       subtitle = subtitle, x = "Minimum mean read quality", y = "Minimum read length",
       caption = "Both thresholds are inclusive. No ONT reads were filtered.") +
  theme(panel.grid = element_blank(), axis.text = element_text(face = "bold", colour = ink),
        plot.title = element_text(size = 16, face = "bold"), plot.caption = element_text(colour = "#43596B"),
        plot.margin = margin(15, 16, 12, 16))
save_pair(heatmap, "thresholds", 9.6, 6.7)

packages <- c("ggplot2", "scales", "patchwork")
if (file.exists(file.path(root, "sample_metrics.tsv"))) {
  points <- read.delim(file.path(root, "sample_metrics.tsv"))
  interactive_plot <- ggplot(points, aes(length_bp, read_q)) +
    geom_point(alpha = .35, size = 1.5, colour = teal) +
    scale_x_log10(labels = scales::label_comma()) +
    labs(title = sprintf("%s  /  %s uniformly sampled reads", sample_id, number(nrow(points))),
         x = "Read length (bp, log scale)", y = "Mean read quality (Phred)")
  widget <- plotly::ggplotly(interactive_plot, tooltip = c("x", "y"))
  standalone <- tempfile(fileext = ".html")
  htmlwidgets::saveWidget(widget, standalone, selfcontained = TRUE,
                          title = paste(sample_id, "ONT length and quality"))
  stopifnot(file.copy(standalone, file.path(root, "sample.html"), overwrite = TRUE))
  packages <- c(packages, "plotly", "htmlwidgets")
}
versions <- data.frame(tool = c("R", packages), version = c(as.character(getRversion()),
  vapply(packages, function(p) as.character(packageVersion(p)), character(1))))
write.table(versions, file.path(root, "plot_versions.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
