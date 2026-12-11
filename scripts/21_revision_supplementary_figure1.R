# =============================================================================
# 21_revision_supplementary_figure1.R
# Supplementary Figure 1 (Reviewer 3 comment 4: complete axes, uniform black text).
#   (a) Correlation plot of the two positive-control replicates of plate 1. The
#       plot image delivered by the sequencing provider is used unchanged (all
#       axis labels visible); the underlying table was not delivered, so the
#       panel cannot be redrawn from data.
#   (b) Number of positive peptides per sample in the COPD and HC groups, redrawn
#       from the enrichment-fold matrix (positive = EF > 1 in the provider's
#       matrix, i.e. NR > 15, EF > 2 and p < 0.05).
# Inputs : data/raw/positive_control_correlation_plate1.png (provider QC output)
#          data/derived/positive_peptides_per_sample.csv (script 11)
# Outputs: results_revision/figures/Supplementary_Figure_1.tif (300 dpi, RGB, LZW)
#          results_revision/figures/Supplementary_Figure_1.png (preview)
# =============================================================================
suppressMessages({library(ggplot2); library(png); library(grid); library(gridExtra); library(data.table)})
source(file.path("scripts", "00_revision_common.R"))
out_dir <- file.path(DIR_REV, "figures"); make_dir(out_dir)

pos <- fread(need_file(file.path(DIR_DERIVED, "positive_peptides_per_sample.csv")))
stopifnot(nrow(pos) == 100, all(table(pos$Group) == 50))
pos$Group <- factor(pos$Group, levels = c("COPD", "HC"))
p_w <- wilcox.test(Positive_peptides ~ Group, data = pos)$p.value
cat(sprintf("positive peptides per sample: COPD median %g, HC median %g, Wilcoxon p = %.2f\n",
            median(pos$Positive_peptides[pos$Group == "COPD"]), median(pos$Positive_peptides[pos$Group == "HC"]), p_w))

img <- readPNG(need_file(file.path(DIR_RAW, "positive_control_correlation_plate1.png")))
txt <- element_text(colour = "black", family = "sans")
pa <- ggplot() + annotation_custom(rasterGrob(img, interpolate = TRUE)) + coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  theme_void() + theme(plot.margin = margin(4, 8, 4, 4))
cols <- c(COPD = "#C0504D", HC = "#4F81BD")
ymax <- max(pos$Positive_peptides)
set.seed(42)
pb <- ggplot(pos, aes(Group, Positive_peptides, colour = Group)) +
  geom_boxplot(aes(fill = Group), width = 0.5, alpha = 0.25, outlier.shape = NA, linewidth = 0.4) +
  geom_jitter(width = 0.15, height = 0, size = 0.9, alpha = 0.7) +
  annotate("segment", x = 1, xend = 2, y = ymax * 1.06, yend = ymax * 1.06, linewidth = 0.4, colour = "black") +
  annotate("text", x = 1.5, y = ymax * 1.11, label = sprintf("Wilcoxon rank-sum test, p = %.2f", p_w), size = 2.8, colour = "black", family = "sans") +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_y_continuous(limits = c(0, ymax * 1.15), breaks = seq(0, 12000, 2000), expand = c(0, 0)) +
  labs(x = NULL, y = "Positive peptides per sample") +
  theme_classic(base_size = 9, base_family = "sans") +
  theme(legend.position = "none", axis.text = txt, axis.title = txt, axis.line = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4), plot.margin = margin(8, 8, 4, 8))
tag <- theme(plot.tag = element_text(colour = "black", family = "sans", size = 12), plot.tag.position = c(0.02, 0.98))
fig <- arrangeGrob(ggplotGrob(pa + labs(tag = "a.") + tag), ggplotGrob(pb + labs(tag = "b.") + tag), ncol = 2, widths = c(1, 1))
w_in <- 180 / 25.4; h_in <- 85 / 25.4
tiff(file.path(out_dir, "Supplementary_Figure_1.tif"), width = w_in, height = h_in, units = "in", res = 300, compression = "lzw", bg = "white"); grid.draw(fig); invisible(dev.off())
png(file.path(out_dir, "Supplementary_Figure_1.png"), width = w_in, height = h_in, units = "in", res = 300, bg = "white"); grid.draw(fig); invisible(dev.off())
cat("written:", file.path(out_dir, "Supplementary_Figure_1.tif"), "\n")
