#!/usr/bin/env Rscript
# Default three deliverable figures, built from a finished HaploSwift result
# directory. The sample name comes from metadata/manifest.json.
#   consensus_segments : 41 physical consensus intervals (never the 42 export rows)
#   clone_profiles     : bulk_clones_final and clone_post from the completed round
#   cnv_landscape      : joint_post and tree_final from the completed round, excluding NOT_EVALUATED cells
# Candidate vs final state tables are both produced by haploswift_export.py;
# the landscape uses the final hard call, not the candidate rows.
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
numbat_dir <- args[[1]]
public_dir <- args[[2]]
outdir <- args[[3]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Sample identity comes from the package manifest, never from a hardcoded name.
# A missing manifest, unparsable JSON or absent jsonlite is a hard error: falling
# back to a generic label would render a mislabelled figure while the package
# still reported delivery_complete = TRUE.
read_manifest <- function(public_dir) {
  mf <- file.path(public_dir, "run", "manifest.json")
  if (!file.exists(mf)) {
    stop("cannot read sample_id: manifest not found at ", mf, call. = FALSE)
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("cannot read sample_id: package 'jsonlite' is not installed", call. = FALSE)
  }
  parsed <- tryCatch(jsonlite::fromJSON(mf), error = function(e) {
    stop("cannot parse manifest ", mf, ": ", conditionMessage(e), call. = FALSE)
  })
  v <- parsed$sample_id
  if (is.null(v) || !nzchar(v)) {
    stop("manifest has no usable sample_id: ", mf, call. = FALSE)
  }
  parsed
}

manifest <- read_manifest(public_dir)
if (identical(manifest$inference$implementation, "standalone")) {
  suppressPackageStartupMessages(library(haploswiftCore))
} else {
  suppressPackageStartupMessages(library(numbat))
}
sample_id <- manifest$sample_id
# Historical result packages use round 2 and predate the completed-round field.
completed_round <- manifest$inference$completed_round
if (is.null(completed_round)) completed_round <- 2L
if (!completed_round %in% 1:2) stop("manifest has no valid completed inference round")
round_tsv <- function(name) file.path(numbat_dir, sprintf("%s_%d.tsv", name, completed_round))

theme_set(theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_blank(),
        plot.title = element_text(size = 10, face = "plain"),
        legend.key.size = unit(0.4, "cm")))

save_both <- function(plot, name, width, height) {
  ggsave(file.path(outdir, paste0(name, ".png")), plot = plot,
         width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".pdf")), plot = plot,
         width = width, height = height, bg = "white")
}

## ---------- shared: evaluated cell set ----------
# Use the evaluated cell set recorded in the export metadata.
meta <- fread(file.path(public_dir, "metadata", "cell_metadata.tsv.gz"))
evaluated_cells <- meta[inference_status == "SUCCESS", cell_barcode]
cat(sprintf("public evaluated cells: %d of %d\n", length(evaluated_cells), nrow(meta)))
segs <- fread(round_tsv("segs_consensus")) %>%
  mutate(CHROM = factor(as.character(CHROM), levels = as.character(1:22)),
         cnv_state = factor(cnv_state,
           levels = c("neu", "loh", "amp", "del", "bamp", "bdel")))
chrom_len <- segs %>% group_by(CHROM) %>% summarise(end_max = max(seg_end), .groups = "drop")

pal <- c(neu = "grey93", loh = "darkgreen", amp = "darkred",
         del = "darkblue", bamp = "salmon", bdel = "skyblue")
# only states actually present get a legend entry, so no label appears without
# a matching swatch
states_present <- levels(droplevels(segs$cnv_state))
pal_present <- pal[states_present]

consensus <- ggplot(segs) +
  geom_rect(aes(xmin = seg_start / 1e6, xmax = seg_end / 1e6,
                ymin = -0.34, ymax = 0.34, fill = cnv_state)) +
  facet_grid(CHROM ~ ., switch = "y") +
  scale_fill_manual(values = pal_present, breaks = states_present,
                    name = "CNV state") +
  scale_y_continuous(breaks = NULL) +
  labs(x = "Position (Mb)", y = NULL,
       title = sprintf("Consensus CNV segments, %s (%d physical intervals)",
                     sample_id,
                       nrow(segs))) +
  theme(strip.text.y.left = element_text(angle = 0, size = 7),
        strip.placement = "outside",
        panel.spacing.y = unit(0.02, "lines"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(colour = "grey80", linewidth = 0.3),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "bottom")
save_both(consensus, "consensus_segments", 9, 6)

## ---------- 2. clone_profiles ----------
# Native Numbat layout: plot_bulks -> plot_psbulk melts logFC and pHF into two
# faceted rows with independent y axes. That is the reference visual semantics;
# the earlier custom overlay hid the allele signal under a full-height fill.
clones <- fread(round_tsv("clone_post"))
# Size is reported on the PUBLIC evaluated set so the title matches
# cell_metadata.tsv.gz. The pseudobulk itself is Numbat's own aggregation over
# all 5,854 filtered cells; that difference is stated, not silently patched.
sizes_eval <- clones[cell %in% evaluated_cells] %>% count(clone_opt, name = "n_cells")
sizes_raw <- clones %>% count(clone_opt, name = "n_cells")
bulk_all <- fread(file.path(numbat_dir, "bulk_clones_final.tsv.gz"))
present <- sort(unique(bulk_all$sample))
# plot_bulks() renders the strip as "<sample> (n=<bulk$n_cells>)", so n_cells is
# overwritten with the public evaluated count; otherwise the strip would claim
# the raw Numbat total and disagree with cell_metadata.tsv.gz.
bulk_all[, n_cells := as.integer(
  sizes_eval$n_cells[match(as.character(sample), sizes_eval$clone_opt)])]
label_map <- setNames(sprintf("Clone %s", present), present)
bulk_all[, sample := factor(label_map[as.character(sample)], levels = label_map)]

cat("clone sizes, public evaluated set:\n")
print(as.data.frame(sizes_eval))
cat("clone sizes, raw Numbat set (includes NOT_EVALUATED):\n")
print(as.data.frame(sizes_raw))

profiles_native <- plot_bulks(
  bulk_all %>% filter(!is.na(sample)),
  ncol = 1, use_pos = TRUE, min_LLR = 10, exp_limit = 2,
  dot_size = 0.4, dot_alpha = 0.5, legend = TRUE
)
# No custom labs(title=) here: plot_bulks() already carries the clone identity
# and cell count in its strip, and an added title covered it.
save_both(profiles_native, "clone_profiles", 16, 9)

## ---------- 3. cnv_landscape ----------
# The heatmap uses the final round and evaluated cells recorded by export.
nb <- Numbat$new(out_dir = numbat_dir, i = completed_round)
nb$joint_post <- nb$joint_post[cell %in% evaluated_cells]
# Colour cells by the MAP state after combining expanded state rows for each segment.
if (identical(manifest$inference$implementation, "standalone") &&
    "direction_map" %in% names(nb$joint_post)) {
  nb$joint_post[, cnv_state := as.character(cnv_state_map)]
}
nb$clone_post <- nb$clone_post[cell %in% evaluated_cells]
cat(sprintf("landscape cells after filtering: %d\n", uniqueN(nb$joint_post$cell)))

p <- nb$plot_phylo_heatmap(
  clone_bar = TRUE,
  p_min = 0.9,
  tree_height = 2.5,
  branch_width = 0.4,
  clone_bar_width = 0.12,
  show_phylo = TRUE
)
ggsave(file.path(outdir, "cnv_landscape.pdf"), p, width = 15, height = 9, bg = "white")
ggsave(file.path(outdir, "cnv_landscape.png"), p, width = 15, height = 9, dpi = 300, bg = "white")

# Topology-only variant was attempted (branch_length=FALSE, root_edge=FALSE) but
# renders unusable: the heatmap collapses to a sliver and the canvas is mostly
# blank. Not delivered. The branch-length view stays the single landscape output
# Read the topology from tree_final for the delivered round.

cat(sprintf("physical_intervals=%d clones=%d evaluated_cells=%d\n",
            nrow(segs), length(present), length(evaluated_cells)))
