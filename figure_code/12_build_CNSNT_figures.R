#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggalluvial)
  library(colorspace)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(script_arg)) stop("Run this file with Rscript so the repository root can be inferred.")
this_script <- normalizePath(sub("^--file=", "", script_arg[[1L]]), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- normalizePath(file.path(dirname(this_script), ".."), winslash = "/", mustWork = TRUE)
SOURCE_ROOT <- file.path(OUTPUT_ROOT, "data", "aggregate_results")
CHOICE_ROOT <- file.path(OUTPUT_ROOT, "figures", "style_candidates")
FINAL_ROOT <- file.path(OUTPUT_ROOT, "figures", "final")
QA_ROOT <- file.path(OUTPUT_ROOT, "qa")

stopifnot(dir.exists(SOURCE_ROOT), dir.exists(OUTPUT_ROOT))
for (d in file.path(CHOICE_ROOT, paste0("Figure_", 1:3))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
dir.create(FINAL_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(QA_ROOT, recursive = TRUE, showWarnings = FALSE)

read_aggregate <- function(name) fread(file.path(SOURCE_ROOT, name), na.strings = c("", "NA"))

flow <- read_aggregate("dual_database_flow_counts.csv")
design_counts <- read_aggregate("faers_time_alignment_design_counts.csv")
jader_overall <- read_aggregate("jader_aria_reporting_patterns_overall_wilson.csv")
two_stage <- read_aggregate("faers_two_stage_standardized_probabilities.csv")
seizure <- read_aggregate("faers_seizure_reporting_associations.csv")
seizure_firth <- read_aggregate("faers_seizure_minimal_firth_models.csv")
status_exact <- read_aggregate("faers_status_epilepticus_exact_descriptive.csv")

stopifnot(
  sum(design_counts[design_id == "FULL_AVAILABLE", n]) == 1570L,
  sum(jader_overall$n) == 92L,
  nrow(two_stage) == 16L,
  all(two_stage$successful_replicates == 1000L)
)

drug_levels <- c("DONANEMAB", "LECANEMAB")
drug_labels <- c(DONANEMAB = "Donanemab", LECANEMAB = "Lecanemab")
drug_colors <- c(DONANEMAB = "#1E2451", LECANEMAB = "#D85E87")
design_levels <- c("ACCELERATED_APPROVAL", "TRADITIONAL_ACCESS", "COMMON_CALENDAR", "FULL_AVAILABLE")
design_labels <- c(
  ACCELERATED_APPROVAL = "First approval Q0–Q7",
  TRADITIONAL_ACCESS = "Traditional/access Q0–Q7",
  COMMON_CALENDAR = "Common calendar",
  FULL_AVAILABLE = "Full available"
)
endpoint_levels <- c(
  "TYPED_VS_UNSPECIFIED", "E_ONLY_AMONG_TYPED", "H_ONLY_AMONG_TYPED", "E_PLUS_H_AMONG_TYPED"
)
endpoint_labels <- c(
  TYPED_VS_UNSPECIFIED = "Typed vs unspecified",
  E_ONLY_AMONG_TYPED = "ARIA-E only | typed",
  H_ONLY_AMONG_TYPED = "ARIA-H only | typed",
  E_PLUS_H_AMONG_TYPED = "ARIA-E + ARIA-H | typed"
)

theme_pub <- function(base_size = 9.5) {
  theme_minimal(base_family = "Arial", base_size = base_size) +
    theme(
      text = element_text(family = "Arial", face = "bold", colour = "#1A1A1A"),
      axis.text = element_text(family = "Arial", face = "bold", colour = "#1A1A1A"),
      axis.title = element_text(family = "Arial", face = "bold", colour = "#1A1A1A"),
      legend.text = element_text(family = "Arial", face = "bold"),
      legend.title = element_text(family = "Arial", face = "bold"),
      strip.text = element_text(family = "Arial", face = "bold", colour = "#1A1A1A"),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      legend.position = "bottom",
      plot.margin = margin(7, 8, 7, 8)
    )
}

add_tags <- function(plot, levels = "A") {
  plot + plot_annotation(tag_levels = levels) &
    theme(plot.tag = element_text(family = "Arial", face = "bold", size = 18))
}

save_choice <- function(plot, figure_n, stem, width_mm = 183, height_mm = 125) {
  out_dir <- file.path(CHOICE_ROOT, paste0("Figure_", figure_n))
  out <- file.path(out_dir, stem)
  ggsave(paste0(out, ".pdf"), plot, device = grDevices::cairo_pdf,
         width = width_mm, height = height_mm, units = "mm", bg = "white")
  ggsave(paste0(out, ".png"), plot, device = ragg::agg_png,
         width = width_mm, height = height_mm, units = "mm", dpi = 500, background = "white")
  ggsave(paste0(out, ".svg"), plot, device = svglite::svglite,
         width = width_mm / 25.4, height = height_mm / 25.4, bg = "white")
}

save_final <- function(plot, stem, width_mm = 183, height_mm = 125) {
  out <- file.path(FINAL_ROOT, stem)
  ggsave(paste0(out, ".pdf"), plot, device = grDevices::cairo_pdf,
         width = width_mm, height = height_mm, units = "mm", bg = "white")
  ggsave(paste0(out, ".png"), plot, device = ragg::agg_png,
         width = width_mm, height = height_mm, units = "mm", dpi = 600, background = "white")
  ggsave(paste0(out, ".svg"), plot, device = svglite::svglite,
         width = width_mm / 25.4, height = height_mm / 25.4, bg = "white")
  ggsave(paste0(out, ".tiff"), plot, device = ragg::agg_tiff,
         width = width_mm, height = height_mm, units = "mm", dpi = 600,
         compression = "lzw", background = "white")
}

quarter_levels <- paste0(rep(2023:2026, each = 4), "Q", rep(1:4, 4))
quarter_levels <- quarter_levels[quarter_levels >= "2023Q1" & quarter_levels <= "2026Q2"]
quarter_index <- setNames(seq_along(quarter_levels), quarter_levels)

windows <- data.table(
  row = c(
    "First approval — Lecanemab", "First approval — Donanemab",
    "Traditional/access — Lecanemab", "Traditional/access — Donanemab",
    "Common calendar", "Full available — Lecanemab", "Full available — Donanemab"
  ),
  start = c("2023Q1", "2024Q3", "2023Q3", "2024Q3", "2024Q3", "2023Q1", "2024Q3"),
  end = c("2024Q4", "2026Q2", "2025Q2", "2026Q2", "2026Q2", "2026Q2", "2026Q2"),
  group = c("LECANEMAB", "DONANEMAB", "LECANEMAB", "DONANEMAB", "COMMON", "LECANEMAB", "DONANEMAB")
)
windows[, `:=`(
  x = unname(quarter_index[start]),
  xend = unname(quarter_index[end]),
  row = factor(row, levels = rev(row))
)]
window_colors <- c(DONANEMAB = drug_colors[["DONANEMAB"]], LECANEMAB = drug_colors[["LECANEMAB"]], COMMON = "#B48EC8")

# =============================================================================
# FIGURE 1 — Study architecture and time designs
# =============================================================================

# Figure 1A: alluvial flow plus Gantt-style time windows.
flow_a <- copy(flow)
flow_a[, `:=`(
  database = factor(database, levels = c("FAERS/AEMS", "JADER")),
  target_group = factor(target_group, levels = drug_levels, labels = unname(drug_labels[drug_levels])),
  aria_status = factor(aria_status, levels = c("Other reports", "Strict ARIA"))
)]
p1a_flow <- ggplot(
  flow_a,
  aes(y = n, axis1 = database, axis2 = target_group, axis3 = aria_status)
) +
  geom_alluvium(aes(fill = target_group), width = 0.18, alpha = 0.68, knot.pos = 0.45) +
  geom_stratum(width = 0.19, fill = "white", colour = "#333333", linewidth = 0.6) +
  geom_text(
    stat = "stratum",
    aes(label = paste0(
      dplyr::recode(
        after_stat(stratum),
        "FAERS/AEMS" = "FAERS", "JADER" = "JADER",
        "Donanemab" = "Donanemab", "Lecanemab" = "Lecanemab",
        "Other reports" = "Other", "Strict ARIA" = "Strict ARIA"
      ),
      "\n", comma(after_stat(count))
    )),
    family = "Arial", fontface = "bold", size = 2.45, lineheight = 0.92
  ) +
  scale_x_discrete(limits = c("Database", "Product", "Report set"), expand = c(0.14, 0.12)) +
  scale_fill_manual(values = setNames(drug_colors, unname(drug_labels[drug_levels])), guide = "none") +
  labs(x = NULL, y = "Number of target-drug reports") +
  theme_pub(8.7) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())

p1a_time <- ggplot(windows, aes(y = row, colour = group)) +
  geom_segment(aes(x = x, xend = xend, yend = row), linewidth = 5.2, lineend = "round") +
  geom_point(aes(x = x), size = 2.7) +
  geom_point(aes(x = xend), size = 2.7) +
  scale_colour_manual(values = window_colors, guide = "none") +
  scale_x_continuous(
    breaks = seq_along(quarter_levels), labels = quarter_levels,
    limits = c(0.8, length(quarter_levels) + 0.2)
  ) +
  labs(x = "Calendar quarter", y = NULL) +
  theme_pub(8.5) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_line(colour = "#E6E6E6", linewidth = 0.35)
  )

fig1_a <- add_tags(p1a_flow + p1a_time + plot_layout(widths = c(1.05, 1.35)))
save_choice(fig1_a, 1, "Figure_1A_alluvial_flow_and_time_windows", 183, 112)

# Figure 1B: nested-count ladders plus approval-anchor timeline.
target_counts <- flow[, .(target_reports = sum(n)), by = .(database, target_group)]
strict_counts <- flow[aria_status == "Strict ARIA", .(strict_aria = sum(n)), by = .(database, target_group)]
typed_counts <- rbindlist(list(
  design_counts[design_id == "FULL_AVAILABLE" & aria_phenotype4 != "UNSPECIFIED",
                .(typed_reports = sum(n)), by = target_group][, database := "FAERS/AEMS"],
  jader_overall[aria_phenotype4 != "UNSPECIFIED",
                .(typed_reports = sum(n)), by = target_group][, database := "JADER"]
))
count_stage <- Reduce(function(x, y) merge(x, y, by = c("database", "target_group")),
                      list(target_counts, strict_counts, typed_counts))
count_long <- melt(
  count_stage,
  id.vars = c("database", "target_group"),
  measure.vars = c("target_reports", "strict_aria", "typed_reports"),
  variable.name = "stage", value.name = "n"
)
count_long[, `:=`(
  database = factor(database, levels = c("FAERS/AEMS", "JADER")),
  target_group = factor(target_group, levels = rev(drug_levels), labels = rev(unname(drug_labels[drug_levels]))),
  stage = factor(stage, levels = c("target_reports", "strict_aria", "typed_reports"),
                 labels = c("All target-drug reports", "Strict ARIA", "E/H-typed ARIA"))
)]
count_long[, label_vjust := fifelse(
  stage == "E/H-typed ARIA", 1.55,
  fifelse(stage == "Strict ARIA", -1.15, -1.15)
)]
count_lines <- count_long[, .(xmin = min(n), xmax = max(n)), by = .(database, target_group)]
p1b_counts <- ggplot() +
  geom_segment(
    data = count_lines,
    aes(x = xmin, xend = xmax, y = target_group, yend = target_group),
    colour = "#BDBDBD", linewidth = 1.3
  ) +
  geom_point(
    data = count_long,
    aes(x = n, y = target_group, colour = target_group, shape = stage),
    size = 3.3, stroke = 0.9
  ) +
  geom_text(
    data = count_long,
    aes(x = n, y = target_group, label = comma(n), vjust = label_vjust),
    family = "Arial", fontface = "bold", size = 2.35, check_overlap = FALSE
  ) +
  facet_grid(database ~ .) +
  scale_x_log10(labels = comma, breaks = c(40, 100, 300, 1000, 3000)) +
  scale_colour_manual(values = setNames(drug_colors, unname(drug_labels[drug_levels])), guide = "none") +
  scale_shape_manual(values = c(16, 21, 24)) +
  labs(x = "Number of reports (log scale)", y = NULL, shape = NULL) +
  theme_pub(8.5) +
  theme(panel.grid.major.x = element_line(colour = "#E6E6E6", linewidth = 0.35))

anchors <- data.table(
  target_group = c("LECANEMAB", "LECANEMAB", "DONANEMAB"),
  quarter = c("2023Q1", "2023Q3", "2024Q3"),
  anchor = c("First approval", "Traditional/access", "First approval")
)
anchors[, x := unname(quarter_index[quarter])]
product_span <- data.table(
  target_group = factor(c("LECANEMAB", "DONANEMAB"), levels = rev(drug_levels), labels = rev(unname(drug_labels[drug_levels]))),
  x = c(unname(quarter_index["2023Q1"]), unname(quarter_index["2024Q3"])),
  xend = unname(quarter_index["2026Q2"])
)
anchors[, target_display := factor(target_group, levels = rev(drug_levels), labels = rev(unname(drug_labels[drug_levels])))]
p1b_anchor <- ggplot() +
  annotate("rect", xmin = quarter_index[["2024Q3"]] - 0.45, xmax = quarter_index[["2026Q2"]] + 0.45,
           ymin = -Inf, ymax = Inf, fill = "#B48EC8", alpha = 0.08) +
  geom_segment(
    data = product_span,
    aes(x = x, xend = xend, y = target_group, yend = target_group, colour = target_group),
    linewidth = 2.0
  ) +
  geom_point(
    data = anchors,
    aes(x = x, y = target_display, colour = target_display, shape = anchor),
    size = 4.0, stroke = 1.0
  ) +
  scale_colour_manual(values = setNames(drug_colors, unname(drug_labels[drug_levels])), guide = "none") +
  scale_shape_manual(values = c("First approval" = 21, "Traditional/access" = 24), guide = "none") +
  scale_x_continuous(breaks = seq_along(quarter_levels), labels = quarter_levels,
                     limits = c(0.8, length(quarter_levels) + 0.2)) +
  labs(x = "Calendar quarter", y = NULL,
       caption = "Circle: first approval.\nTriangle: traditional/access anchor.") +
  theme_pub(8.5) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major.x = element_line(colour = "#E6E6E6"),
    plot.caption = element_text(family = "Arial", face = "bold", hjust = 0, size = 7.7)
  )

fig1_b <- add_tags(p1b_counts + p1b_anchor + plot_layout(widths = c(1.08, 1.25)))
save_choice(fig1_b, 1, "Figure_1B_nested_count_ladders_and_approval_anchors", 183, 118)

# Figure 1C: count matrix plus ordered quarter-coverage matrix.
count_matrix <- copy(count_long)
count_matrix[, row := factor(
  paste(database, target_group, sep = " — "),
  levels = rev(c(
    "FAERS/AEMS — Donanemab", "FAERS/AEMS — Lecanemab",
    "JADER — Donanemab", "JADER — Lecanemab"
  ))
)]
count_matrix[, log_n := log10(n)]
p1c_counts <- ggplot(count_matrix, aes(x = stage, y = row, fill = log_n)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = comma(n)), family = "Arial", fontface = "bold", size = 3.0) +
  scale_fill_gradient(low = "#D2E7F5", high = "#5B9DD5", labels = function(x) comma(round(10^x)),
                      name = "Report count") +
  labs(x = NULL, y = NULL) +
  theme_pub(8.5) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1))

coverage <- rbindlist(lapply(seq_len(nrow(windows)), function(i) {
  w <- windows[i]
  data.table(
    row = as.character(w$row), quarter = quarter_levels,
    included = as.integer(seq_along(quarter_levels) >= w$x & seq_along(quarter_levels) <= w$xend),
    group = w$group
  )
}))
coverage[, `:=`(
  row = factor(row, levels = levels(windows$row)),
  quarter = factor(quarter, levels = quarter_levels)
)]
p1c_coverage <- ggplot(coverage, aes(x = quarter, y = row, fill = interaction(included, group))) +
  geom_tile(colour = "white", linewidth = 0.7) +
  scale_fill_manual(
    values = c(
      "0.DONANEMAB" = "#F2F2F2", "0.LECANEMAB" = "#F2F2F2", "0.COMMON" = "#F2F2F2",
      "1.DONANEMAB" = drug_colors[["DONANEMAB"]], "1.LECANEMAB" = drug_colors[["LECANEMAB"]],
      "1.COMMON" = "#B48EC8"
    ), guide = "none"
  ) +
  labs(x = "Calendar quarter", y = NULL) +
  theme_pub(8.2) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))

fig1_c <- add_tags(p1c_counts + p1c_coverage + plot_layout(widths = c(0.92, 1.48)))
save_choice(fig1_c, 1, "Figure_1C_count_and_quarter_coverage_matrices", 183, 118)

# =============================================================================
# FIGURE 2 — Primary time-aligned reporting-pattern estimands
# =============================================================================

plot_two_stage <- copy(two_stage)
plot_two_stage[, `:=`(
  design = factor(design_id, levels = rev(design_levels), labels = rev(unname(design_labels[design_levels]))),
  endpoint_factor = factor(endpoint, levels = endpoint_levels, labels = unname(endpoint_labels[endpoint_levels])),
  difference_pp = 100 * probability_difference_lecanemab_minus_donanemab,
  low_pp = 100 * difference_conf_low,
  high_pp = 100 * difference_conf_high
)]

endpoint_colors <- c(
  TYPED_VS_UNSPECIFIED = "#61AFE0", E_ONLY_AMONG_TYPED = "#5B9DD5",
  H_ONLY_AMONG_TYPED = "#B48EC8", E_PLUS_H_AMONG_TYPED = "#E299B3"
)

make_difference_panel <- function(endpoint_code, show_y = TRUE) {
  d <- plot_two_stage[endpoint == endpoint_code]
  ggplot(d, aes(x = difference_pp, y = design)) +
    geom_vline(xintercept = 0, colour = "#4D4D4D", linewidth = 0.55, linetype = 2) +
    geom_errorbarh(aes(xmin = low_pp, xmax = high_pp), height = 0.18, linewidth = 0.7, colour = "#333333") +
    geom_point(shape = 21, size = 3.2, stroke = 0.65, colour = "#222222", fill = endpoint_colors[[endpoint_code]]) +
    scale_x_continuous(labels = label_number(suffix = " pp", accuracy = 1)) +
    labs(x = "Standardized report-probability difference\n(lecanemab − donanemab)", y = NULL,
         title = endpoint_labels[[endpoint_code]]) +
    theme_pub(8.7) +
    theme(
      plot.title = element_text(family = "Arial", face = "bold", hjust = 0.5, size = 10),
      axis.text.y = if (show_y) element_text() else element_blank(),
      panel.grid.major.x = element_line(colour = "#E6E6E6")
    )
}

fig2_a <- add_tags(
  (make_difference_panel(endpoint_levels[1], TRUE) + make_difference_panel(endpoint_levels[2], FALSE)) /
    (make_difference_panel(endpoint_levels[3], TRUE) + make_difference_panel(endpoint_levels[4], FALSE))
)
save_choice(fig2_a, 2, "Figure_2A_difference_forest", 183, 132)

abs_prob <- rbindlist(list(
  two_stage[, .(design_id, endpoint, target_group = "DONANEMAB", probability = DONANEMAB,
                conf_low = donanemab_conf_low, conf_high = donanemab_conf_high)],
  two_stage[, .(design_id, endpoint, target_group = "LECANEMAB", probability = LECANEMAB,
                conf_low = lecanemab_conf_low, conf_high = lecanemab_conf_high)]
))
abs_prob[, `:=`(
  design = factor(design_id, levels = rev(design_levels), labels = rev(unname(design_labels[design_levels]))),
  target_group = factor(target_group, levels = drug_levels)
)]

make_absolute_panel <- function(endpoint_code, show_y = TRUE, show_legend = FALSE) {
  d <- abs_prob[endpoint == endpoint_code]
  lines <- dcast(d, design_id + design ~ target_group, value.var = "probability")
  ggplot() +
    geom_segment(data = lines, aes(x = DONANEMAB, xend = LECANEMAB, y = design, yend = design),
                 linewidth = 1.0, colour = "#BDBDBD") +
    geom_errorbarh(data = d, aes(xmin = conf_low, xmax = conf_high, y = design, colour = target_group),
                   height = 0.14, linewidth = 0.65, position = position_dodge(width = 0.22)) +
    geom_point(data = d, aes(x = probability, y = design, colour = target_group, shape = target_group),
               size = 3.1, stroke = 0.8, position = position_dodge(width = 0.22)) +
    scale_colour_manual(values = drug_colors, labels = drug_labels) +
    scale_shape_manual(values = c(DONANEMAB = 16, LECANEMAB = 17), labels = drug_labels) +
    scale_x_continuous(labels = label_percent(accuracy = 1)) +
    labs(x = "Standardized report probability", y = NULL, colour = NULL, shape = NULL,
         title = endpoint_labels[[endpoint_code]]) +
    theme_pub(8.7) +
    theme(
      plot.title = element_text(family = "Arial", face = "bold", hjust = 0.5, size = 10),
      axis.text.y = if (show_y) element_text() else element_blank(),
      legend.position = if (show_legend) "bottom" else "none",
      panel.grid.major.x = element_line(colour = "#E6E6E6")
    )
}

fig2_b <- add_tags(
  (make_absolute_panel(endpoint_levels[1], TRUE) + make_absolute_panel(endpoint_levels[2], FALSE)) /
    (make_absolute_panel(endpoint_levels[3], TRUE, TRUE) + make_absolute_panel(endpoint_levels[4], FALSE, TRUE))
) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_choice(fig2_b, 2, "Figure_2B_absolute_probability_dumbbells", 183, 137)

format_signed <- function(x) ifelse(abs(x) < 0.05, "0.0", sprintf("%+.1f", x))
matrix_d <- copy(plot_two_stage)
matrix_d[, endpoint_matrix := factor(
  endpoint,
  levels = endpoint_levels,
  labels = c("Typed vs\nunspecified", "ARIA-E only\nwithin typed", "ARIA-H only\nwithin typed", "ARIA-E + ARIA-H\nwithin typed")
)]
matrix_d[, cell_label := paste0(
  format_signed(difference_pp), " pp\n[", format_signed(low_pp), ", ", format_signed(high_pp), "]"
)]
matrix_d[, label_colour := ifelse(abs(difference_pp) >= 7.5, "white", "#1A1A1A")]
colour_limit <- ceiling(max(abs(matrix_d$difference_pp)) / 2) * 2
p2c <- ggplot(matrix_d, aes(x = endpoint_matrix, y = design, fill = difference_pp)) +
  geom_tile(colour = "white", linewidth = 1.4, width = 0.98, height = 0.96) +
  geom_text(aes(label = cell_label, colour = label_colour), family = "Arial", fontface = "bold",
            size = 3.15, lineheight = 0.96) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low = "#5B9DD5", mid = "#FFFFFF", high = "#D85E87", midpoint = 0,
    limits = c(-colour_limit, colour_limit), oob = squish,
    breaks = pretty_breaks(n = 5), labels = label_number(suffix = " pp", accuracy = 1),
    name = "Lecanemab − donanemab"
  ) +
  guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5,
                                barwidth = grid::unit(92, "mm"), barheight = grid::unit(4, "mm"))) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, caption = "Cell labels: difference in percentage points [95% bootstrap CI].") +
  theme_pub(9.0) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 9.0, lineheight = 0.95),
    plot.caption = element_text(family = "Arial", face = "bold", hjust = 0, size = 8.3)
  )
save_choice(p2c, 2, "Figure_2C_time_design_difference_matrix", 183, 108)

# =============================================================================
# FIGURE 3 — Seizure/status co-reporting context
# =============================================================================

restriction_codes <- c("FULL", "US_ONLY", "HCP_ONLY", "PER_ONLY", "EXP_ONLY")
restriction_labels <- c(
  FULL = "Full", US_ONLY = "US", HCP_ONLY = "HCP",
  PER_ONLY = "Periodic", EXP_ONLY = "Expedited"
)
seizure_restrict <- seizure[
  analysis_population == "ADJUDICATED_UNIQUE_REPORTS" & analysis %in% restriction_codes
]
stopifnot(nrow(seizure_restrict) == 5L)
seizure_restrict[, restriction := factor(
  analysis, levels = rev(restriction_codes), labels = rev(unname(restriction_labels[restriction_codes]))
)]
status_time <- status_exact[analysis %in% design_levels]
stopifnot(nrow(status_time) == 4L)
status_time[, design := factor(
  analysis, levels = rev(design_levels), labels = rev(unname(design_labels[design_levels]))
)]

make_pair_long <- function(d, row_var, row_name) {
  out <- rbindlist(list(
    d[, .(
      row = get(row_var), target_group = "DONANEMAB", events = donanemab_events, total = donanemab_total,
      percent = donanemab_percent, low = donanemab_wilson_low, high = donanemab_wilson_high
    )],
    d[, .(
      row = get(row_var), target_group = "LECANEMAB", events = lecanemab_events, total = lecanemab_total,
      percent = lecanemab_percent, low = lecanemab_wilson_low, high = lecanemab_wilson_high
    )]
  ))
  setnames(out, "row", row_name)
  out[, target_group := factor(target_group, levels = drug_levels)]
  out
}

seizure_abs <- make_pair_long(seizure_restrict, "restriction", "restriction")
status_abs <- make_pair_long(status_time, "design", "design")

p3a_seizure <- ggplot(seizure_abs, aes(x = percent, y = restriction, colour = target_group, shape = target_group)) +
  geom_errorbarh(aes(xmin = low, xmax = high), height = 0.14, linewidth = 0.75,
                 position = position_dodge(width = 0.24)) +
  geom_point(size = 3.4, position = position_dodge(width = 0.24)) +
  scale_colour_manual(values = drug_colors, labels = drug_labels) +
  scale_shape_manual(values = c(DONANEMAB = 16, LECANEMAB = 17), labels = drug_labels) +
  scale_x_continuous(labels = label_number(suffix = "%", accuracy = 1), expand = expansion(mult = c(0.02, 0.13))) +
  labs(x = "Reports with seizure/status co-report, %\n(Wilson 95% CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_pub(8.8) +
  theme(panel.grid.major.x = element_line(colour = "#E6E6E6"))

p3a_status <- ggplot(status_abs, aes(x = percent, y = design, colour = target_group, shape = target_group)) +
  geom_errorbarh(aes(xmin = low, xmax = high), height = 0.14, linewidth = 0.75,
                 position = position_dodge(width = 0.24)) +
  geom_point(size = 3.4, position = position_dodge(width = 0.24)) +
  scale_colour_manual(values = drug_colors, labels = drug_labels) +
  scale_shape_manual(values = c(DONANEMAB = 16, LECANEMAB = 17), labels = drug_labels) +
  scale_x_continuous(labels = label_number(suffix = "%", accuracy = 1), expand = expansion(mult = c(0.02, 0.10))) +
  labs(x = "Reports with status epilepticus co-report, %\n(Wilson 95% CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_pub(8.8) +
  theme(panel.grid.major.x = element_line(colour = "#E6E6E6"))

fig3_a <- add_tags(p3a_seizure + p3a_status + plot_layout(guides = "collect")) & theme(legend.position = "bottom")
save_choice(fig3_a, 3, "Figure_3A_absolute_coreport_proportions", 183, 116)

# Figure 3B: Firth report-OR forest plus sparse status absolute proportions.
firth_restrict <- seizure_firth[
  model == "PRODUCT_ONLY_FIRTH" & analysis_population == "ADJUDICATED_UNIQUE_REPORTS" &
    analysis %in% restriction_codes
]
stopifnot(nrow(firth_restrict) == 5L)
firth_restrict[, restriction := factor(
  analysis, levels = rev(restriction_codes), labels = rev(unname(restriction_labels[restriction_codes]))
)]
event_labels <- seizure_restrict[, .(
  analysis,
  event_text = paste0("DON ", donanemab_events, "/", donanemab_total,
                      "\nLEC ", lecanemab_events, "/", lecanemab_total)
)]
firth_restrict <- merge(firth_restrict, event_labels, by = "analysis", all.x = TRUE)

p3b_forest <- ggplot(firth_restrict, aes(x = profile_penalized_report_odds_ratio, y = restriction)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.55, colour = "#4D4D4D") +
  geom_errorbarh(aes(xmin = profile_conf_low, xmax = profile_conf_high), height = 0.18,
                 linewidth = 0.75, colour = "#333333") +
  geom_point(shape = 21, size = 3.5, stroke = 0.7, fill = "#61AFE0", colour = "#222222") +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 25), limits = c(0.35, 30), labels = label_number(accuracy = 0.1)) +
  labs(x = "Firth report odds ratio (lecanemab vs donanemab)\n(profile 95% CI)", y = NULL) +
  theme_pub(8.7) +
  theme(panel.grid.major.x = element_line(colour = "#E6E6E6"))

p3b_counts <- ggplot(firth_restrict, aes(x = 0, y = restriction, label = event_text)) +
  geom_text(hjust = 0, family = "Arial", fontface = "bold", size = 2.45, lineheight = 0.96) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = NULL, title = "Event support") +
  theme_void(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial", face = "bold", colour = "#1A1A1A"),
    plot.title = element_text(family = "Arial", face = "bold", hjust = 0, size = 9.2),
    plot.margin = margin(7, 2, 35, 2)
  )

p3b_status <- p3a_status +
  theme(legend.position = "none") +
  labs(x = "Status epilepticus co-report, %\n(descriptive; Wilson 95% CI)")

fig3_b <- add_tags(p3b_forest + p3b_counts + p3b_status + plot_layout(widths = c(1.00, 0.70, 1.03)))
save_choice(fig3_b, 3, "Figure_3B_firth_report_OR_forest_and_sparse_status", 183, 116)

# Figure 3C: event/denominator matrices.
seizure_abs[, tile_label := sprintf("%d/%d\n%.1f%%", events, total, percent)]
status_abs[, tile_label := sprintf("%d/%d\n%.1f%%", events, total, percent)]

p3c_seizure <- ggplot(seizure_abs, aes(x = target_group, y = restriction, fill = percent)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = tile_label), family = "Arial", fontface = "bold", size = 3.0) +
  scale_x_discrete(labels = drug_labels) +
  scale_fill_gradient(low = "#D2E7F5", high = "#5B9DD5", name = "Co-report, %") +
  labs(x = NULL, y = NULL) +
  theme_pub(8.8) +
  theme(panel.grid = element_blank(), legend.position = "bottom")

p3c_status <- ggplot(status_abs, aes(x = target_group, y = design, fill = percent)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = tile_label), family = "Arial", fontface = "bold", size = 3.0) +
  scale_x_discrete(labels = drug_labels) +
  scale_fill_gradient(low = "#F8BDCA", high = "#D85E87", name = "Co-report, %") +
  labs(x = NULL, y = NULL) +
  theme_pub(8.8) +
  theme(panel.grid = element_blank(), legend.position = "bottom")

fig3_c <- add_tags(p3c_seizure + p3c_status + plot_layout(widths = c(0.9, 1.1)))
save_choice(fig3_c, 3, "Figure_3C_event_denominator_matrices", 183, 112)

# Selected CNSNT main-figure set: flow, matrix, and absolute point-interval display.
save_final(fig1_a, "Figure_1_report_cohorts_and_time_alignment", 183, 112)
save_final(p2c, "Figure_2_time_design_difference_matrix", 183, 108)
save_final(fig3_a, "Figure_3_seizure_status_coreporting", 183, 116)

reference_palette <- data.table(
  role = c("Donanemab", "Lecanemab", "ARIA-E", "ARIA-H", "ARIA-E plus ARIA-H",
           "Common calendar", "Pale blue", "Neutral gray"),
  hex = c("#1E2451", "#D85E87", "#5B9DD5", "#B48EC8", "#E299B3",
          "#B48EC8", "#AED2F7", "#A0A3AA"),
  reference_image = c("Image 2", "Image 1", "Image 1", "Image 2", "Image 2",
                      "Image 2", "Image 2", "Image 1")
)
fwrite(reference_palette, file.path(QA_ROOT, "CNSNT_reference_palette.csv"))

palette_qa <- reference_palette[, .(role, original = hex)]
palette_qa[, grayscale := desaturate(original)]
palette_qa[, protanopia := protan(original)]
palette_qa[, deuteranopia := deutan(original)]
palette_qa[, tritanopia := tritan(original)]
fwrite(palette_qa, file.path(QA_ROOT, "CNSNT_palette_accessibility_check.csv"))

swatch_long <- melt(palette_qa, id.vars = "role", variable.name = "simulation", value.name = "colour")
swatch_long[, simulation := factor(
  simulation,
  levels = c("original", "grayscale", "protanopia", "deuteranopia", "tritanopia")
)]
p_palette <- ggplot(swatch_long, aes(x = simulation, y = role, fill = colour)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = colour), family = "Arial", fontface = "bold", size = 2.7) +
  scale_fill_identity() +
  labs(x = NULL, y = NULL) +
  theme_pub(8.3) +
  theme(panel.grid = element_blank(), legend.position = "none",
        axis.text.x = element_text(angle = 28, hjust = 1))
ggsave(file.path(QA_ROOT, "CNSNT_palette_accessibility_swatch.png"), p_palette, device = ragg::agg_png,
       width = 183, height = 95, units = "mm", dpi = 300, background = "white")

message("Wrote all Figure 1–3 style candidates to: ", CHOICE_ROOT)
message("Wrote selected CNSNT figures to: ", FINAL_ROOT)
