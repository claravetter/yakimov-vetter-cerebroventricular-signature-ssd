# PATH DIAGRAMS OF THE STRUCTURAL EQUATION MODELS (Figure 3A, Figure S4) ------------------------------------------
# Description:  Draws the path diagrams of the primary model (M0) and of the four alternative models (M1 to M4) from
#               the tables saved by 08_sem_discovery.R. Coefficients are standardized; bold = p < 0.05.
#
# Input:        results of 08_sem_discovery.R: SEM_M0_parameters.csv, SEM_alternative_models_parameters.csv
# Output:       sem_discovery/figs/  SEM_M0_path_diagram.png / .svg              Figure 3A
#                                    SEM_alternative_models_path_diagrams.png    Figure S4 (one file per model is
#                                                                                also saved)
#
# Author:       Yakimov, Vladislav
# Created:      2025/10/22
# Revised:      2026/12/25

source("config/posthoc_settings.R")

library(dplyr)
library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

out_dir <- file.path(results_dir, "sem_discovery")
dir.create(file.path(out_dir, "figs"), showWarnings = FALSE, recursive = TRUE)

params_M0  <- read.csv(file.path(out_dir, "SEM_M0_parameters.csv"))
params_alt <- read.csv(file.path(out_dir, "SEM_alternative_models_parameters.csv"))

label_map <- c(
  LV1_prs_global = "Genetic Pattern",
  LV1_plexus     = "Cerebroventricular Pattern",
  LV1_mri        = "Cerebral Pattern",
  LV1_clinical   = "Clinical Pattern"
)

# Paths and residual covariance of M0 (bootstrap SEs)
path_tab <- params_M0 |>
  filter(op %in% c("~", "~~"), lhs != rhs)

fmt_p_html <- function(p) ifelse(p < 0.001, "p&lt;0.001", sprintf("p=%.3f", p))

# Draws one path diagram.
#   tab:     estimated parameters (columns lhs, op, rhs, est, p); significant paths (p < 0.05) are bold
#   omitted: paths of M0 that are absent from the model (columns lhs, op, rhs); drawn dotted and grey
draw_path_diagram <- function(tab, omitted = NULL, file_stem) {
  tab <- tab |>
    mutate(sig        = p < 0.05,
           label_html = ifelse(sig,
                               paste0("<b>", sprintf("%.2f", est), "</b> (", fmt_p_html(p), ")"),
                               paste0(sprintf("%.2f", est), " (", fmt_p_html(p), ")")),
           penwidth   = ifelse(sig, 3, 1.2),
           edgecolor  = ifelse(sig, "black", "gray40"))

  # Paths between the two neuroimaging patterns (M3) are drawn as reversed edges with dir=back, so that
  # the node order (cerebroventricular above cerebral) stays the same as in all other diagrams.
  imaging <- c("LV1_plexus", "LV1_mri")
  edges_dir <- tab |>
    filter(op == "~") |>
    transmute(text = ifelse(lhs %in% imaging & rhs %in% imaging,
      paste0(lhs, " -> ", rhs, " [dir=back, constraint=false, xlabel=<", label_html, "&nbsp;&nbsp;>, penwidth=",
             penwidth, ", color=\"", edgecolor, "\"];"),
      paste0(rhs, " -> ", lhs, " [label=<", label_html, ">, penwidth=", penwidth,
             ", color=\"", edgecolor, "\"];"))) |>
    pull(text)

  # xlabel places the label beside the dashed line
  edges_cov <- tab |>
    filter(op == "~~") |>
    transmute(text = paste0(lhs, " -> ", rhs,
                            " [dir=both, arrowhead=none, arrowtail=none, constraint=false, style=dashed,",
                            " xlabel=<", label_html, "&nbsp;&nbsp;>, penwidth=", penwidth, ", color=\"", edgecolor, "\"];")) |>
    pull(text)

  edges_omit <- character()
  if (!is.null(omitted) && nrow(omitted) > 0) {
    edges_omit <- omitted |>
      transmute(text = ifelse(op == "~",
        paste0(rhs, " -> ", lhs, " [label=<<i>omitted</i>>, style=dotted, penwidth=1.5,",
               " color=\"gray65\", fontcolor=\"gray45\"];"),
        paste0(lhs, " -> ", rhs, " [dir=both, arrowhead=none, arrowtail=none, constraint=false, style=dotted,",
               " xlabel=<<i>omitted</i>&nbsp;&nbsp;>, penwidth=1.5, color=\"gray65\", fontcolor=\"gray45\"];"))) |>
      pull(text)
  }

  graph_code <- paste0('
digraph {
  rankdir=LR;
  graph [pad=0.2, nodesep=0.4, ranksep=0.7];
  node [shape=box, style=filled, fillcolor=white, fontsize=18, fontname=Helvetica, color="#555555"];

  LV1_prs_global [label="', label_map[["LV1_prs_global"]], '"];
  LV1_plexus     [label="', label_map[["LV1_plexus"]],     '"];
  LV1_mri        [label="', label_map[["LV1_mri"]],        '"];
  LV1_clinical   [label="', label_map[["LV1_clinical"]],   '", shape=ellipse];

  {rank=same; LV1_prs_global};
  {rank=same; LV1_plexus; LV1_mri};
  {rank=same; LV1_clinical};

  ', paste(c(edges_dir, edges_cov, edges_omit), collapse = "\n  "), '

  LV1_prs_global -> LV1_plexus   [style=invis];
  LV1_prs_global -> LV1_mri      [style=invis];
  LV1_plexus     -> LV1_clinical [style=invis];
  LV1_mri        -> LV1_clinical [style=invis];
}')

  svg_txt <- export_svg(grViz(graph_code))
  writeLines(svg_txt, file.path(out_dir, "figs", paste0(file_stem, ".svg")))
  png_file <- file.path(out_dir, "figs", paste0(file_stem, ".png"))
  rsvg_png(charToRaw(svg_txt), png_file, width = 3000, height = 1800)
  invisible(png_file)
}

# Primary model M0 (bootstrap SEs)
draw_path_diagram(path_tab |> transmute(lhs, op, rhs, est = est_std, p = p_std),
                  file_stem = "SEM_M0_path_diagram")

# Alternative models M1-M4 (ML SEs). Paths of M0 that a model does not estimate are shown as "omitted".
# Parameters fixed to zero only to prevent lavaan defaults (M3: cerebroventricular ~~ clinical) are not drawn.
key <- function(d) ifelse(d$op == "~~", paste(pmin(d$lhs, d$rhs), "~~", pmax(d$lhs, d$rhs)),
                          paste(d$lhs, d$op, d$rhs))
m0_paths <- path_tab |> select(lhs, op, rhs)

alt_files <- sapply(c("M1", "M2", "M3", "M4"), function(k) {
  est_k  <- params_alt |> filter(model == k, !is.na(pvalue)) |>
    transmute(lhs, op, rhs, est = est.std, p = pvalue)
  omit_k <- m0_paths[!key(m0_paths) %in% key(est_k), ]
  # M3 replaces the cerebroventricular-cerebral covariance by a directed path; do not draw it as omitted
  if (any(est_k$op == "~" & est_k$lhs %in% c("LV1_plexus", "LV1_mri") & est_k$rhs %in% c("LV1_plexus", "LV1_mri"))) {
    omit_k <- omit_k[omit_k$op != "~~", ]
  }
  draw_path_diagram(est_k, omitted = omit_k, file_stem = paste0("SEM_", k, "_path_diagram"))
})

# Combined figure of M1-M4, one panel per model (Figure S4)
crop_rows <- 346:1458                      # removes empty margin above and below the diagram
panels <- lapply(names(alt_files), function(k) {
  img <- png::readPNG(alt_files[[k]])[crop_rows, , , drop = FALSE]
  gridExtra::arrangeGrob(grid::rasterGrob(img),
                         top = grid::textGrob(k, x = 0.02, hjust = 0,
                                              gp = grid::gpar(fontsize = 22, fontface = "bold")))
})
png(file.path(out_dir, "figs", "SEM_alternative_models_path_diagrams.png"),
    width = 3000, height = 4 * (length(crop_rows) + 130), res = 300, type = "cairo")   # cairo stores 300 dpi in the file
gridExtra::grid.arrange(grobs = panels, ncol = 1)
dev.off()
