library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(stringr)
library(grid)
library(cowplot)

# -------------------------------------------------------------------------
# 0. PRIMARY-SPLIT IMPORTANCE HELPER (deviance drop, no surrogates)
# -------------------------------------------------------------------------
primary_importance <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return(numeric(0))
  fr <- fit$frame
  if (!nrow(fr)) return(numeric(0))
  nodes <- as.integer(rownames(fr))
  dev   <- setNames(fr$dev, nodes)
  int   <- fr$var != "<leaf>"
  if (!any(int)) return(numeric(0))
  vars  <- as.character(fr$var[int])
  imp   <- vapply(nodes[int], function(n) {
    k <- as.character(c(2 * n, 2 * n + 1))
    if (all(k %in% names(dev))) dev[[as.character(n)]] - sum(dev[k]) else 0
  }, numeric(1))
  tapply(imp, vars, sum)
}

# -------------------------------------------------------------------------
# 1. DATA AGGREGATION
# -------------------------------------------------------------------------
locf_trees_clinonly4   <- readRDS("locf_trees_clinonly4.rds")
locf_trees_omics4      <- readRDS("locf_trees_omics4.rds")
locf_trees_clin_micro4 <- readRDS("locf_trees_clin_micro4.rds")
locf_trees_clin_omics4 <- readRDS("locf_trees_clin_omics4.rds")

slope_trees_clinonly4   <- readRDS("slope_trees_clinonly4.rds")
slope_trees_omics4      <- readRDS("slope_trees_omics4.rds")
slope_trees_clin_micro4 <- readRDS("slope_trees_clin_micro4.rds")
slope_trees_clin_omics4 <- readRDS("slope_trees_clin_omics4.rds")

lm_feature_selections <- readRDS("lm_feature_selections_mefandbsv.rds")

tree_sources <- list(
  LOCF_clin        = locf_trees_clinonly4,
  LOCF_omics       = locf_trees_omics4,
  LOCF_clinmicro4  = locf_trees_clin_micro4,
  LOCF_clinomics4  = locf_trees_clin_omics4,
  
  SLOPE_clin       = slope_trees_clinonly4,
  SLOPE_omics      = slope_trees_omics4,
  SLOPE_clinmicro4 = slope_trees_clin_micro4,
  SLOPE_clinomics4 = slope_trees_clin_omics4
)

LM_levels <- paste0("LM_", c(7, 14, 21, 28, 35, 42))

# CHANGED: pull names from primary_importance() instead of variable.importance
all_vars <- lapply(tree_sources, function(lst) {
  lapply(lst, function(fit) names(primary_importance(fit)))
})
all_vars <- unique(unlist(all_vars, use.names = FALSE))

imp_long <- lapply(names(tree_sources), function(src_name) {
  this_list <- tree_sources[[src_name]]
  lapply(names(this_list), function(lm_name) {
    fit <- this_list[[lm_name]]
    df0 <- data.frame(
      tree_set   = src_name,
      landmark   = lm_name,
      variable   = all_vars,
      importance = 0,
      stringsAsFactors = FALSE
    )
    vi <- primary_importance(fit)              # CHANGED
    if (length(vi)) {
      df0$importance[match(names(vi), df0$variable)] <- as.numeric(vi)
    }
    max_imp <- max(df0$importance, na.rm = TRUE)
    df0$imp_scaled <- if (is.finite(max_imp) && max_imp > 0) df0$importance / max_imp else 0
    df0
  })
}) %>%
  unlist(recursive = FALSE) %>%
  do.call(rbind, args = .)

# -------------------------------------------------------------------------
# 2. VARIABLE CLASSIFICATION
# -------------------------------------------------------------------------
clin_vars_ref <- unique(c(numericcov, categoricalcov))
clin_slope_ref <- paste0(clin_vars_ref, "_slope")

gene_ref <- make.names(rownames(transcriptome_matrix), unique = FALSE)

taxa_ref_bin <- unique(unlist(lapply(lm_feature_selections, function(f)
  make.names(f$taxa, unique = FALSE))))
taxa_ref_clr <- paste0(taxa_ref_bin, "_clr")

imp_long <- imp_long %>%
  mutate(
    mode      = ifelse(grepl("^LOCF", tree_set), "LOCF", "SLOPE"),
    var_base  = sub("_slope$", "", variable),
    var_base  = sub("_clr$",   "", var_base),
    type = case_when(
      variable %in% c(clin_vars_ref, clin_slope_ref)              ~ "Clinical",
      variable %in% c(taxa_ref_bin,  taxa_ref_clr)                ~ "Microbiome",
      var_base %in% taxa_ref_bin                                   ~ "Microbiome",
      variable %in% gene_ref | var_base %in% gene_ref             ~ "Transcriptome",
      grepl("_clr$", variable)                                     ~ "Microbiome",
      grepl("^[A-Z][A-Z0-9]{1,7}$", variable)                    ~ "Transcriptome",
      TRUE                                                          ~ "Clinical"
    )
  ) %>%
  dplyr::select(-var_base)

tree_set_types <- list(
  LOCF_clin        = "Clinical",
  LOCF_omics       = c("Microbiome", "Transcriptome"),
  LOCF_clinmicro4  = c("Clinical", "Microbiome"),
  LOCF_clinomics4  = c("Clinical", "Microbiome", "Transcriptome"),
  SLOPE_clin       = "Clinical",
  SLOPE_omics      = c("Microbiome", "Transcriptome"),
  SLOPE_clinmicro4 = c("Clinical", "Microbiome"),
  SLOPE_clinomics4 = c("Clinical", "Microbiome", "Transcriptome")
)

imp_long <- imp_long %>%
  mutate(
    available  = mapply(function(ts, ty) ty %in% tree_set_types[[ts]],
                        tree_set, type),
    imp_scaled = ifelse(available, imp_scaled, NA_real_)
  )

# -------------------------------------------------------------------------
# 3. TOP 10 PER TYPE SELECTION
# -------------------------------------------------------------------------
get_top10_per_type <- function(df) {
  df %>%
    group_by(variable, type) %>%
    summarise(avg_imp_scaled = max(imp_scaled, na.rm = TRUE), .groups = "drop") %>%
    arrange(type, desc(avg_imp_scaled)) %>%
    group_by(type) %>%
    slice_head(n = 10) %>%
    ungroup()
}

top10_locf  <- get_top10_per_type(imp_long %>% filter(mode == "LOCF"))
top10_slope <- get_top10_per_type(imp_long %>% filter(mode == "SLOPE"))

make_var_order <- function(top10_df) {
  top10_df %>%
    arrange(type, desc(avg_imp_scaled)) %>%
    mutate(variable = factor(variable, levels = rev(variable)))
}

var_order_locf  <- make_var_order(top10_locf)
var_order_slope <- make_var_order(top10_slope)

# -------------------------------------------------------------------------
# 4. PREPARE LABELS
# -------------------------------------------------------------------------
facet_labels <- c(
  "LOCF_clin"        = "Clinical",
  "LOCF_omics"       = "Omics",
  "LOCF_clinmicro4"  = "Clinical+Taxa",
  "LOCF_clinomics4"  = "Clinical+Omics",
  "SLOPE_clin"       = "Clinical",
  "SLOPE_omics"      = "Omics",
  "SLOPE_clinmicro4" = "Clinical+Taxa",
  "SLOPE_clinomics4" = "Clinical+Omics"
)

imp_long <- imp_long %>%
  mutate(
    landmark_label  = as.numeric(gsub("LM_", "", landmark)),
    landmark_factor = factor(landmark_label, levels = c(7, 14, 21, 28, 35, 42)),
    tree_set_label  = factor(tree_set,
                             levels = names(facet_labels),
                             labels = facet_labels)
  )

# -------------------------------------------------------------------------
# 5. PLOTTING FUNCTION
# -------------------------------------------------------------------------
type_colors <- c(
  "Clinical"      = "black",
  "Microbiome"    = "#D55E00",
  "Transcriptome" = "#0072B2"
)

create_heatmap_top10 <- function(data, var_order_df) {
  
  top_vars   <- as.character(var_order_df$variable)
  var_levels <- levels(var_order_df$variable)
  
  plot_df <- data %>%
    filter(variable %in% top_vars) %>%
    mutate(variable = factor(variable, levels = var_levels))
  
  axis_labels <- var_levels %>%
    gsub("[_.-]", " ", .) %>%
    gsub("\\b(\\w)", "\\U\\1", ., perl = TRUE) %>%
    gsub("(?i)o2\\b", "O2", ., perl = TRUE)
  
  axis_colors <- type_colors[
    var_order_df$type[match(var_levels, as.character(var_order_df$variable))]
  ]
  names(axis_colors) <- var_levels
  
  axis_faces <- ifelse(
    var_order_df$type[match(var_levels, as.character(var_order_df$variable))] == "Clinical",
    "plain", "italic"
  )
  
  type_order <- var_order_df %>%
    arrange(match(as.character(variable), var_levels)) %>%
    mutate(y_pos = as.integer(variable))
  
  type_boundaries <- type_order %>%
    group_by(type) %>%
    summarise(y_max = max(y_pos), .groups = "drop") %>%
    filter(y_max < max(type_order$y_pos)) %>%
    pull(y_max)
  
  p <- ggplot(plot_df, aes(x = landmark_factor, y = variable, fill = imp_scaled)) +
    geom_tile(color = "white", linewidth = 0.18) +
    geom_hline(
      yintercept = type_boundaries + 0.5,
      color = "grey40", linewidth = 0.7
    ) +
    geom_point(
      data = var_order_df %>%
        mutate(landmark_factor = factor(7, levels = levels(plot_df$landmark_factor))),
      aes(x = landmark_factor, y = variable, color = type),
      alpha = 0, size = 0,
      inherit.aes = FALSE
    ) +
    scale_color_manual(
      values = type_colors,
      name = "Feature Type",
      guide = guide_legend(override.aes = list(alpha = 1, size = 4, shape = 15))
    ) +
    scale_fill_distiller(
      palette = "YlGnBu",
      direction = 1,
      name = "Relative\nImportance",
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      na.value = "grey80"
    ) +
    scale_y_discrete(labels = axis_labels) +
    facet_wrap(~ tree_set_label, ncol = 4) +
    labs(
      x = "Landmark Time (days)",
      y = NULL
    ) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 16) +
    theme(
      panel.grid         = element_blank(),
      strip.background   = element_blank(),
      strip.text         = element_text(size = 18, face = "bold"),
      axis.line          = element_line(color = "black", linewidth = 0.6),
      axis.text.x        = element_text(color = "black", size = 15),
      axis.text.y        = element_text(size = 14, color = axis_colors, face = axis_faces),
      axis.title.x       = element_text(face = "bold", size = 18),
      legend.position    = "right",
      legend.title       = element_text(size = 15, face = "bold"),
      legend.text        = element_text(size = 13),
      legend.key.height  = unit(1.1, "cm"),
      legend.key.width   = unit(0.8, "cm"),
      plot.title         = element_text(face = "bold", size = 21, margin = margin(b = 10)),
      plot.margin        = margin(t = 10, r = 115, b = 10, l = 10)
    )
}

# -------------------------------------------------------------------------
# 6. GENERATE & COMBINE
# -------------------------------------------------------------------------
p_locf <- create_heatmap_top10(
  imp_long %>% filter(mode == "LOCF"),
  var_order_locf)

p_slope <- create_heatmap_top10(
  imp_long %>% filter(mode == "SLOPE"),
  var_order_slope
)

p_combined <- (p_locf / p_slope) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag        = element_text(size = 18, face = "bold"),
    legend.position = "right"
  )

# -------------------------------------------------------------------------
# 7. SAVE  (CHANGED filenames)
# -------------------------------------------------------------------------
ggsave(
  "Figure_VarImp_Top10perType_primarysplit.pdf",
  p_combined, width = 16, height = 18, device = cairo_pdf
)

ggsave(
  "Figure_VarImp_Top10perType_primarysplit.png",
  p_combined, width = 16, height = 18, dpi = 300, bg = "white"
)

print(p_combined)