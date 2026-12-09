# ---- helper: extract tree structure as readable string ---------------------

clin_base <- unique(c(numericcov, categoricalcov))
clin_set  <- c(clin_base, paste0(clin_base, "_slope"))   # _slope for SLOPE-mode trees

extract_split_string <- function(fit) {
  if (is.null(fit) || is.null(fit$frame)) return("")
  fr        <- fit$frame
  fr$node   <- as.integer(rownames(fr))
  internals <- fr[fr$var != "<leaf>", ]
  if (nrow(internals) == 0) return("")
  
  wrap <- function(v) ifelse(v %in% clin_set, v, paste0("*", v, "*"))
  
  parts <- vapply(seq_len(nrow(internals)), function(i) {
    nd       <- internals$node[i]
    var      <- internals$var[i]
    children <- unique(fr$var[fr$node %in% c(nd * 2, nd * 2 + 1)])
    children <- children[!is.na(children) & children != "<leaf>"]
    if (length(children) == 0) {
      if (nd == 1L) wrap(var) else NA_character_
    } else if (length(children) == 1) {
      paste0(wrap(var), " \u2192 ", wrap(children))
    } else {
      paste0(wrap(var), " \u2192 {", paste(wrap(children), collapse = ", "), "}")
    }
  }, character(1))
  
  parts <- parts[!is.na(parts)]
  paste(parts, collapse = ", ")
}

# ---- summary functions -----------------------------------------------------

summarise_clinonly <- function(lst, mode_label, tree_label = "clinonly") {
  if (!length(lst)) return(NULL)
  do.call(rbind, lapply(names(lst), function(nm) {
    fit <- lst[[nm]]
    if (is.null(fit) || is.null(fit$frame) || is.null(fit$where) || is.null(fit$y))
      return(NULL)
    grp    <- factor(fit$where)
    time   <- fit$y[, 1]
    status <- fit$y[, 2]
    data.frame(
      landmark          = nm,
      mode              = mode_label,
      tree              = tree_label,
      n_splits          = min(3L, sum(fit$frame$var != "<leaf>")),
      n_leaves          = min(4L, sum(fit$frame$var == "<leaf>")),
      split_vars        = extract_split_string(fit),
      logrank           = logrank_chisq(time, status, grp),
      deviance          = leaf_deviance(fit),
      xerror            = grab_xerror(fit),
      var_explained     = grab_var_explained(fit),
      leaf_event_spread = leaf_event_spread(fit),
      stringsAsFactors  = FALSE
    )
  }))
}

summarise_staged <- function(lst, mode_label) {
  if (!length(lst)) return(NULL)
  do.call(rbind, lapply(names(lst), function(nm) {
    obj <- lst[[nm]]
    fit <- if (!is.null(obj$combined) && !is.null(obj$combined$frame)) obj$combined else obj$clin
    if (is.null(fit) || is.null(fit$frame) || is.null(fit$where) || is.null(fit$y))
      return(NULL)
    grp    <- factor(fit$where)
    time   <- fit$y[, 1]
    status <- fit$y[, 2]
    counts <- count_splits_leaves_staged(obj)
    data.frame(
      landmark          = nm,
      mode              = mode_label,
      tree              = "clin+omics",
      n_splits          = counts$n_splits,
      n_leaves          = counts$n_leaves,
      split_vars        = extract_split_string(fit),
      logrank           = logrank_chisq(time, status, grp),
      deviance          = leaf_deviance(fit),
      xerror            = grab_xerror(fit),
      var_explained     = grab_var_explained(fit),
      leaf_event_spread = leaf_event_spread(fit),
      stringsAsFactors  = FALSE
    )
  }))
}

# ---- assemble split_summary ------------------------------------------------

split_summary <- do.call(rbind, list(
  summarise_staged(locf_trees_clin_omics,     "LOCF"),
  summarise_clinonly(locf_trees_clin_omics4,  "LOCF", "clin+omics4"),
  summarise_clinonly(locf_trees_clinonly,     "LOCF", "clinonly"),
  summarise_clinonly(locf_trees_clinonly4,    "LOCF", "clinonly4"),
  summarise_clinonly(locf_trees_omics4,       "LOCF", "omicsonly4"),
  summarise_clinonly(locf_trees_clin_micro4,  "LOCF", "clin+micro4"),
  summarise_staged(slope_trees_clin_omics,    "SLOPE"),
  summarise_clinonly(slope_trees_clin_omics4, "SLOPE", "clin+omics4"),
  summarise_clinonly(slope_trees_clinonly,    "SLOPE", "clinonly"),
  summarise_clinonly(slope_trees_clinonly4,   "SLOPE", "clinonly4"),
  summarise_clinonly(slope_trees_omics4,      "SLOPE", "omicsonly4"),
  summarise_clinonly(slope_trees_clin_micro4, "SLOPE", "clin+micro4")
))

write.csv(
  transform(split_summary, split_vars = gsub("\\*", "", split_vars)),
  "split_summary.csv", row.names = FALSE
)
# ---- table -----------------------------------------------------------------

library(dplyr)
library(tidyr)
library(gt)

tree_labels <- c(
  "clinonly4"   = "Clinical only",
  "omicsonly4"  = "Omics only",
  "clin+micro4" = "Clinical + Microbial",
  "clin+omics"  = "Clinical + Omics (staged)",
  "clin+omics4" = "Clinical + Omics (parallel)"
)

clean_var_names <- function(x) {
  x %>%
    gsub("[_.-]", " ", .) %>%
    gsub("\\b(\\w)", "\\U\\1", ., perl = TRUE) %>%
    gsub("(?i)o2\\b", "O2", ., perl = TRUE)
}

wide <- split_summary |>
  filter(tree != "clinonly") |>
  mutate(
    tree     = factor(tree, levels = names(tree_labels), labels = tree_labels),
    mode     = factor(mode, levels = c("LOCF", "SLOPE")),
    landmark = as.integer(sub("LM_", "", landmark)),
    split_vars = clean_var_names(split_vars)
  ) |>
  arrange(tree, mode, landmark) |>
  select(tree, mode, landmark, split_vars) |>
  pivot_wider(names_from = landmark, values_from = split_vars, names_sort = TRUE) |>
  rename(Model = tree, Mode = mode)

lm_cols <- setdiff(names(wide), c("Model", "Mode"))

gt_table <- wide |>
  gt(groupname_col = "Model") |>
  fmt_markdown(columns = all_of(lm_cols)) |>
  cols_label(Mode = "") |>
  tab_spanner(
    label   = "Landmark (days)",
    columns = all_of(lm_cols)
  ) |>
  cols_align(align = "left", columns = everything()) |>
  cols_width(Mode ~ px(65)) |>
  cols_width(all_of(lm_cols) ~ px(190)) |>
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) |>
  tab_footnote(
    footnote = "→ denotes sequential splits (parent → child); { } denotes parallel splits from the same parent node.",
    locations = cells_column_spanners()
  ) |>
  tab_options(
    table.font.size                   = px(13),
    column_labels.font.weight         = "bold",
    row_group.font.weight             = "bold",
    row_group.background.color        = "#f0f0f0",
    data_row.padding                  = px(5),
    table.width                       = pct(100),
    table.border.top.style            = "solid",
    table.border.top.width            = px(2),
    table.border.top.color            = "black",
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(2),
    table.border.bottom.color         = "black",
    column_labels.border.bottom.style = "solid",
    column_labels.border.bottom.width = px(1),
    column_labels.border.bottom.color = "black",
    row_group.border.top.style        = "solid",
    row_group.border.top.width        = px(1),
    row_group.border.top.color        = "#aaaaaa"
  )

gtsave(gt_table, "split_summary_table.png", vwidth = 1600, vheight = 900)