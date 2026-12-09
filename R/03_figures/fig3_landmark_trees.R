# --- Load tree RDS files ---
locf_trees_clinonly4   <- readRDS("locf_trees_clinonly4.rds")
locf_trees_omics4      <- readRDS("locf_trees_omics4.rds")
locf_trees_clin_omics4 <- readRDS("locf_trees_clin_omics4.rds")

slope_trees_clinonly4   <- readRDS("slope_trees_clinonly4.rds")
slope_trees_omics4      <- readRDS("slope_trees_omics4.rds")
slope_trees_clin_omics4 <- readRDS("slope_trees_clin_omics4.rds")

library(rpart)
library(rpart.plot)
library(magick)
library(ggalluvial)

# --- Pretty variable-name helpers ---
cap_first <- function(s) {
  ifelse(is.na(s) | s == "", s,
         paste0(toupper(substr(s, 1, 1)), substr(s, 2, nchar(s))))
}
pretty_varname <- function(x) {
  if (is.na(x) || x == "" || x == "<leaf>") return(x)
  m <- regexec("^([A-Za-z]+)[._]sp[._].*$", x)
  r <- regmatches(x, m)
  if (length(r[[1]]) > 1) {
    genus <- r[[1]][2]
    return(paste0(genus, "\nsp."))
  }
  x <- gsub("_", " ", x)
  parts <- strsplit(x, " ", fixed = TRUE)[[1]]
  if (tolower(parts[1]) == "num") parts[1] <- "Number"
  parts[1] <- paste0(toupper(substr(parts[1], 1, 1)), substr(parts[1], 2, nchar(parts[1])))
  out <- paste(parts, collapse = " ")
  out <- sub(" slope$", "\nslope", out)
  out <- gsub("(?i)fio2", "FiO2", out, perl = TRUE)
  out
}
pretty_rpart_vars <- function(fit) {
  if (is.null(fit)) return(fit)
  fit2 <- fit
  if (!is.null(fit2$frame) && "var" %in% names(fit2$frame))
    fit2$frame$var <- vapply(fit2$frame$var, pretty_varname, character(1))
  if (!is.null(fit2$splits) && !is.null(rownames(fit2$splits)))
    rownames(fit2$splits) <- vapply(rownames(fit2$splits), pretty_varname, character(1))
  if (!is.null(fit2$csplit) && !is.null(dimnames(fit2$csplit)) &&
      length(dimnames(fit2$csplit)) >= 1)
    dimnames(fit2$csplit)[[1]] <- vapply(dimnames(fit2$csplit)[[1]], pretty_varname, character(1))
  fit2
}

# --- Main plot function ---
plot_lm_pub <- function(landmark_nm) {
  fits_locf <- list(
    clin  = locf_trees_clinonly4[[landmark_nm]],
    omic  = locf_trees_omics4[[landmark_nm]],
    combo = locf_trees_clin_omics4[[landmark_nm]]
  )
  fits_slope <- list(
    clin  = slope_trees_clinonly4[[landmark_nm]],
    omic  = slope_trees_omics4[[landmark_nm]],
    combo = slope_trees_clin_omics4[[landmark_nm]]
  )
  
  # italic: "none" (clinical), "all" (omics), "non_root" (combo: italicize all but root split)
  draw_tree <- function(fit, cex = 1.4, italic = c("none", "all", "non_root")) {
    italic <- match.arg(italic)
    if (is.null(fit)) {
      plot.new(); text(0.5, 0.5, "Missing", cex = 1.4); return()
    }
    fit <- pretty_rpart_vars(fit)
    if (nrow(fit$frame) == 1) {
      rpart.plot(fit, main = "", cex = cex, box.palette = "BuRd")
      text(x = 1, y = 1.1, "No Splits", col = "red", cex = 1.1, pos = 1)
      return()
    }
    sf <- switch(italic,
                 none     = 2,
                 all      = 4,                                  # bold italic
                 non_root = {
                   n_split <- sum(fit$frame$var != "<leaf>")    # internal nodes, frame order
                   v <- rep(4L, n_split); v[1] <- 2L; v          # root (row 1) stays bold, rest italic
                 })
    rpart.plot(fit,
               type = 2, extra = 1, under = TRUE, fallen.leaves = TRUE,
               roundint = FALSE, main = "", cex = cex, tweak = 1.0,
               branch.lwd = 3, shadow.col = "gray90", box.palette = "BuRd",
               split.font = sf,
               digits = 3, varlen = 0, faclen = 0, compress = FALSE, space = 0.7)
  }
  
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  
  par(mfrow = c(2, 3),
      mar   = c(0.5, 0.5, 0.5, 0.5),
      oma   = c(0, 2.5, 2.5, 14))
  
  draw_tree(fits_locf$clin)
  draw_tree(fits_locf$omic,  italic = "all")
  draw_tree(fits_locf$combo, italic = "non_root")
  draw_tree(fits_slope$clin)
  draw_tree(fits_slope$omic, italic = "all")
  draw_tree(fits_slope$combo, italic = "non_root")
  
  mtext("LOCF",  side = 2, outer = TRUE, at = 0.75, font = 2, cex = 1.2, line = 0.5)
  mtext("SLOPE", side = 2, outer = TRUE, at = 0.25, font = 2, cex = 1.2, line = 0.5)
  
  cols   <- c("Clinical", "Omics", "Clinical+Omics (Parallel)")
  at_pts <- seq(1/6, 5/6, length.out = 3)
  mtext(cols, side = 3, outer = TRUE, at = at_pts, font = 2, cex = 1.1, line = 0.2)
}

# --- Save individual PNGs ---
png("lm21_LOCF_SLOPE.png", width = 3200, height = 2200, res = 300)
plot_lm_pub("LM_21")
dev.off()

png("lm35_LOCF_SLOPE.png", width = 3200, height = 2200, res = 300)
plot_lm_pub("LM_35")
dev.off()

# --- Stack with magick ---
img_a <- image_read("lm21_LOCF_SLOPE.png")
img_b <- image_read("lm35_LOCF_SLOPE.png")

labeled_a <- image_annotate(img_a, "a", size = 80, gravity = "NorthWest",
                            color = "black", location = "+10+10")
labeled_b <- image_annotate(img_b, "b", size = 80, gravity = "NorthWest",
                            color = "black", location = "+10+10")

stacked <- image_append(c(labeled_a, labeled_b), stack = TRUE)

# --- Legend ---
info    <- image_info(stacked)
total_h <- info$height
total_w <- info$width

legend_file <- tempfile(fileext = ".png")
png(legend_file, width = 900, height = 600, res = 150)
par(mar = c(3, 2.5, 3, 2.5))
plot.new()

n <- 100
cols <- colorRampPalette(c("#4393C3", "#D1E5F0", "#FDDBC7", "#D6604D"))(n)
for (i in seq_len(n)) {
  rect(0.1, (i-1)/n, 0.18, i/n, col = cols[i], border = NA)
}
rect(0.1, 0, 0.18, 1, border = "grey40", lwd = 1)

text(0.14, 1.18, "Relative\nhazard", font = 2, cex = 1.6, xpd = TRUE)
text(0.22, 0.97, "Higher hazard", adj = 0, cex = 1.6, xpd = TRUE)
text(0.22, 0.03, "Lower hazard",  adj = 0, cex = 1.6, xpd = TRUE)
dev.off()

leg_img  <- image_read(legend_file)
leg_info <- image_info(leg_img)
x_offset <- total_w - leg_info$width + 350
y_offset <- (total_h - leg_info$height) %/% 2

stacked <- image_composite(stacked, leg_img,
                           offset = paste0("+", x_offset, "+", y_offset))
image_write(stacked, "lm21_lm35_stacked.png")