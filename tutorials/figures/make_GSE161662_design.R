# The experiment behind GSE161662 (Fennell et al. 2022, Nature 601:125, Fig. 2a), drawn
# for the getting-started guide. Run: Rscript make_GSE161662_design.R  (writes the PNG here)
library(ggplot2)
fams <- unique(systemfonts::system_fonts()$family)
FONT <- if ("Liberation Sans" %in% fams) "Liberation Sans" else if ("Nimbus Sans" %in% fams) "Nimbus Sans" else "sans"

box <- function(x, y, w, h, fill) annotate("rect", xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2,
                                          fill = fill, colour = "black", linewidth = 0.5)
txt <- function(x, y, s, size = 4.2, face = "plain") annotate("text", x = x, y = y, label = s, size = size,
                                                               fontface = face, family = FONT, lineheight = 0.95)
arr <- function(x1, y1, x2, y2) annotate("segment", x = x1, y = y1, xend = x2, yend = y2, linewidth = 0.7,
                                         arrow = grid::arrow(length = grid::unit(0.25, "cm"), type = "closed"))
mouse <- function(x, y, fill, lab) list(   # a mouse is a circle with its number
  annotate("point", x = x, y = y, shape = 21, size = 15, fill = fill, colour = "black", stroke = 0.6),
  txt(x, y, lab, size = 3.6, face = "bold"))

col_cells <- "#D6EAF8"; col_pt <- "#FDEBD0"; col_nsg <- "#E8DAEF"; col_seq <- "#EAEDED"
p <- ggplot() + coord_cartesian(xlim = c(0, 100), ylim = c(0, 62), expand = FALSE) + theme_void() +
  box(13, 50, 23, 15, col_cells) +
  txt(13, 54, "Leukaemia cells", face = "bold") +
  txt(13, 49.5, "barcoded with the", size = 3.8) +
  txt(13, 46, "SPLINTR GFP library", size = 3.8) +
  # baseline
  arr(13, 42.5, 13, 30) +
  box(13, 22, 23, 15, col_seq) +
  txt(13, 26.5, "Baseline", face = "bold") +
  txt(13, 22, "cells before", size = 3.8) + txt(13, 18.5, "transplant", size = 3.8) +
  # transplant
  txt(34, 58, "1 million cells", size = 3.8) + txt(34, 55, "per mouse", size = 3.8) +
  arr(25, 52, 45, 52) + arr(25, 48, 45, 28) +
  box(62, 52, 34, 15, col_pt) +
  txt(62, 57, "3 Ptprca mice (immune system intact)", size = 3.9, face = "bold") +
  mouse(52, 51, "white", "1") + mouse(62, 51, "white", "2") + mouse(72, 51, "white", "3") +
  box(62, 26, 34, 15, col_nsg) +
  txt(62, 31, "3 NSG mice (immune deficient)", size = 3.9, face = "bold") +
  mouse(52, 25, "white", "4") + mouse(62, 25, "white", "5") + mouse(72, 25, "white", "6") +
  # tissues
  arr(79, 52, 84, 52) + arr(79, 26, 84, 26) +
  txt(92, 55, "At disease:", size = 3.8, face = "bold") + txt(92, 51.5, "bone marrow", size = 3.8) + txt(92, 48.3, "and spleen", size = 3.8) +
  txt(92, 29, "At disease:", size = 3.8, face = "bold") + txt(92, 25.5, "bone marrow", size = 3.8) + txt(92, 22.3, "and spleen", size = 3.8) +
  # sequencing note
  box(53, 7, 92, 8, "white") +
  txt(53, 7, "Every sample (baseline, 6 bone marrows, 6 spleens) is sequenced twice from two PCRs: 13 samples, 26 sequencing runs",
      size = 3.7)
out <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "GSE161662_design.png")
if (!length(out) || !nzchar(out)) out <- "GSE161662_design.png"
ggsave(out, p, width = 10, height = 6.2, dpi = 150, bg = "white")
cat("Font:", FONT, "\nWrote", out, "\n")
