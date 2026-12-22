# Turn the GSE161662 guide into the package vignette, with its results already in it.
#
# The guide counts 26 FASTQ files (1.6 GB) and needs Starcode, so it cannot run when the
# package is built. This script runs it once, here, and writes plain markdown plus the PNGs
# into vignettes/. Building that vignette later evaluates nothing and needs no data.
#
# Run from the package folder, in a fresh R process, with the folder that holds the guide's
# data (the FASTQ folder "GSE161662"):
#   Rscript tutorials/precompute_vignette.R /path/to/render/folder
# Rerun it whenever tutorials/getting_started_GSE161662.Rmd changes.

args <- commandArgs(trailingOnly = TRUE)
stopifnot("give the render folder as the first argument" = length(args) == 1, dir.exists(args[1]))
pkg <- normalizePath(".")
stopifnot("run from the package folder" = file.exists(file.path(pkg, "DESCRIPTION")))
src <- file.path(pkg, "tutorials", "getting_started_GSE161662.Rmd")
vig <- file.path(pkg, "vignettes")
out <- file.path(vig, "getting-started.Rmd")
figdir <- "getting-started-files"

unlink(file.path(vig, figdir), recursive = TRUE)
dir.create(file.path(vig, figdir), recursive = TRUE)
rdir <- normalizePath(args[1])

knitr::opts_knit$set(root.dir = rdir)             # chunks run in the data folder
knitr::opts_chunk$set(fig.path = file.path(vig, figdir, "fig-"), error = FALSE)
md <- knitr::knit(src, output = tempfile(fileext = ".md"), quiet = TRUE, envir = new.env())
txt <- readLines(md, encoding = "UTF-8")

# the design figure comes from tutorials/figures: copy it next to the vignette
design <- file.path(pkg, "tutorials", "figures", "GSE161662_design.png")
file.copy(design, file.path(vig, figdir, "GSE161662_design.png"), overwrite = TRUE)
txt <- gsub(design, file.path(figdir, "GSE161662_design.png"), txt, fixed = TRUE)
# 0.7.11: knitr writes "plot of chunk <name>" as the alt text of a figure, which pandoc shows
# as a caption under it; a figure with its own fig.cap keeps that caption
txt <- gsub("!\\[plot of chunk [^]]*\\]\\(", "![](", txt)
# every figure path relative to the vignette
txt <- gsub(paste0(vig, "/"), "", txt, fixed = TRUE)

# the guide's own header becomes a vignette header
ends <- which(txt == "---")[2]
header <- c("---",
            'title: "Getting started with Klonetix"',
            'subtitle: "Esmaeel Azadian, Naik lab, WEHI, December 2026"',
            "output: rmarkdown::html_vignette",
            "vignette: >",
            "  %\\VignetteIndexEntry{Getting started with Klonetix}",
            "  %\\VignetteEngine{knitr::rmarkdown}",
            "  %\\VignetteEncoding{UTF-8}",
            "---",
            "",
            "<!-- Made by tutorials/precompute_vignette.R from tutorials/getting_started_GSE161662.Rmd. Do not edit; edit the guide and rerun the script. -->")
txt <- c(header, txt[-seq_len(ends)])

# 0.7.7: the count object of section 5 ships in inst/extdata, so a reader can skip the download
# and the counting. Local paths in it (the folders it was counted in) are cut to the folder name.
se <- readRDS(file.path(rdir, "counts", "GSE161662_counts.rds"))
local_re <- "^(/vast/|/stornext/|/home/|/tmp/|/private/|/Users/)"
strip <- function(x) {
  if (is.character(x)) { hit <- !is.na(x) & grepl(local_re, x); x[hit] <- basename(x[hit]); return(x) }
  if (is.list(x) && !is.data.frame(x)) { a <- attributes(x); x <- lapply(x, strip); attributes(x) <- a; return(x) }
  if (is.data.frame(x)) { for (k in names(x)) if (is.character(x[[k]])) x[[k]] <- strip(x[[k]]); return(x) }
  if (methods::is(x, "DataFrame")) { for (k in names(x)) if (is.character(x[[k]])) x[[k]] <- strip(x[[k]]); return(x) }
  x
}
S4Vectors::metadata(se) <- strip(S4Vectors::metadata(se))
SummarizedExperiment::colData(se) <- strip(SummarizedExperiment::colData(se))
SummarizedExperiment::rowData(se) <- strip(SummarizedExperiment::rowData(se))
tf <- tempfile(); saveRDS(se, tf, compress = FALSE)
raw <- readBin(tf, "raw", file.size(tf)); unlink(tf)
for (pat in c("/vast/", "/stornext/", "/home/", "/tmp/"))
  if (length(grepRaw(pat, raw, fixed = TRUE))) stop("a local path (", pat, ") is still in the count object")
rds <- file.path(pkg, "inst", "extdata", "GSE161662_counts.rds")
saveRDS(se, rds, compress = "xz")
message("Wrote ", rds, sprintf(" (%.1f MB)", file.size(rds) / 1e6))

bad <- grep("/vast/|/stornext/|/home/|/tmp/", txt, value = TRUE)
if (length(bad)) stop("local paths left in the vignette:\n", paste(head(bad), collapse = "\n"))
writeLines(txt, out, useBytes = TRUE)
message("Wrote ", out, " and ", length(list.files(file.path(vig, figdir))), " figures in vignettes/", figdir)
