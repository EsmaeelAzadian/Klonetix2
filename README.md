# Klonetix

Klonetix counts SPLINTR lineage barcodes in sequencing reads and turns them into clone
tables, quality control and plots, in R.

FASTQ files and a reference list go in. A table of clones by samples comes out, with a plain
QC report per sample and plots of clone sizes, sharing and diversity.

## Install

In R (4.1 or newer), after restarting R (RStudio: Session > Restart R):

```r
required_packages <- c("remotes", "BiocManager", "pkgbuild", "knitr", "rmarkdown")
new_packages <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)

pkgbuild::check_build_tools(debug = TRUE)   # Klonetix has C++ code; this offers to install a compiler if needed
remotes::install_github("EsmaeelAzadian/Klonetix2", repos = BiocManager::repositories(),
                        build_vignettes = TRUE, force = TRUE)
```

Then restart R again, and once:

```r
library(Klonetix)
install_starcode()   # the error correction program; downloaded and built once
```

## Get started

The guide runs the whole analysis on a public dataset (Fennell et al. 2022, GEO GSE161662),
one step per section, with every argument explained:

```r
vignette("getting-started", package = "Klonetix")
```

## In short

```r
library(Klonetix)
ref <- download_splintr_reference("reference")         # or your own FASTA/CSV, or NULL
sample_sheet_template("fastq", "sample_sheet.csv")     # fill it in, save as CSV
fastq_to_counts("fastq", "counts", spec = "SPLINTR")
se <- generate_count_matrix("counts", reference = ref)
se <- add_sample_sheet(se, "sample_sheet.csv")
qc_summary(se, file = "qc_report.txt")
se <- combine_PCR(filter_pcr_replicates(se))
export_results(se, "results")
```

## Problems

Run `problem_report()` right after the problem and email the file it writes, with the code you
ran and everything R printed. The guide's last section, "Reporting a problem", says how.
