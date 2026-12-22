# Klonetix 0.7.17

* The licence is now "All rights reserved" (it was MIT): the code may be installed and run for Synergy Grant analyses, but not copied, changed or reused without permission.
* The guide no longer has the paragraph "Two words used throughout".
* The guide: code in the "For your own data" box can be copied into R (straight quotes); `export_results()` is described as it is; barcodes not on the reference list are said to be kept when found in more than one FASTQ file; the heat map note says it shows at most the 5,000 largest clones.
* `upsetplot_barcode_overlap()` works on a sparse count matrix, and uses at most the 5,000 largest clones and 60 sample combinations, so its memory stays small.
* `read_counts()` on a folder keeps `a.txt` and `a.csv` as two samples.


# Klonetix 0.7.16

Fixes from a second independent review (of 0.7.15). The package holds only the SPLINTR barcode spec now.

* Printing the result of `qc_summary()` or `klonetix_options()` shows the short table again (0.7.15 printed the raw list).
* `read_counts()` on a folder: file names are shortened (`_S1`, `_L001`, `_R1`, ...) only when every name stays unique, so two files are never added together as one sample.
* `read_counts()` stops on negative counts, adds repeated barcode rows of a matrix together, names samples with 0 reads that it leaves out, and lists the columns it reads as samples (columns such as `length` are not samples).
* A sparse count matrix works in every function.
* `combine_PCR()` on an object that is already combined returns it unchanged, with a message.
* With a single library, the read summary no longer says barcodes were "seen in more than one sample or PCR".
* With very many clones, `plot_barcode_heatmap()` shows the 5,000 largest and `upsetplot_barcode_overlap()` the 20,000 largest, and they say so (all of them needed tens of GB of memory).

# Klonetix 0.7.15

* This version holds what the getting-started guide uses: counting SPLINTR barcodes from FASTQ files, the sample sheet, quality control, PCR replicates, and the plots and tables of the guide. Other analysis functions were left out.
* `filter_pcr_replicates()` uses every PCR replicate by default, however they are labelled (`PCR1`/`PCR2`/`PCR3`, `1`/`2`, `rep1`/`rep2`). PCRs left out by `id` are named, and a result with no sample left is an error, not an empty object.
* `qc_summary()` stops with a clear message when given the object from `combine_PCR()`; it used to report 0 reads and "no problem found" for every sample.
* A folder called `SPLINTR` in the working folder no longer breaks `spec = "SPLINTR"`.
* Sample sheet columns with spaces in their names (such as `mouse id`) are found.
* `combine_PCR()`: a sum above the integer limit stays a number instead of becoming NA; `method = "mean_logcpm"` works with one clone.
* `merge_barcodes()` recomputes `cpm` and `logcpm`.
* Functions that use a random seed (colours, subsampling, maps) leave your own random numbers unchanged.
* Counting with a reference list:
  * a list whose entries are shorter than the barcode window, or written as the reverse complement, now gives a warning that says so;
  * barcodes not on the list and seen in only one library are named, with the largest and their reads;
  * when the run has only one library, these barcodes are kept and marked `in_reference = FALSE`, because a second library is needed to tell them from error copies.
* Counting without a reference list warns when some samples were read at the start of the barcode and others at its end, because such samples cannot share clones.
* The SPLINTR spec no longer claims a mean-quality (Q30) read filter: Klonetix does not apply one.

# Klonetix 0.7.14

* First public version, with the getting-started guide for GSE161662.
