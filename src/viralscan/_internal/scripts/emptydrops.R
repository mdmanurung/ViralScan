#!/usr/bin/env Rscript
# emptydrops.R — call cells from a raw kb-count matrix using DropletUtils::emptyDrops.
#
# ViralScan (Python) shells out to this script so viral rates can be reported over
# *called cells* (real, non-empty droplets), not over all barcodes — the latter
# produces meaningless "% infected" denominators (see .living finding F-005; the
# HSV-1 P22.5 denominator artifact is the same trap).
#
# Input is the kb-count `counts_unfiltered` directory, whose MatrixMarket matrix is
# barcodes (rows) x genes (cols). emptyDrops expects genes x cells, so we transpose.
#
# Usage:
#   Rscript emptydrops.R <counts_unfiltered_dir> <out_tsv> [fdr] [lower] [niters] [seed]
#
# Output TSV columns: barcode  total  FDR  is_cell  knee  inflection
#   is_cell = (FDR <= fdr) & !is.na(FDR), OR total >= knee (always-cell above the knee).

suppressWarnings(suppressMessages({
  args <- commandArgs(trailingOnly = TRUE)
}))

if (length(args) < 2) {
  stop("Usage: emptydrops.R <counts_unfiltered_dir> <out_tsv> [fdr] [lower] [niters] [seed]")
}

mtx_dir   <- args[[1]]
out_tsv   <- args[[2]]
fdr_thr   <- if (length(args) >= 3) as.numeric(args[[3]]) else 0.01
lower     <- if (length(args) >= 4) as.numeric(args[[4]]) else 100
niters    <- if (length(args) >= 5) as.integer(args[[5]]) else 10000L
# Parse the seed as numeric: as.integer("20260727002") is NA (R integers stop at 2^31-1) and
# set.seed(NA) stops. A seed inside R's integer range is used unchanged, so existing runs
# (default 100) reproduce exactly; a larger one is reduced modulo .Machine$integer.max.
seed_in   <- if (length(args) >= 6) as.numeric(args[[6]]) else 100
if (is.na(seed_in) || !is.finite(seed_in)) stop(sprintf("invalid seed: %s", args[[6]]))
seed      <- if (abs(seed_in) <= .Machine$integer.max) as.integer(seed_in) else
  as.integer(seed_in %% .Machine$integer.max)

# Optional custom R library path (e.g. where DropletUtils is installed). Set
# VIRALSCAN_R_LIBS to prepend a location; R's standard R_LIBS_USER is honoured otherwise.
user_lib <- Sys.getenv("VIRALSCAN_R_LIBS", unset = "")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressWarnings(suppressMessages({
  library(Matrix)
  library(DropletUtils)
}))

# --- locate the matrix triplet (kb-python naming) --------------------------------
find_one <- function(dir, patterns) {
  for (p in patterns) {
    hit <- list.files(dir, pattern = p, full.names = TRUE)
    if (length(hit) >= 1) return(hit[[1]])
  }
  stop(sprintf("No file matching %s in %s", paste(patterns, collapse="/"), dir))
}
# Exact STARsolo name first: Python digests matrix.mtx by name, so R must read that same file
# even if the directory also holds another *.mtx.
mtx_f  <- find_one(mtx_dir, c("^matrix\\.mtx(\\.gz)?$", "\\.mtx$", "\\.mtx\\.gz$"))
bc_f   <- find_one(mtx_dir, c("\\.barcodes\\.txt$", "barcodes\\.txt$", "barcodes\\.tsv"))

message(sprintf("[emptydrops] matrix=%s", mtx_f))
m <- readMM(mtx_f)                    # barcodes x genes (kb cells_x_genes)
barcodes <- readLines(bc_f)
# STARsolo GeneFull/raw writes genes x barcodes. The filename disambiguates
# square matrices, for which dimension matching alone would transpose STAR counts.
if (grepl("^barcodes\\.tsv(\\.gz)?$", basename(bc_f))) {
  if (ncol(m) != length(barcodes)) {
    stop(sprintf("STARsolo barcode count (%d) differs from matrix columns (%d)",
                 length(barcodes), ncol(m)))
  }
  gxc <- m
} else if (nrow(m) == length(barcodes)) {
  gxc <- t(m)                        # genes x cells for emptyDrops
} else if (ncol(m) == length(barcodes)) {
  gxc <- m                           # already genes x cells (STARsolo)
} else {
  stop(sprintf("barcode count (%d) matches neither matrix rows (%d) nor columns (%d)",
               length(barcodes), nrow(m), ncol(m)))
}
gxc <- as(gxc, "CsparseMatrix")
message(sprintf("[emptydrops] %d barcodes x %d genes; lower=%g fdr=%g niters=%d",
                ncol(gxc), nrow(gxc), lower, fdr_thr, niters))

message(sprintf("[emptydrops] seed=%.0f effective_seed=%d", seed_in, seed))
set.seed(seed)
ed <- emptyDrops(gxc, lower = lower, niters = niters)
br <- barcodeRanks(gxc, lower = lower)
knee <- metadata(br)$knee
infl <- metadata(br)$inflection

total <- Matrix::colSums(gxc)
FDR   <- ed$FDR
is_cell <- (!is.na(FDR) & FDR <= fdr_thr) | (!is.na(knee) & total >= knee)

out <- data.frame(
  barcode = barcodes,
  total = as.numeric(total),
  FDR = as.numeric(FDR),
  is_cell = is_cell,
  knee = knee,
  inflection = infl,
  stringsAsFactors = FALSE
)
write.table(out, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("[emptydrops] called cells: %d / %d  (knee=%.0f, inflection=%.0f)",
                sum(is_cell, na.rm = TRUE), nrow(out), knee, infl))
cat("EMPTYDROPS_DONE:", sum(is_cell, na.rm = TRUE), "cells\n")
