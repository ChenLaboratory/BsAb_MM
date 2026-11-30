#!/usr/bin/env Rscript
## Assign hexbin cell IDs (R hexbin::hexbin) **per SampleNameJoin**.
## Hex tiling (xbins, shape = yr/xr) is computed **only** on cells in that section;
## sections never share one hexbin object.
##
## Usage (after `module load R/4.5.2`):
##   Rscript assign_hex_cid_hexbin_cli.R <input.csv> <output.csv> [mc.cores]
##
## input.csv  must contain columns: cell_id, SampleNameJoin, x_centroid, y_centroid
##            (other columns are passed through unchanged.)
## output.csv is input plus hex_cid (integer from hb@cID) and hex_id (SampleNameJoin_hex_cid).
## Row order matches input (by cell_id).
##
## Parallelism: one worker per SampleNameJoin chunk (via parallel::mclapply).
##   mc.cores: optional 3rd argument, or env HEXBIN_MC_CORES, else max(1, detectCores()-1).
##   On clusters, set HEXBIN_MC_CORES or pass cores explicitly (e.g. SLURM_CPUS_PER_TASK).

.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")
suppressPackageStartupMessages({
  library(hexbin)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop(
    "Usage: Rscript assign_hex_cid_hexbin_cli.R <input.csv> <output.csv> [mc.cores]",
    call. = FALSE
  )
}

input_path <- args[[1L]]
output_path <- args[[2L]]
n_cores_arg <- if (length(args) >= 3L) as.integer(args[[3L]]) else NA_integer_

df <- utils::read.csv(input_path, stringsAsFactors = FALSE, check.names = FALSE)

req <- c("cell_id", "SampleNameJoin", "x_centroid", "y_centroid")
miss <- setdiff(req, names(df))
if (length(miss)) {
  stop("Missing columns in input: ", paste(miss, collapse = ", "), call. = FALSE)
}

## Preserve original row order when re-assembling after parallel chunks
orig_cell_id <- df$cell_id

## One hexbin fit per section (subset of rows only)
assign_one_section <- function(dat, bin_um = 80) {
  if (nrow(dat) == 0L) {
    return(dat)
  }
  x <- dat$x_centroid
  y <- dat$y_centroid
  xr <- diff(range(x, na.rm = TRUE))
  yr <- diff(range(y, na.rm = TRUE))
  if (!is.finite(xr) || !is.finite(yr) || xr <= 0 || yr <= 0) {
    dat$hex_cid <- NA_integer_
    dat$hex_id <- NA_character_
    return(dat)
  }
  xbins <- max(as.integer(xr / bin_um), 1L)
  hb <- hexbin::hexbin(x, y, xbins = xbins, shape = yr / xr, IDs = TRUE)
  dat$hex_cid <- as.integer(hb@cID)
  sec <- dat$SampleNameJoin[[1L]]
  if (length(unique(dat$SampleNameJoin)) != 1L) {
    stop("assign_one_section: expected a single SampleNameJoin per chunk", call. = FALSE)
  }
  dat$hex_id <- paste(sec, dat$hex_cid, sep = "_")
  dat
}

## Split input into one data.frame per SampleNameJoin (hexbin is strictly per-section)
by_section <- split(df, df$SampleNameJoin, drop = TRUE)
n_sections <- length(by_section)

n_cores <- if (!is.na(n_cores_arg) && n_cores_arg > 0L) {
  n_cores_arg
} else {
  ev <- Sys.getenv("HEXBIN_MC_CORES", NA_character_)
  if (!is.na(ev) && nzchar(ev)) {
    max(1L, as.integer(ev))
  } else {
    max(1L, parallel::detectCores() - 1L)
  }
}
## Never use more workers than sections (avoids idle cores)
n_cores <- max(1L, min(as.integer(n_cores), n_sections))

message(
  "Hexbin per SampleNameJoin: ", n_sections, " sections; mclapply mc.cores = ", n_cores
)

if (n_sections == 1L || n_cores == 1L) {
  out_list <- lapply(by_section, assign_one_section, bin_um = 80L)
} else {
  out_list <- parallel::mclapply(
    X = by_section,
    FUN = assign_one_section,
    bin_um = 40L,
    mc.cores = n_cores,
    mc.preschedule = FALSE,
    mc.silent = TRUE
  )
}

out_df <- do.call(rbind, out_list)
rownames(out_df) <- NULL

## Restore input order (split/mclapply can reorder rows)
out_df <- out_df[match(orig_cell_id, out_df$cell_id), , drop = FALSE]
rownames(out_df) <- NULL

utils::write.csv(out_df, output_path, row.names = FALSE)
message("Wrote ", nrow(out_df), " rows to ", output_path)
