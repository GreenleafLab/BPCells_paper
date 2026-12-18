# Latent semantic indexing (LSI) of scATAC-seq data using BPCells
#
# TF-IDF normalization (Stuart et al. 2021) followed by a truncated SVD.
# BPCells streams the peak matrix from fragments on disk, so the full matrix
# never needs to be loaded into memory.

library(BPCells)

# 10x PBMC 3k multiome ATAC fragments, with the same QC filtering as the BPCells tutorial
frags <- get_demo_frags(filter_qc = TRUE, subset = FALSE)

# Call peaks on all cells pooled together and compute a peak x cell matrix
ref_dir <- file.path(tempdir(), "references")
blacklist <- read_encode_blacklist(ref_dir, genome = "hg38")
chrom_sizes <- read_ucsc_chrom_sizes(ref_dir, genome = "hg38")

peaks <- frags %>%
  select_regions(blacklist, invert_selection = TRUE) %>%
  call_peaks_tile(chrom_sizes, effective_genome_size = 2.8e9)

top_peaks <- head(peaks, 50000)
top_peaks <- top_peaks[order_ranges(top_peaks, chrNames(frags)), ]
peak_mat <- peak_matrix(frags, top_peaks, mode = "insertions")

# Calculate TF-IDF from the original counts
cell_counts <- Matrix::colSums(peak_mat)
peak_mat <- peak_mat[, cell_counts > 0]
peak_means <- Matrix::rowMeans(peak_mat)

mat_lsi <- peak_mat[peak_means > 0, ] %>%
  multiply_cols(1 / cell_counts[cell_counts > 0]) %>%
  multiply_rows(1 / peak_means[peak_means > 0])

mat_lsi <- log1p(10000 * mat_lsi)

# Optionally save the normalized matrix to disk to avoid recalculating
# peak overlaps and normalization during each SVD iteration
mat_lsi <- write_matrix_dir(mat_lsi, tempfile("mat_lsi"), compress = FALSE)

# Calculate cell embeddings
svd_atac <- BPCells::svds(mat_lsi, k = 10)
lsi <- multiply_cols(svd_atac$v, svd_atac$d)

# The first LSI component mostly tracks reads per cell, so it is usually dropped
lsi <- lsi[, -1]
