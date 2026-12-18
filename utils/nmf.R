# Non-negative matrix factorization (NMF) of scRNA-seq data using BPCells
#
# Approximates a non-negative matrix X (genes x cells) as W %*% H using the
# multiplicative updates of Lee and Seung. Each iteration streams X from disk
# and keeps the dense factors W and H in memory.

library(BPCells)

# 10x PBMC 3k multiome RNA counts, with the same QC filtering as the BPCells tutorial
mat <- get_demo_mat(filter_qc = TRUE, subset = FALSE)

# Log-normalize, which keeps the matrix non-negative as NMF requires
mat <- multiply_cols(mat, 1 / Matrix::colSums(mat))
mat <- log1p(mat * 10000)

# Naive variable gene selection, as in the BPCells tutorial
stats <- matrix_stats(mat, row_stats = "variance")
variable_genes <- order(stats$row_stats["variance", ], decreasing = TRUE) %>%
  head(1000) %>%
  sort()

X <- mat[variable_genes, ]

# Optionally save the normalized matrix to disk to avoid recalculating
# normalization during each NMF iteration
X <- write_matrix_dir(X, tempfile("mat_nmf"), compress = FALSE)

# Approximate X by W %*% H
set.seed(1234)
k <- 10
W <- matrix(runif(nrow(X) * k), nrow = nrow(X))
H <- matrix(runif(k * ncol(X)), nrow = k)

# Lee and Seung multiplicative updates
for (i in seq_len(50)) {
  H <- H * (t(W) %*% X) / pmax(crossprod(W) %*% H, 1e-12)
  W <- W * (X %*% t(H)) / pmax(W %*% tcrossprod(H), 1e-12)
}

# Cell embeddings (cells x k)
nmf <- t(H)
