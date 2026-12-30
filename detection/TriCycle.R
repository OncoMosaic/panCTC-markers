# Tricycle cell-cycle positions: standalone version of the Tricycle section of CTCdetect.paper.R.
# Source object: obj
#   - Existing UMAP: umap.scanorama_noMitotic
#   - Existing clusters: scanorama_clusters_noMitotic
# Target object: CTCSeurat
#   - Contains the full RNA expression, including cell-cycle genes.
#   - RNA "data" must contain log-normalized expression.
# Workflow:
#   1. Match cells by name.
#   2. Transfer existing UMAP coordinates and cluster assignments.
#   3. Project full RNA expression into Tricycle reference space.
#   4. Estimate and transfer continuous cell-cycle positions.
# IMPORTANT:
# - This section does not run Scanorama, clustering, or UMAP.
# - The copied coordinates are UMAP coordinates, so their axes
#   should be labeled UMAP1 and UMAP2.
# - Tricycle uses RNA expression, independently of the copied UMAP.

library(Seurat)
library(SingleCellExperiment)
library(tricycle)

set.seed(123)

# 1. CHECK OBJECTS AND MATCH CELLS

stopifnot(
  inherits(obj, "Seurat"),
  inherits(CTCSeurat, "Seurat")
)

source_cells <- colnames(obj)
target_cells <- colnames(CTCSeurat)

stopifnot(
  !anyDuplicated(source_cells),
  !anyDuplicated(target_cells)
)

# Unlike all(Cells(obj) == Cells(CTCSeurat)), this checks the
# complete cell sets without requiring identical cell order.
if (!setequal(source_cells, target_cells)) {
  stop(
    "The objects contain different cells. ",
    "Only in obj: ",
    length(setdiff(source_cells, target_cells)),
    "; only in CTCSeurat: ",
    length(setdiff(target_cells, source_cells)),
    "."
  )
}

message(
  "Cell names match. Transfers will follow CTCSeurat cell order."
)

# 2. TRANSFER THE EXISTING UMAP

umap_name <- "umap.scanorama_noMitotic"

stopifnot(
  umap_name %in% Reductions(obj),
  "RNA" %in% SeuratObject::Assays(CTCSeurat)
)

source_umap <- Embeddings(obj, reduction = umap_name)

stopifnot(
  ncol(source_umap) == 2L,
  all(target_cells %in% rownames(source_umap))
)

# Explicitly reorder coordinates to the target object.
target_umap <- source_umap[target_cells, , drop = FALSE]

stopifnot(all(is.finite(target_umap)))

# Keep the same reduction name in both objects.
# Associate the visualization with the target object's RNA assay.
CTCSeurat[[umap_name]] <- CreateDimReducObject(
  embeddings = target_umap,
  key = Key(obj[[umap_name]]),
  assay = "RNA"
)

# Verify that every coordinate was preserved.
stopifnot(
  identical(
    Embeddings(CTCSeurat, reduction = umap_name),
    target_umap
  )
)

message("Existing UMAP transferred without recalculation.")

# 3. TRANSFER THE EXISTING CLUSTER ASSIGNMENTS

cluster_column <- "scanorama_clusters_noMitotic"

stopifnot(cluster_column %in% colnames(obj[[]]))

source_metadata <- obj[[]]

# Match by cell name, retaining the original cluster labels.
target_clusters <- source_metadata[
  target_cells,
  cluster_column,
  drop = TRUE
]

stopifnot(!anyNA(target_clusters))

# Retain both metadata names for compatibility with later code.
CTCSeurat$scanorama_clusters_noMitotic <- target_clusters
CTCSeurat$scanorama_clusters <- target_clusters

# Active identities are not changed by this transfer.
cat("\n=== TRANSFERRED CLUSTERS ===\n")
print(table(CTCSeurat$scanorama_clusters_noMitotic))

# 4. EXTRACT FULL LOG-NORMALIZED RNA EXPRESSION

# Use expression containing cell-cycle genes, even though those
# genes were excluded from integration feature selection.
# Do not use integrated embeddings, MAGIC-imputed expression,
# or scale.data as the Tricycle expression input.
# This code requires one joined normalized layer named "data".
# If normalized RNA layers are split, join them beforehand:
# Joining layers does not itself normalize raw counts.

rna_layers <- Layers(CTCSeurat[["RNA"]], search = NA)

if (!"data" %in% rna_layers) {
  stop(
    "RNA must contain a joined log-normalized 'data' layer. ",
    "Available layers: ",
    paste(rna_layers, collapse = ", ")
  )
}

rna_data <- GetAssayData(
  object = CTCSeurat,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  all(target_cells %in% colnames(rna_data)),
  !anyDuplicated(rownames(rna_data))
)

rna_data <- rna_data[, target_cells, drop = FALSE]

stopifnot(identical(colnames(rna_data), target_cells))

cat("\n=== TRICYCLE INPUT ===\n")
cat("Genes:", nrow(rna_data), "\n")
cat("Cells:", ncol(rna_data), "\n")
cat("Expression: RNA / data; assumed log-normalized\n")
cat("Tricycle version:", as.character(packageVersion("tricycle")), "\n")

# 5. CREATE A MINIMAL SINGLECELLEXPERIMENT

# A minimal SCE avoids transferring unrelated assays or reductions.
# Gene symbols are retained as row names.

sce_tricycle <- SingleCellExperiment::SingleCellExperiment(
  assays = list(logcounts = rna_data)
)

stopifnot(
  identical(colnames(sce_tricycle), target_cells)
)

# 6. PROJECT INTO THE TRICYCLE REFERENCE SPACE

# Assumes human gene SYMBOL identifiers in rownames(rna_data).
# Change gname.type if the expression uses another identifier type.

sce_tricycle <- tricycle::project_cycle_space(
  x = sce_tricycle,
  exprs_values = "logcounts",
  name = "tricycleEmbedding",
  gname = NULL,
  gname.type = "SYMBOL",
  species = "human",
  AnnotationDb = NULL
)

# 7. ESTIMATE CONTINUOUS CELL-CYCLE POSITION

# Uses the projection computed above.
# Positions are angles in radians around the cell-cycle reference.
# This is not a direct measure of proliferation rate.

sce_tricycle <- tricycle::estimate_cycle_position(
  x = sce_tricycle,
  dimred = "tricycleEmbedding",
  center.pc1 = 0,
  center.pc2 = 0
)

# 8. TRANSFER TRICYCLE RESULTS TO SEURAT

tricycle_emb <- as.matrix(
  SingleCellExperiment::reducedDim(
    sce_tricycle,
    "tricycleEmbedding"
  )
)

stopifnot(
  all(target_cells %in% rownames(tricycle_emb)),
  ncol(tricycle_emb) == 2L
)

tricycle_emb <- tricycle_emb[target_cells, , drop = FALSE]

colnames(tricycle_emb) <- paste0(
  "tricycle_",
  seq_len(ncol(tricycle_emb))
)

CTCSeurat[["tricycleEmbedding"]] <- CreateDimReducObject(
  embeddings = tricycle_emb,
  key = "tricycle_",
  assay = "RNA"
)

# Transfer angles by cell name.
tricycle_position <- setNames(
  as.numeric(sce_tricycle$tricyclePosition),
  colnames(sce_tricycle)
)

CTCSeurat$tricyclePosition <- unname(
  tricycle_position[target_cells]
)

# 9. VALIDATE THE RESULTS

stopifnot(
  identical(colnames(CTCSeurat), target_cells),
  umap_name %in% Reductions(CTCSeurat),
  "tricycleEmbedding" %in% Reductions(CTCSeurat),
  identical(
    rownames(Embeddings(CTCSeurat, "tricycleEmbedding")),
    target_cells
  ),
  all(is.finite(tricycle_emb)),
  length(CTCSeurat$tricyclePosition) == length(target_cells),
  all(is.finite(CTCSeurat$tricyclePosition)),
  all(
    CTCSeurat$tricyclePosition >= 0 &
      CTCSeurat$tricyclePosition <= 2 * pi
  )
)

cat("\n=== TRICYCLE COMPLETE ===\n")
cat("Cells:", ncol(CTCSeurat), "\n")
cat("Existing UMAP:", umap_name, "\n")
print(summary(CTCSeurat$tricyclePosition))

# For subsequent UMAP plotting, extract:
# Use UMAP1 / UMAP2 axis labels and coord_fixed(ratio = 1).

library(Seurat)
library(tricycle)
library(ggplot2)
library(cowplot)

# Reduction name: the transferred one, or the source name as fallback.
umap_name <- if (
  "umap.scanorama_noMitotic" %in% Reductions(CTCSeurat)
) {
  "umap.scanorama_noMitotic"
} else {
  "scanoramanoMitotic"
}

stopifnot(
  umap_name %in% Reductions(CTCSeurat),
  "tricyclePosition" %in% colnames(CTCSeurat[[]])
)

# Align angles and coordinates explicitly by cell name.
umap_emb <- Embeddings(CTCSeurat, reduction = umap_name)

plot_umap <- data.frame(
  UMAP1 = umap_emb[, 1],
  UMAP2 = umap_emb[, 2],
  tricyclePosition = CTCSeurat[[]][
    rownames(umap_emb),
    "tricyclePosition"
  ],
  row.names = rownames(umap_emb)
)

stopifnot(all(is.finite(as.matrix(plot_umap))))

# Use Tricycle's circular colour scale so that angles near
# 0 and 2*pi have matching colours.
p_tricycle_umap <- tricycle:::.plot_emb_circle_scale(
  emb.m = as.matrix(plot_umap[, c("UMAP1", "UMAP2")]),
  color.value = plot_umap$tricyclePosition,
  color_by = "tricyclePosition",
  point.size = 3,
  point.alpha = 0.9,
  fig.title = "Cell-cycle position"
) +
  coord_fixed(ratio = 1) +
  labs(x = "UMAP1", y = "UMAP2") +
  theme(
    plot.title = element_text(size = 30, hjust = 0.5),
    axis.text = element_text(size = 40),
    axis.title = element_text(size = 30)
  )

p_tricycle_legend <- tricycle::circle_scale_legend(
  text.size = 6,
  alpha = 0.9
)

p_tricycle <- cowplot::plot_grid(
  p_tricycle_umap,
  p_tricycle_legend,
  ncol = 2,
  rel_widths = c(1, 0.22)
)

print(p_tricycle)
