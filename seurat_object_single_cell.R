library(Seurat)
library(dplyr)
library(patchwork)

# read in filtered 10X sequencing data

data_dir <- "path/to/filtered_feature_bc_matrix"
sc_data <- Read10X(data.dir = data_dir)
seurat_obj <- CreateSeuratObject(counts = sc_data, project = "10X_ScRNA", min.cells = 3, min.features = 200)

# mitocondrial components removal

seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)

# normalization

seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)

seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj)
ElbowPlot(seurat_obj)

# Unsupervised clustering

seurat_obj <- FindNeighbors(seurat_obj, dims = 1:20)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)  # Unsupervised clustering
seurat_obj <- RunUMAP(seurat_obj, dims = 1:20)
DimPlot(seurat_obj, reduction = "umap", label = TRUE)  # Visualize clusters

# Top biomarker identification for each cluster

markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top_markers <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
DoHeatmap(seurat_obj, features = top_markers$gene) + NoLegend()

# SingleR annotation and voting based cluster level annotation

library(SingleR)
library(celldex)  # curated references

ref <- HumanPrimaryCellAtlasData()
data_matrix <- GetAssayData(seurat_obj, slot = "data")
pca <- prcomp(data_matrix, rank. = 50)  # keep top 50 PCs
features <- pca$x

pred <- SingleR(
  test = data_matrix,
  ref = ref,
  labels = ref$label.main
)
seurat_obj$celltype_pred <- pred$labels
cluster_annotation <- data.frame(
  cluster = seurat_obj$seurat_clusters,
  prediction = seurat_obj$celltype_pred
) %>%
  group_by(cluster) %>%
  summarise(annotation = names(which.max(table(prediction))))
cluster_ids <- setNames(cluster_annotation$annotation, cluster_annotation$cluster)
seurat_obj <- RenameIdents(seurat_obj, cluster_ids)

DimPlot(seurat_obj, reduction = "umap", label = TRUE, repel = TRUE)

# Correlation based on annotated cells

train_cells <- WhichCells(seurat_obj, idents = c("known_celltype"))
train_expr  <- data_matrix[, train_cells]
train_labels <- seurat_obj$manual_labels[train_cells]

# Re-run SingleR using both reference + your dataset

pred_tuned <- SingleR(
  test = data_matrix,
  ref = list(ref, train_expr),
  labels = list(ref$label.main, train_labels)
)

seurat_obj$celltype_finetuned <- pred_tuned$labels

# fine-tuning machine learning based on annotated cells and models

library(keras)
ref_expr <- readRDS("reference_expression.rds")
ref_labels <- readRDS("reference_labels.rds")

# PCA transform reference using the same PCA as query

ref_pca = prcomp(ref_expr, rank. = 50)
ref_features <- ref_pca$x

num_classes <- length(unique(ref_labels))

model <- keras_model_sequential() %>%
  layer_dense(units = 128, activation = "relu", input_shape = ncol(ref_features)) %>%
  layer_dropout(0.3) %>%
  layer_dense(units = 64, activation = "relu") %>%
  layer_dense(units = num_classes, activation = "softmax")

model %>% compile(
  loss = "categorical_crossentropy",
  optimizer = optimizer_adam(learning_rate = 0.001),
  metrics = "accuracy"
)

ref_labels_cat <- to_categorical(as.numeric(ref_labels) - 1)

model %>% fit(
  x = ref_features,
  y = ref_labels_cat,
  epochs = 20,
  batch_size = 32,
  validation_split = 0.1
)

# predict cell types (cell and cluster level)

pred_prob <- model %>% predict(features)
pred_labels <- apply(pred_prob, 1, function(x) which.max(x))
pred_labels <- factor(pred_labels, labels = levels(ref_labels))
seurat_obj$celltype_pred <- pred_labels

cluster_annotation <- data.frame(
  cluster = seurat_obj$seurat_clusters,
  prediction = seurat_obj$celltype_pred
) %>%
  group_by(cluster) %>%
  summarise(annotation = names(which.max(table(prediction))))

cluster_ids <- setNames(cluster_annotation$annotation, cluster_annotation$cluster)
seurat_obj <- RenameIdents(seurat_obj, cluster_ids)
                     
                     

                     




