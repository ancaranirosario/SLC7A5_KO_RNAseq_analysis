###############################################################################
# RNA-seq analysis of LAT1/SLC7A5-deficient murine Treg and Th0 cells
#
# Author: Rosario M. Ancarani
# Project: Master's thesis - Bioinformatics and Biomedical Data Analysis
# Description:
#   This script performs differential expression analysis using DESeq2,
#   quality control plots, heatmaps, volcano plots, gene intersection analyses,
#   GO enrichment analysis and rrvgo-based GO term reduction.
#
# Input:
#   - featureCounts output file: data/gene_counts_hisat2.txt
#
# Output:
#   - Normalized counts
#   - Differential expression tables
#   - PCA, MA plots, volcano plots and heatmaps
#   - GO enrichment and rrvgo results
#
# Notes:
#   Replicates KO1 and WT1 were excluded due to residual Slc7a5 expression.
###############################################################################

# Cargar librerias
library(readr)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(DESeq2)
library(vsn)
library(pheatmap)
library(EnhancedVolcano)
library(apeglm)
library(devEMF)
library(openxlsx)
library(ComplexUpset)
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(GOSemSim)
library(rrvgo)
library(grid)
library(patchwork)

graphics.off()

# Definir rutas
BASE <- getwd()

COUNTS_FILE <- file.path(BASE, "data", "gene_counts_hisat2.txt")

OUTDIR <- file.path(BASE, "results", "DESeq2_sin_KO1_WT1")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(COUNTS_FILE)) {
  stop("Input file not found: ", COUNTS_FILE)
}

# Ver primeras líneas del archivo de cuentas
readLines(COUNTS_FILE, n = 5)

# Leer tabla de featureCounts
feature_counts <- read.delim(
  COUNTS_FILE,
  comment.char = "#",
  check.names = FALSE
)

# Mirar estructura general
print(dim(feature_counts))
print(colnames(feature_counts))

# Extraer matriz de cuentas cruda
raw_counts_all <- feature_counts[, 7:ncol(feature_counts)]
rownames(raw_counts_all) <- feature_counts$Geneid

# Limpiar nombres de columnas/muestras
colnames(raw_counts_all) <- colnames(feature_counts)[7:ncol(feature_counts)]
colnames(raw_counts_all) <- sub(".*/", "", colnames(raw_counts_all))
colnames(raw_counts_all) <- sub("_sorted\\.bam$", "", colnames(raw_counts_all))

cat("\nMuestras originales:\n")
print(colnames(raw_counts_all))

###############################################################################
# EXCLUIR MUESTRAS PROBLEMÁTICAS AL INICIO DEL ANÁLISIS
###############################################################################
# Se excluyen las réplicas 1 KO y WT sospechosas.

muestras_excluir <- c("TH0_LAT1KO1", "TREG_LAT1KO1", "TH0_LAT1WT1", "TREG_LAT1WT1")

cat("\nMuestras a excluir:\n")
print(muestras_excluir)

cat("\n¿Están presentes las muestras a excluir?\n")
print(muestras_excluir %in% colnames(raw_counts_all))

raw_counts <- raw_counts_all[, !colnames(raw_counts_all) %in% muestras_excluir, drop = FALSE]

cat("\nMuestras usadas en el análisis:\n")
print(colnames(raw_counts))

# Guardar lista de muestras incluidas/excluidas
writeLines(
  c(
    "Muestras excluidas del análisis:",
    muestras_excluir,
    "",
    "Muestras incluidas en el análisis:",
    colnames(raw_counts)),
  con = file.path(OUTDIR, "muestras_incluidas_excluidas.txt"))

###############################################################################
# CREAR METADATA DESPUÉS DE EXCLUIR KO1 y WT1
###############################################################################
samples <- colnames(raw_counts)

condition <- ifelse(grepl("^TH0_.*WT", samples), "TH0_WT",
                    ifelse(grepl("^TH0_.*KO", samples), "TH0_KO",
                           ifelse(grepl("^TREG_.*WT", samples), "TREG_WT",
                                  ifelse(grepl("^TREG_.*KO", samples), "TREG_KO", NA))))

metadata <- data.frame(
  Sample = samples,
  Condition = condition,
  stringsAsFactors = FALSE)

rownames(metadata) <- metadata$Sample
metadata$Condition <- factor(
  metadata$Condition,
  levels = c("TH0_WT", "TH0_KO", "TREG_WT", "TREG_KO"))

# Extraer Treatment y Replica de forma automática, sin depender de vectores fijos
metadata$Treatment <- case_when(
  grepl("^TH0_.*KO", metadata$Sample) ~ "TH0_LAT1KO",
  grepl("^TH0_.*WT", metadata$Sample) ~ "TH0_LAT1WT",
  grepl("^TREG_.*KO", metadata$Sample) ~ "TREG_LAT1KO",
  grepl("^TREG_.*WT", metadata$Sample) ~ "TREG_LAT1WT",
  TRUE ~ NA_character_)

metadata$Replica <- sub("^.*(WT|KO)([2-4])$", "\\2", metadata$Sample)
metadata$Replica <- factor(metadata$Replica, levels = c("2", "3", "4"))

###############################################################################
# MEJORAR ETIQUETAS PARA FIGURAS, TABLAS Y TEXTOS
###############################################################################
labels_condition <- c(
  TH0_WT  = "Th0ᵂᵀ",
  TH0_KO  = "Th0ᴷᴼ",
  TREG_WT = "Tregᵂᵀ",
  TREG_KO = "Tregᴷᴼ")

labels_treatment <- c(
  TH0_LAT1WT  = "Th0ᵂᵀ",
  TH0_LAT1KO  = "Th0ᴷᴼ",
  TREG_LAT1WT = "Tregᵂᵀ",
  TREG_LAT1KO = "Tregᴷᴼ")

# Función para convertir nombres internos a nombres nuevos
label_condicion <- function(x) {
  unname(labels_condition[x])}

label_treatment <- function(x) {
  unname(labels_treatment[x])}

# Columnas nuevas para mostrar
metadata$Condition_label <- labels_condition[as.character(metadata$Condition)]
metadata$Condition_label <- factor(
  metadata$Condition_label,
  levels = c("Th0ᵂᵀ", "Th0ᴷᴼ", "Tregᵂᵀ", "Tregᴷᴼ"))

metadata$Treatment_label <- labels_treatment[as.character(metadata$Treatment)]
metadata$Treatment_label <- factor(
  metadata$Treatment_label,
  levels = c("Th0ᵂᵀ", "Th0ᴷᴼ", "Tregᵂᵀ", "Tregᴷᴼ"))

print(metadata)
write.csv(metadata, file.path(OUTDIR, "metadata_sin_KO1_WT1.csv"), row.names = FALSE)

# Comprobar que el orden coincide
stopifnot(all(rownames(metadata) == colnames(raw_counts)))

# Función para guardar imagenes en calidad
guardar_tiff <- function(plot, archivo, ancho_cm, alto_cm, dpi = 300) {
  ggsave(
    filename = archivo,
    plot = plot,
    width = ancho_cm,
    height = alto_cm,
    units = "cm",
    dpi = dpi,
    bg = "white",
    device = "tiff",
    compression = "lzw"
  )
}

guardar_pheatmap_tiff <- function(ph, archivo, ancho_cm, alto_cm, dpi = 300) {
  tiff(
    filename = archivo,
    width = ancho_cm,
    height = alto_cm,
    units = "cm",
    res = dpi,
    compression = "lzw",
    bg = "white"
  )
  
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  
  dev.off()
}

###############################################################################
## DESeq2 
###############################################################################
# Crear objeto DESeq2 sin KO1 ni WT1
dds <- DESeqDataSetFromMatrix(
  countData = round(raw_counts),
  colData = metadata,
  design = ~ Condition)

dds

# Ver que coincidan las columnas
featureData <- data.frame(gene = rownames(raw_counts))
mcols(dds) <- DataFrame(mcols(dds), featureData)
mcols(dds)

# Indicar número de réplicas del grupo más pequeño
# Al excluir KO1 y WT1, los grupos quedan con 3 réplicas.
smallestGroupSize <- 3

# Filtrado de genes de baja expresión
# NO LO USO PORQUE QUIERO VER EN KO QUE EFECTIVAMENTE NO HAYA EXPRESIÓN
# keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
# dds <- dds[keep,]

###############################################################################
# NORMALIZACIÓN con DESEq (size factors)
###############################################################################
dds <- estimateSizeFactors(dds)

cat("\nSize factors:\n")
print(sizeFactors(dds))
write.csv(
  data.frame(Sample = names(sizeFactors(dds)), SizeFactor = sizeFactors(dds)),
  file.path(OUTDIR, "size_factors.csv"),
  row.names = FALSE)

normalized_counts <- counts(dds, normalized = TRUE)

write.table(
  normalized_counts,
  file = file.path(OUTDIR, "normalized_counts_todas.txt"),
  sep = "\t",
  quote = FALSE,
  col.names = NA)

normalized_counts_df <- as.data.frame(normalized_counts) %>%
  tibble::rownames_to_column("gene")

write.csv(
  normalized_counts_df,
  file = file.path(OUTDIR, "normalized_counts_todas.csv"),
  row.names = FALSE)

write.xlsx(
  normalized_counts_df,
  file = file.path(OUTDIR, "normalized_counts_todas.xlsx"),
  rowNames = FALSE)

str(raw_counts)
str(metadata)
#View(normalized_counts_df)

###############################################################################
# DISPERSIÓN Y MA PLOTS GENERALES
###############################################################################
# Estimación de dispersiones
dds <- estimateDispersions(dds)

png(file.path(OUTDIR, "dispersion_plot.png"),
    width = 1800, height = 1400, res = 200)
plotDispEsts(dds, main = "Dispersion plot")
dev.off()

# Ajuste del modelo
dds <- nbinomWaldTest(dds)

png(file.path(OUTDIR, "MA_plot_general.png"),
    width = 1800, height = 1400, res = 200)
plotMA(dds, main = "MA plot general")
dev.off()

# MA plot para TH0_WT vs TREG_WT
res_TH0_WT_vs_TREG_WT <- results(dds, contrast = c("Condition", "TH0_WT", "TREG_WT"))
png(file.path(OUTDIR, "MA_TH0_WT_vs_TREG_WT.png"),
    width = 1800, height = 1400, res = 200)
plotMA(res_TH0_WT_vs_TREG_WT, main = "TH0_WT vs TREG_WT", ylim = c(-5, 5))
dev.off()
summary(res_TH0_WT_vs_TREG_WT)

# MA plot para TREG_KO vs TREG_WT
res_TREG_KO_vs_WT <- results(dds, contrast = c("Condition", "TREG_KO", "TREG_WT"))
png(file.path(OUTDIR, "MA_TREG_KO_vs_TREG_WT.png"),
    width = 1800, height = 1400, res = 200)
plotMA(res_TREG_KO_vs_WT, main = "TREG_KO vs TREG_WT", ylim = c(-5, 5))
dev.off()
summary(res_TREG_KO_vs_WT)

# MA plot para TH0_KO vs TH0_WT
res_TH0_KO_vs_WT <- results(dds, contrast = c("Condition", "TH0_KO", "TH0_WT"))
png(file.path(OUTDIR, "MA_TH0_KO_vs_TH0_WT.png"),
    width = 1800, height = 1400, res = 200)
plotMA(res_TH0_KO_vs_WT, main = "TH0_KO vs TH0_WT", ylim = c(-5, 5))
dev.off()
summary(res_TH0_KO_vs_WT)

###############################################################################
# TRANSFORMACIONES PARA QC Y VISUALIZACIÓN
###############################################################################
# Transformación simple log2(n + 1)
ntd_obj <- normTransform(dds)

png(file.path(OUTDIR, "meanSdPlot_normTransform.png"),
    width = 1800, height = 1400, res = 200)
meanSdPlot(assay(ntd_obj))
dev.off()

# Ajuste completo del modelo DESeq2 en un único objeto final
dds_final <- DESeq(dds)

# Variance stabilising transformation para PCA
vst_obj <- varianceStabilizingTransformation(
  object = dds_final,
  blind = TRUE,
  fitType = "parametric")

###############################################################################
# PCA 
###############################################################################
mypca <- function(x, center = TRUE, scale = TRUE) {
  constant_val <- apply(x, 2, sd)
  x_reduced <- x[, constant_val > 0]
  SVD <- svd(scale(x_reduced, center = center, scale = scale))
  scores <- as.data.frame(SVD$u %*% diag(SVD$d))
  rownames(scores) <- rownames(x)
  colnames(scores) <- paste0("PC", seq_len(ncol(scores)))
  loadings <- data.frame(SVD$v)
  colnames(loadings) <- paste0("PC", seq_len(ncol(loadings)))
  rownames(loadings) <- colnames(x_reduced)
  explained_var <- as.data.frame(round((SVD$d^2) / sum(SVD$d^2) * 100, digits = 1))
  rownames(explained_var) <- paste0("PC", seq_len(nrow(explained_var)))
  colnames(explained_var) <- "exp_var"
  return(list(scores = scores, loadings = loadings, explained_var = explained_var))
}

variance_stabilised_counts <- assay(vst_obj)
t_variance_stabilised_counts <- t(variance_stabilised_counts)

t_variance_stabilised_counts[1:min(6, nrow(t_variance_stabilised_counts)),
                             1:min(6, ncol(t_variance_stabilised_counts))]

pca_results <- mypca(
  t_variance_stabilised_counts,
  center = TRUE,
  scale = TRUE)

# Guardar varianza explicada
write.csv(
  pca_results$explained_var,
  file.path(OUTDIR, "PCA_explained_variance.csv"))

p_var <- ggplot(
  pca_results$explained_var,
  aes(x = seq(from = 1, to = nrow(pca_results$explained_var)), y = exp_var)
) +
  ylab("explained variance (%)") +
  ggtitle("Explained variance per component") +
  geom_bar(stat = "identity") +
  labs(x = "Principal Component number") +
  scale_x_continuous(breaks = seq(from = 1, to = nrow(pca_results$explained_var))) +
  theme_classic()

print(p_var)
ggsave(
  filename = file.path(OUTDIR, "PCA_explained_variance.svg"),
  plot = p_var,
  width = 20,
  height = 15,
  units = "cm",
  dpi = 600)

cat("\nVarianza acumulada:\n")
print(cumsum(pca_results$explained_var$exp_var))

scores <- pca_results$scores
scores_with_conditions <- scores %>%
  rownames_to_column("Sample") %>%
  left_join(metadata, by = "Sample")

explained_variance <- pca_results$explained_var %>% pull("exp_var")

# Graficar PCA
p_pca <- ggplot(
  scores_with_conditions,
  aes(PC1, PC2, color = Treatment_label, shape = Replica)
) +
  geom_point(size = 3.2, stroke = 0.7) +
  scale_color_manual(
    name = "Condición",
    values = c(
      "Th0ᴷᴼ"  = "#83ABC0",
      "Th0ᵂᵀ"  = "#005b96",
      "Tregᴷᴼ" = "#ffb8cc",
      "Tregᵂᵀ" = "#ff5282"
    )
  ) +
  xlab(paste0("PC1: ", explained_variance[1], "% varianza")) +
  ylab(paste0("PC2: ", explained_variance[2], "% varianza")) +
  coord_fixed(ratio = 1) +
  ggtitle("PCA") +
  theme(
    axis.line = element_line(linewidth = 0.4, colour = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank(),
    
    legend.position = "right",
    legend.title = element_text(
      family = "sans",
      face = "bold",
      color = "black",
      hjust = 0.5,
      size = 7
    ),
    legend.text = element_text(size = 6.5),
    legend.key.size = unit(0.35, "cm"),
    legend.spacing.y = unit(0.05, "cm"),
    
    axis.title.x = element_text(
      face = "bold",
      size = 8,
      hjust = 0.5,
      vjust = -0.5
    ),
    axis.title.y = element_text(
      face = "bold",
      size = 8,
      hjust = 0.5,
      vjust = 1.2
    ),
    axis.text.x = element_text(
      colour = "black",
      size = 7
    ),
    axis.text.y = element_text(
      colour = "black",
      size = 7
    ),
    
    plot.title = element_text(
      hjust = 0.5,
      colour = "black",
      face = "bold",
      size = 10
    ),
    
    plot.margin = grid::unit(c(3, 3, 3, 3), "mm")
  )

print(p_pca)

guardar_tiff(
  plot = p_pca,
  archivo = file.path(OUTDIR, "PCA.tiff"),
  ancho_cm = 6.6,
  alto_cm = 5.8,
  dpi = 300
)

write.csv(
  scores_with_conditions,
  file.path(OUTDIR, "PCA_scores.csv"),
  row.names = FALSE)

###############################################################################
# CONTROL DE LAT1 / Slc7a5 EN CUENTAS NORMALIZADAS
###############################################################################
# Crear carpeta 
CONTROL_DIR <- file.path(OUTDIR, "Control_LAT1")
dir.create(CONTROL_DIR, showWarnings = FALSE, recursive = TRUE)

gene_lat1 <- "Slc7a5"

# Comprobar que Slc7a5 está en la matriz
gene_lat1 %in% rownames(normalized_counts)

# Extraer cuentas normalizadas de Slc7a5
lat1_norm <- data.frame(
  Sample = colnames(normalized_counts),
  Slc7a5_normalized = as.numeric(normalized_counts[gene_lat1, ]),
  stringsAsFactors = FALSE)

# Agregar metadata
lat1_norm <- lat1_norm %>%
  left_join(metadata, by = "Sample")

# Ver tabla
#View(lat1_norm)

# Guardar tabla
write.csv(
  lat1_norm,
  file.path(CONTROL_DIR, "Control_LAT1_cuentas_normalizadas.csv"),
  row.names = FALSE)

write.xlsx(
  lat1_norm,
  file = file.path(CONTROL_DIR, "Control_LAT1_cuentas_normalizadas.xlsx"),
  rowNames = FALSE)

###############################################################################
# HEATMAPS GENERALES: rlog, vst y normTransform
# MISMO ORDEN DE MUESTRAS Y MISMO ORDEN DE GENES EN LOS 3
###############################################################################
# Crear carpeta
HEATMAP_DIR <- file.path(OUTDIR, "Heatmaps_generales")
dir.create(HEATMAP_DIR, showWarnings = FALSE, recursive = TRUE)

rld_obj <- rlog(dds_final, blind = TRUE)
vst_obj2 <- vst(dds_final, blind = TRUE)
ntd_obj2 <- normTransform(dds_final)

rld <- assay(rld_obj)
vst <- assay(vst_obj2)
ntd <- assay(ntd_obj2)

# Escalado por gen (z-score por fila)
heat_rld <- t(scale(t(rld)))
heat_vst <- t(scale(t(vst)))
heat_ntd <- t(scale(t(ntd)))

# Seleccionar top 50 genes del resultado general
res_general <- results(dds_final)
res_ordered <- res_general[order(res_general$padj), ]
res_ordered <- res_ordered[!is.na(res_ordered$padj), ]
top_genes <- rownames(res_ordered)[1:min(50, nrow(res_ordered))]

heat_rld_plot <- heat_rld[top_genes, , drop = FALSE]
heat_vst_plot <- heat_vst[top_genes, , drop = FALSE]
heat_ntd_plot <- heat_ntd[top_genes, , drop = FALSE]


# Fijar orden de muestras comun 

sample_order <- metadata %>%
  arrange(Condition, Replica) %>%
  pull(Sample)

cat("\nOrden fijo de muestras para heatmaps:\n")
print(sample_order)

heat_rld_plot <- heat_rld_plot[, sample_order, drop = FALSE]
heat_vst_plot <- heat_vst_plot[, sample_order, drop = FALSE]
heat_ntd_plot <- heat_ntd_plot[, sample_order, drop = FALSE]


ann_df <- metadata[sample_order, c("Condition_label", "Replica"), drop = FALSE]
colnames(ann_df) <- c("Condición", "Réplica")
rownames(ann_df) <- sample_order

ann_colors <- list(
  Condición = c(
    "Th0ᵂᵀ"  = "#005b96",
    "Th0ᴷᴼ"  = "#83ABC0",
    "Tregᵂᵀ" = "#ff5282",
    "Tregᴷᴼ" = "#ffb8cc"
  ),
  Réplica = c(
    `1` = "black",
    `2` = "grey30",
    `3` = "grey60",
    `4` = "grey80"
  )
)


# Fijar orden de genes en común 

tmp_vst <- pheatmap(
  heat_vst_plot,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_colnames = TRUE,
  show_rownames = FALSE,
  annotation_col = ann_df,
  annotation_colors = ann_colors,
  color = colorRampPalette(c("#440154FF", "white", "#ffa100"))(100),
  border_color = NA,
  fontsize_col = 8,
  angle_col = 45,
  legend = TRUE,
  silent = TRUE)

row_order <- tmp_vst$tree_row$order

heat_rld_plot <- heat_rld_plot[row_order, , drop = FALSE]
heat_vst_plot <- heat_vst_plot[row_order, , drop = FALSE]
heat_ntd_plot <- heat_ntd_plot[row_order, , drop = FALSE]


guardar_heatmap <- function(mat, titulo, archivo_base) {
  ph <- pheatmap(
    mat,
    cluster_rows = FALSE,   # ya fijamos el orden
    cluster_cols = FALSE,   # ya fijamos el orden
    main = titulo,
    show_colnames = TRUE,
    show_rownames = FALSE,
    color = colorRampPalette(c("#440154FF", "white", "#ffa100"))(100),
    border_color = NA,
    fontsize_row = 10,
    fontsize_col = 8,
    angle_col = 45,
    na_col = "black",
    legend = TRUE,
    annotation_col = ann_df,
    annotation_colors = ann_colors,
    silent = TRUE
  )
  
  # PNG
  png(
    filename = file.path(HEATMAP_DIR, paste0(archivo_base, ".png")),
    width = 3500,
    height = 2200,
    res = 250
  )
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  dev.off()
}


guardar_heatmap(
  heat_rld_plot,
  "rlog transformed normalized data",
  "heat_map_normalized_rld")

guardar_heatmap(
  heat_vst_plot,
  "vst transformed normalized data",
  "heat_map_normalized_vst")

guardar_heatmap(
  heat_ntd_plot,
  "log2(n + 1) normalized data",
  "heat_map_normalized_ntd")

###############################################################################
# DIFERENCIAS POR PARES 
###############################################################################
# A partir de aquí todas las comparaciones usan el objeto sin KO1 y WT1

dds <- DESeqDataSetFromMatrix(
  countData = round(raw_counts),
  colData = metadata,
  design = ~ Condition)

dds$Condition <- factor(
  dds$Condition,
  levels = c("TH0_WT", "TH0_KO", "TREG_WT", "TREG_KO"))

# Definir función para borrar filas con demasiados NA
delete.na <- function(df, n = 0) {
  df[rowSums(is.na(df)) <= n, ]
}

# Preparar tablas para Excel sin perder información de pvalue/padj.
# Mantiene las columnas numéricas originales y agrega columnas de texto legibles.
preparar_tabla_excel <- function(tabla, grupo_test, grupo_ref) {
  tabla %>%
    mutate(
      comparacion = paste(label_condicion(grupo_test), "vs", label_condicion(grupo_ref)),
      direccion = case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange > 2  ~ paste0("Up_en_", label_condicion(grupo_test)),
        !is.na(padj) & padj < 0.05 & log2FoldChange < -2 ~ paste0("Up_en_", label_condicion(grupo_ref)),
        TRUE ~ "No_significativo_con_criterio"
      )
    ) %>%
    arrange(padj)
}

# Colores para heatmaps de comparaciones
ann_colors_comp <- list(
  Condición = c(
    "Th0ᵂᵀ"  = "#005b96",
    "Th0ᴷᴼ"  = "#83ABC0",
    "Tregᵂᵀ" = "#ff5282",
    "Tregᴷᴼ" = "#ffb8cc"
  ),
  Réplica = c(
    `1` = "black",
    `2` = "grey30",
    `3` = "grey60",
    `4` = "grey80"
  )
)

comparacion <- function(dds, metadata, grupo_ref, grupo_test, muestras_usar, titulo_plot = NULL) {
  
  # Crear carpeta específica para esta comparación dentro de OUTDIR
  nombre_comparacion <- paste0(grupo_test, "_vs_", grupo_ref)
  if (is.null(titulo_plot)) {
    titulo_plot <- paste(label_condicion(grupo_test), "vs", label_condicion(grupo_ref))
  }
  COMP_DIR <- file.path(OUTDIR, nombre_comparacion)
  dir.create(COMP_DIR, showWarnings = FALSE, recursive = TRUE)
  
  cat("\nCarpeta de salida para esta comparación:\n")
  print(COMP_DIR)
  # Subset específico de muestras para esta comparación
  muestras_usar <- muestras_usar[muestras_usar %in% colnames(dds)]
  dds_sub <- dds[, muestras_usar]
  metadata_sub <- metadata[muestras_usar, , drop = FALSE]
  
  dds_sub$Condition <- droplevels(dds_sub$Condition)
  metadata_sub$Condition <- droplevels(metadata_sub$Condition)
  dds_sub$Condition <- relevel(dds_sub$Condition, ref = grupo_ref)
  
  # correr DESeq solo con las muestras de la comparación
  dds_comp <- DESeq(dds_sub)
  
  # resultados sin shrink: log2FC de grupo_test/grupo_ref
  res <- results(
    dds_comp,
    contrast = c("Condition", grupo_test, grupo_ref)
  )
  
  # nombre del coeficiente
  coef_name <- paste0("Condition_", grupo_test, "_vs_", grupo_ref)
  
  cat("\nresultsNames para ", grupo_test, " vs ", grupo_ref, ":\n", sep = "")
  print(resultsNames(dds_comp))
  
  # shrink del log2FC
  resLFC <- lfcShrink(
    dds = dds_comp,
    coef = coef_name,
    type = "apeglm"
  )
  
  # limpiar resultados
  resLFC <- as.data.frame(resLFC) %>%
    tibble::rownames_to_column("gene")
  
  # filtrar genes significativos
  sigs <- resLFC %>%
    filter(
      !is.na(padj),
      !is.na(log2FoldChange),
      abs(log2FoldChange) > 2,
      padj < 0.05
    )
  
  write.csv(
    resLFC,
    file = file.path(COMP_DIR, paste0("Resultados_COMPLETOS_", grupo_test, "_vs_", grupo_ref, ".csv")),
    row.names = FALSE)
  
  write.xlsx(
    resLFC,
    file = file.path(COMP_DIR, paste0("Resultados_COMPLETOS_", grupo_test, "_vs_", grupo_ref, ".xlsx")),
    rowNames = FALSE)
  
  write.csv(
    sigs,
    file = file.path(COMP_DIR, paste0("DEGs_", grupo_test, "_vs_", grupo_ref, ".csv")),
    row.names = FALSE)
  
  write.xlsx(
    sigs,
    file = file.path(COMP_DIR, paste0("DEGs_", grupo_test, "_vs_", grupo_ref, ".xlsx")),
    rowNames = FALSE)
  
  # guardar resumen textual
  sink(file.path(COMP_DIR, paste0("Resumen_", grupo_test, "_vs_", grupo_ref, ".txt")))
  cat("Comparación:", grupo_test, "vs", grupo_ref, "\n")
  cat("Muestras usadas:\n")
  print(muestras_usar)
  cat("\nResumen results():\n")
  print(summary(res))
  cat("\nNúmero de DEGs significativos abs(log2FC)>2 y padj<0.05:", nrow(sigs), "\n")
  cat("DEGs con log2FC > 2:", sum(sigs$log2FoldChange > 2), "\n")
  cat("DEGs con log2FC < -2:", sum(sigs$log2FoldChange < -2), "\n")
  sink()
  
  # volcano
  volcano <- EnhancedVolcano(
    toptable = resLFC,
    x = "log2FoldChange",
    y = "padj",
    labSize = 3.0,
    pCutoff = 0.05,
    FCcutoff = 2,
    xlab = bquote(~Log[2] ~ "fold change"),
    ylab = bquote(~-Log[10] ~ italic(P)),
    col = c("grey30", "#ffa100", "royalblue", "#440154FF"),
    lab = resLFC$gene,
    title = titulo_plot,
    subtitle = NULL,
    caption = NULL,
    legendPosition = "top",
    legendLabSize = 8,
    legendIconSize = 3,
    pointSize = 1.2
  ) +
    scale_x_continuous(
      limits = c(-15, 15),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    theme(
      axis.line = element_line(linewidth = 0.4, colour = "black"),
      panel.border = element_blank(),
      
      legend.position = "top",
      legend.box = "horizontal",
      legend.title = element_text(size = 8, face = "bold", colour = "black"),
      legend.text = element_text(size = 7.5, colour = "black"),
      legend.key.size = unit(0.35, "cm"),
      legend.spacing.x = unit(0.15, "cm"),
      legend.margin = margin(b = 2),
      
      axis.title.y = element_text(
        face = "bold",
        size = 9.5,
        colour = "black",
        hjust = 0.5,
        vjust = 1.2
      ),
      axis.title.x = element_text(
        face = "bold",
        size = 9.5,
        colour = "black",
        hjust = 0.5,
        vjust = -0.4
      ),
      
      axis.text.x = element_text(
        colour = "black",
        size = 8.5
      ),
      axis.text.y = element_text(
        colour = "black",
        size = 8.5
      ),
      
      plot.title = element_text(
        hjust = 0.5,
        colour = "black",
        face = "bold",
        size = 11
      ),
      
      plot.caption = element_text(size = 7, hjust = 1),
      
      plot.margin = grid::unit(c(4, 4, 4, 4), "mm")
    )
  
  print(volcano)
  
  guardar_tiff(
    plot = volcano,
    archivo = file.path(COMP_DIR, paste0("Volcano_", grupo_test, "_vs_", grupo_ref, ".tiff")),
    ancho_cm = 12,
    alto_cm = 15,
    dpi = 300
  )
  
  
  # heatmap de genes significativos, transformados con rld
  ph <- NULL
  
  if (nrow(sigs) > 1) {
    
    rld_comp <- rlog(dds_comp, blind = TRUE)
    rld_mat <- assay(rld_comp)
    
    muestras_usar <- muestras_usar[muestras_usar %in% colnames(rld_mat)]
    rld_mat <- rld_mat[, muestras_usar, drop = FALSE]
    
    stopifnot(identical(colnames(rld_mat), muestras_usar))
    
    cat("\nGUARDANDO HEATMAP:", grupo_test, "vs", grupo_ref, "\n")
    cat("Columnas reales del heatmap:\n")
    print(colnames(rld_mat))
    
    heat_rld <- t(scale(t(rld_mat)))
    
    genes_heat <- sigs %>%
      arrange(padj) %>%
      pull(gene)
    
    genes_heat <- genes_heat[genes_heat %in% rownames(heat_rld)]
    
    heat_rld_plot <- heat_rld[genes_heat, muestras_usar, drop = FALSE]
    
    ann_df_comp <- metadata[muestras_usar, c("Condition_label", "Replica"), drop = FALSE]
    rownames(ann_df_comp) <- muestras_usar
    
    ann_df_comp$Condition_label <- droplevels(ann_df_comp$Condition_label)
    ann_df_comp$Replica <- droplevels(ann_df_comp$Replica)
    
    colnames(ann_df_comp) <- c("Condición", "Réplica")
    
    ann_colors_comp_use <- list(
      Condición = ann_colors_comp$Condición[levels(ann_df_comp$Condición)],
      Réplica   = ann_colors_comp$Réplica[levels(ann_df_comp$Réplica)]
    )
    
    stopifnot(identical(colnames(heat_rld_plot), rownames(ann_df_comp)))
    
    titulo_heatmap <- paste("DEGs", label_condicion(grupo_test), "vs", label_condicion(grupo_ref))
    
    ph <- pheatmap(
      heat_rld_plot,
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      clustering_distance_cols = "euclidean",
      clustering_distance_rows = "euclidean",
      clustering_method = "ward.D",
      color = colorRampPalette(c("#440154FF", "white", "#ffa100"))(100),
      
      main = titulo_heatmap,
      
      show_colnames = FALSE,
      show_rownames = FALSE,
      display_numbers = FALSE,
      border_color = NA,
      na_col = "black",
      
      # Tamaños
      fontsize = 6.2,
      fontsize_number = 5,
      fontsize_row = 3.5,
      fontsize_col = 5,
      
      # Dendrograma compacto
      treeheight_row = 16,
      treeheight_col = 0,
      
      # Anotaciones superiores
      annotation_col = ann_df_comp,
      annotation_colors = ann_colors_comp_use,
      annotation_legend = TRUE,
      annotation_names_col = FALSE,
      
      # Leyenda del heatmap
      legend = TRUE,
      
      silent = TRUE
    )
    
    # Ajustar título principal
    title_idx <- which(ph$gtable$layout$name == "title")
    
    if (length(title_idx) > 0) {
      ph$gtable$grobs[[title_idx]]$gp <- grid::gpar(
        fontsize = 7.5,
        fontface = "bold",
        col = "black"
      )
    }
    
    # Ajustar leyendas del heatmap y de anotaciones
    legend_idx <- grep("legend", ph$gtable$layout$name)
    
    if (length(legend_idx) > 0) {
      for (i in legend_idx) {
        ph$gtable$grobs[[i]] <- grid::editGrob(
          ph$gtable$grobs[[i]],
          gp = grid::gpar(fontsize = 5.2),
          grep = TRUE,
          global = TRUE
        )
      }
    }
    
    grid::grid.newpage()
    grid::grid.draw(ph$gtable)
    
    archivo_base <- paste0("Heatmap_", grupo_test, "_vs_", grupo_ref)
    
    guardar_pheatmap_tiff(
      ph = ph,
      archivo = file.path(COMP_DIR, paste0(archivo_base, ".tiff")),
      ancho_cm = 5.3,
      alto_cm = 7,
      dpi = 300
    )
    
    write.csv(
      sigs %>%
        filter(gene %in% genes_heat) %>%
        arrange(padj),
      file.path(
        COMP_DIR,
        paste0("Genes_usados_en_", archivo_base, ".csv")
      ),
      row.names = FALSE
    )
    
  } else {
    
    message(
      "No hay suficientes genes significativos para generar heatmap en ",
      grupo_test, " vs ", grupo_ref
    )
  }
  return(list(
    dds = dds_comp,
    res_raw = res,
    res = resLFC,
    sigs = sigs,
    muestras_usadas = muestras_usar,
    outdir = COMP_DIR,
    volcano = volcano,
    heatmap = ph
  ))
}

###############################################################################
# 1º Comparación: TREG_WT vs TH0_WT
###############################################################################
muestras_WT <- c(
  "TH0_LAT1WT2", "TH0_LAT1WT3", "TH0_LAT1WT4",
  "TREG_LAT1WT2", "TREG_LAT1WT3", "TREG_LAT1WT4")

res_tipo_cel <- comparacion(
  dds = dds,
  metadata = metadata,
  grupo_ref = "TH0_WT",
  grupo_test = "TREG_WT",
  muestras_usar = muestras_WT,
  titulo_plot = expression(Treg^WT ~ " vs " ~ Th0^WT))

nrow(res_tipo_cel$sigs)
sum(res_tipo_cel$sigs$log2FoldChange > 2)
sum(res_tipo_cel$sigs$log2FoldChange < -2)
summary(res_tipo_cel$res_raw)

tabla_tipo_cel <- res_tipo_cel$sigs %>%
  dplyr::arrange(padj) %>%
  dplyr::select(gene, baseMean, log2FoldChange, lfcSE, pvalue, padj) %>%
  preparar_tabla_excel(grupo_test = "TREG_WT", grupo_ref = "TH0_WT")

head(tabla_tipo_cel, 20)

###############################################################################
# 2º Comparación: TREG_KO vs TREG_WT
###############################################################################
muestras_TREG <- c(
  "TREG_LAT1WT2", "TREG_LAT1WT3", "TREG_LAT1WT4",
  "TREG_LAT1KO2", "TREG_LAT1KO3", "TREG_LAT1KO4")

res_TREG <- comparacion(
  dds = dds,
  metadata = metadata,
  grupo_ref = "TREG_WT",
  grupo_test = "TREG_KO",
  muestras_usar = muestras_TREG,
  titulo_plot = expression(Treg^KO ~ " vs " ~ Treg^WT))

nrow(res_TREG$sigs)
sum(res_TREG$sigs$log2FoldChange > 2)
sum(res_TREG$sigs$log2FoldChange < -2)
summary(res_TREG$res_raw)

tabla_TREG <- res_TREG$sigs %>%
  dplyr::arrange(padj) %>%
  dplyr::select(gene, baseMean, log2FoldChange, lfcSE, pvalue, padj) %>%
  preparar_tabla_excel(grupo_test = "TREG_KO", grupo_ref = "TREG_WT")

head(tabla_TREG, 20)

###############################################################################
# 3º Comparación: TH0_KO vs TH0_WT
###############################################################################
muestras_TH0 <- c(
  "TH0_LAT1WT2", "TH0_LAT1WT3", "TH0_LAT1WT4",
  "TH0_LAT1KO2", "TH0_LAT1KO3", "TH0_LAT1KO4")

res_TH0 <- comparacion(
  dds = dds,
  metadata = metadata,
  grupo_ref = "TH0_WT",
  grupo_test = "TH0_KO",
  muestras_usar = muestras_TH0,
  titulo_plot = expression(Th0^KO ~ " vs " ~ Th0^WT))

nrow(res_TH0$sigs)
sum(res_TH0$sigs$log2FoldChange > 2)
sum(res_TH0$sigs$log2FoldChange < -2)
summary(res_TH0$res_raw)

tabla_TH0 <- res_TH0$sigs %>%
  dplyr::arrange(padj) %>%
  dplyr::select(gene, baseMean, log2FoldChange, lfcSE, pvalue, padj) %>%
  preparar_tabla_excel(grupo_test = "TH0_KO", grupo_ref = "TH0_WT")

head(tabla_TH0, 20)


###############################################################################
# ANÁLISIS CON LOS RESULTADOS DE LAS COMPARACIONES
###############################################################################
ANALISIS_DIR <- file.path(OUTDIR, "ANALISIS_FINAL_LAT1")
dir.create(ANALISIS_DIR, showWarnings = FALSE, recursive = TRUE)

padj_cutoff <- 0.05
lfc_cutoff  <- 2

### 1. Cruzar genes DEGs basales con genes afectados por KO en Treg
# Genes diferencialmente expresados en TREG_WT vs TH0_WT: res_tipo_cel
# Genes afectados por KO de LAT1 en TREG: res_TREG
basal_afectados_por_KO_TREG <- res_tipo_cel$sigs %>%
  dplyr::inner_join(
    res_TREG$sigs,
    by = "gene",
    suffix = c("_TREG_WT_vs_TH0_WT", "_TREG_KO_vs_TREG_WT")) 

write.csv(
  basal_afectados_por_KO_TREG,
  file.path(ANALISIS_DIR, "genes_basal_afectados_por_KO_LAT1_en_TREG.csv"),
  row.names = FALSE)

write.xlsx(
  basal_afectados_por_KO_TREG,
  file = file.path(ANALISIS_DIR, "genes_basal_afectados_por_KO_LAT1_en_TREG.xlsx"),
  rowNames = FALSE)

# UPSET PLOT: GENES BASALES AFECTADOS POR KO DE LAT1 EN TREG
upset_basal_KO_TREG_df <- basal_afectados_por_KO_TREG %>%
  dplyr::mutate(
    `Elevado en Tregᵂᵀ basal` =
      log2FoldChange_TREG_WT_vs_TH0_WT > 0,
    
    `Elevado en Th0ᵂᵀ basal` =
      log2FoldChange_TREG_WT_vs_TH0_WT < 0,
    
    `Elevado en Tregᴷᴼ` =
      log2FoldChange_TREG_KO_vs_TREG_WT > 0,
    
    `Elevado en Tregᵂᵀ tras KO` =
      log2FoldChange_TREG_KO_vs_TREG_WT < 0
  )

sets_basal_KO_TREG <- c(
  "Elevado en Tregᵂᵀ basal",
  "Elevado en Th0ᵂᵀ basal",
  "Elevado en Tregᴷᴼ",
  "Elevado en Tregᵂᵀ tras KO"
)

p_upset_basal_KO_TREG <- upset(
  upset_basal_KO_TREG_df,
  intersect = sets_basal_KO_TREG,
  min_size = 0,
  width_ratio = 0.25,
  set_sizes = FALSE,
  base_annotations = list(
    "Genes" = intersection_size(
      counts = TRUE,
      text = list(size = 5, fontface = "bold")
    )
  )
) +
  ggtitle("Genes basales afectados por el KO de LAT1 en Treg") +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 15
    ),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold")
  )

print(p_upset_basal_KO_TREG)

ggsave(
  filename = file.path(ANALISIS_DIR, "Upset_genes_basal_afectados_por_KO_LAT1_en_TREG.png"),
  plot = p_upset_basal_KO_TREG,
  width = 26,
  height = 14,
  units = "cm",
  dpi = 600,
  bg = "white")

emf(
  file = file.path(ANALISIS_DIR, "Upset_genes_basal_afectados_por_KO_LAT1_en_TREG.emf"),
  width = 10,
  height = 6)

print(p_upset_basal_KO_TREG)
dev.off()


### 2. Cruzar genes DEGs basales con genes afectados por KO en TH0
# Genes diferencialmente expresados en TREG_WT vs TH0_WT: res_tipo_cel
# Genes afectados por KO de LAT1 en TH0: res_TH0

basal_afectados_por_KO_TH0 <- res_tipo_cel$sigs %>%
  dplyr::inner_join(
    res_TH0$sigs,
    by = "gene",
    suffix = c("_TREG_WT_vs_TH0_WT", "_TH0_KO_vs_TH0_WT")
  )

write.csv(
  basal_afectados_por_KO_TH0,
  file.path(ANALISIS_DIR, "genes_basal_afectados_por_KO_LAT1_en_TH0.csv"),
  row.names = FALSE)

write.xlsx(
  basal_afectados_por_KO_TH0,
  file = file.path(ANALISIS_DIR, "genes_basal_afectados_por_KO_LAT1_en_TH0.xlsx"),
  rowNames = FALSE)

# UPSET PLOT: GENES BASALES AFECTADOS POR KO DE LAT1 EN TH0
upset_basal_KO_TH0_df <- basal_afectados_por_KO_TH0 %>%
  dplyr::mutate(
    `Elevado en Tregᵂᵀ basal` =
      log2FoldChange_TREG_WT_vs_TH0_WT > 0,
    
    `Elevado en Th0ᵂᵀ basal` =
      log2FoldChange_TREG_WT_vs_TH0_WT < 0,
    
    `Elevado en Th0ᴷᴼ` =
      log2FoldChange_TH0_KO_vs_TH0_WT > 0,
    
    `Elevado en Th0ᵂᵀ tras KO` =
      log2FoldChange_TH0_KO_vs_TH0_WT < 0
  )

sets_basal_KO_TH0 <- c(
  "Elevado en Tregᵂᵀ basal",
  "Elevado en Th0ᵂᵀ basal",
  "Elevado en Th0ᴷᴼ",
  "Elevado en Th0ᵂᵀ tras KO"
)


p_upset_basal_KO_TH0 <- upset(
  upset_basal_KO_TH0_df,
  intersect = sets_basal_KO_TH0,
  min_size = 0,
  width_ratio = 0.25,
  set_sizes = FALSE,
  base_annotations = list(
    "Genes" = intersection_size(
      counts = TRUE,
      text = list(size = 5, fontface = "bold")
    )
  )
) +
  ggtitle("Genes basales afectados por el KO de LAT1 en Th0") +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 15
    ),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold")
  )

print(p_upset_basal_KO_TH0)

ggsave(
  filename = file.path(ANALISIS_DIR, "Upset_genes_basal_afectados_por_KO_LAT1_en_TH0.png"),
  plot = p_upset_basal_KO_TH0,
  width = 26,
  height = 14,
  units = "cm",
  dpi = 600,
  bg = "white")

emf(
  file = file.path(ANALISIS_DIR, "Upset_genes_basal_afectados_por_KO_LAT1_en_TH0.emf"),
  width = 10,
  height = 6)

print(p_upset_basal_KO_TH0)
dev.off()


### 3. Genes globalmente asociados a LAT1
# Son genes que cambian con KO de LAT1 en TREG Y en Th0

genes_LAT1_globales <- res_TREG$sigs %>%
  dplyr::inner_join(
    res_TH0$sigs,
    by = "gene",
    suffix = c("_TREG_KO_vs_TREG_WT", "_TH0_KO_vs_TH0_WT")
  ) 

write.csv(
  genes_LAT1_globales,
  file.path(ANALISIS_DIR, "genes_globalmente_asociados_a_LAT1.csv"),
  row.names = FALSE)

write.xlsx(
  genes_LAT1_globales,
  file = file.path(ANALISIS_DIR, "genes_globalmente_asociados_a_LAT1.xlsx"),
  rowNames = FALSE)

# HEATMAP DE LOS GENES GLOBALMENTE ASOCIADOS A LAT1
genes_globales_LAT1 <- unique(genes_LAT1_globales$gene)

# Usar rlog del objeto completo ya generado
# Mejor usar dds_final porque ya está ajustado con DESeq
rld_global <- rlog(dds_final, blind = TRUE)
rld_mat_global <- assay(rld_global)

# Quedarse solo con genes presentes en la matriz
genes_globales_LAT1 <- genes_globales_LAT1[
  genes_globales_LAT1 %in% rownames(rld_mat_global)
]

cat("\nGenes encontrados en matriz rlog:\n")
print(length(genes_globales_LAT1))

# Orden fijo de muestras
orden_muestras_global <- c(
  "TH0_LAT1WT2", "TH0_LAT1WT3", "TH0_LAT1WT4",
  "TH0_LAT1KO2", "TH0_LAT1KO3", "TH0_LAT1KO4",
  "TREG_LAT1WT2", "TREG_LAT1WT3", "TREG_LAT1WT4",
  "TREG_LAT1KO2", "TREG_LAT1KO3", "TREG_LAT1KO4"
)

orden_muestras_global <- orden_muestras_global[
  orden_muestras_global %in% colnames(rld_mat_global)
]

# Matriz del heatmap
mat_global <- rld_mat_global[
  genes_globales_LAT1,
  orden_muestras_global,
  drop = FALSE
]

# Z-score por gen
mat_global_z <- t(scale(t(mat_global)))
mat_global_z[is.na(mat_global_z)] <- 0

# Anotación de columnas con etiquetas
ann_global <- metadata[orden_muestras_global, c("Condition_label", "Replica"), drop = FALSE]
rownames(ann_global) <- orden_muestras_global

ann_global$Condition_label <- droplevels(factor(ann_global$Condition_label))
ann_global$Replica <- droplevels(factor(ann_global$Replica))

# Cambiar nombres para que salgan en español en la leyenda
colnames(ann_global) <- c("Condición", "Réplica")

# Colores
ann_colors_global <- list(
  Condición = c(
    "Th0ᵂᵀ"  = "#005b96",
    "Th0ᴷᴼ"  = "#83ABC0",
    "Tregᵂᵀ" = "#ff5282",
    "Tregᴷᴼ" = "#ffb8cc"
  ),
  Réplica = c(
    `2` = "grey30",
    `3` = "grey60",
    `4` = "grey80"
  )
)

# Crear heatmap
ph_global_LAT1 <- pheatmap(
  mat_global_z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = ann_global,
  annotation_colors = ann_colors_global,
  color = colorRampPalette(c("#440154FF", "white", "#ffa100"))(100),
  main = "Genes globalmente asociados a SLC7A5",
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize = 13,        # tamaño general
  fontsize_row = 13,    # genes
  fontsize_col = 12,    # columnas, aunque están ocultas
  fontsize_number = 12,
  angle_col = 45,
  border_color = NA,
  silent = TRUE
)

title_idx <- which(ph_global_LAT1$gtable$layout$name == "title")

if (length(title_idx) > 0) {
  ph_global_LAT1$gtable$grobs[[title_idx]]$gp <- grid::gpar(
    fontsize = 18,
    fontface = "bold"
  )
}

grid::grid.newpage()
grid::grid.draw(ph_global_LAT1$gtable)

png(
  filename = file.path(ANALISIS_DIR, "Heatmap_genes_globalmente_asociados_LAT1.png"),
  width = 3200,
  height = 3000,
  res = 300
)

grid::grid.newpage()
grid::grid.draw(ph_global_LAT1$gtable)

dev.off()

emf(
  file = file.path(ANALISIS_DIR, "Heatmap_genes_globalmente_asociados_LAT1.emf"),
  width = 11,
  height = 10
)

grid::grid.newpage()
grid::grid.draw(ph_global_LAT1$gtable)

dev.off()

# Resumen numérico

resumen_ANALISIS <- data.frame(
  categoria = c(
    "Genes DE TREG_WT_vs_TH0_WT",
    "Genes DE TREG_KO_vs_TREG_WT",
    "Genes basales afectados por KO LAT1 en TREG",
    "Genes DE TH0_KO_vs_TH0_WT",
    "Genes basales afectados por KO LAT1 en TH0",
    "Genes globalmente asociados a LAT1"
  ),
  n_genes = c(
    nrow(res_tipo_cel$sigs),
    nrow(res_TREG$sigs),
    nrow(basal_afectados_por_KO_TREG),
    nrow(res_TH0$sigs),
    nrow(basal_afectados_por_KO_TH0),
    nrow(genes_LAT1_globales)
  )
)

write.csv(
  resumen_ANALISIS,
  file.path(ANALISIS_DIR, "resumen_numerico_ANALISIS_TFM_LAT1.csv"),
  row.names = FALSE)

write.xlsx(
  resumen_ANALISIS,
  file = file.path(ANALISIS_DIR, "resumen_numerico_ANALISIS_TFM_LAT1.xlsx"),
  rowNames = FALSE)

print(resumen_ANALISIS)

###############################################################################
# FUNCIÓN PARA ORDENAR CRUCES Y DEJAR SOLO DATOS CLAVE
###############################################################################
ordenar_cruce_por_direccion <- function(tabla,
                                        comp_a, test_a, ref_a,
                                        comp_b, test_b, ref_b,
                                        nombre_archivo,
                                        outdir = ANALISIS_DIR) {
  
  # Nombres de columnas de cada comparación
  col_lfc_a    <- paste0("log2FoldChange_", comp_a)
  col_pvalue_a <- paste0("pvalue_", comp_a)
  col_padj_a   <- paste0("padj_", comp_a)
  
  col_lfc_b    <- paste0("log2FoldChange_", comp_b)
  col_pvalue_b <- paste0("pvalue_", comp_b)
  col_padj_b   <- paste0("padj_", comp_b)
  
  # Nombres de columnas nuevas de interpretación
  col_dir_a <- paste0("direccion_", comp_a)
  col_dir_b <- paste0("direccion_", comp_b)
  
  tabla_ordenada <- tabla %>%
    mutate(
      !!col_dir_a := case_when(
        .data[[col_lfc_a]] > 0 ~ paste0("Elevado_en_", test_a),
        .data[[col_lfc_a]] < 0 ~ paste0("Elevado_en_", ref_a),
        TRUE ~ "Sin_cambio"
      ),
      
      !!col_dir_b := case_when(
        .data[[col_lfc_b]] > 0 ~ paste0("Elevado_en_", test_b),
        .data[[col_lfc_b]] < 0 ~ paste0("Elevado_en_", ref_b),
        TRUE ~ "Sin_cambio"
      ),
      
      grupo_interpretacion = paste0(
        .data[[col_dir_a]],
        " | ",
        .data[[col_dir_b]]
      )
    )
  
  # Orden lógico de los grupos
  orden_grupos <- c(
    paste0("Elevado_en_", test_a, " | ", "Elevado_en_", test_b),
    paste0("Elevado_en_", test_a, " | ", "Elevado_en_", ref_b),
    paste0("Elevado_en_", ref_a,  " | ", "Elevado_en_", test_b),
    paste0("Elevado_en_", ref_a,  " | ", "Elevado_en_", ref_b)
  )
  
  tabla_ordenada <- tabla_ordenada %>%
    dplyr::mutate(
      grupo_interpretacion = factor(
        grupo_interpretacion,
        levels = orden_grupos
      )
    ) %>%
    dplyr::arrange(
      grupo_interpretacion,
      .data[[col_padj_a]],
      .data[[col_padj_b]]
    ) %>%
    dplyr::select(
      gene,
      
      !!paste0("log2FC_", comp_a) := dplyr::all_of(col_lfc_a),
      !!paste0("pvalue_", comp_a) := dplyr::all_of(col_pvalue_a),
      !!paste0("padj_", comp_a) := dplyr::all_of(col_padj_a),
      
      !!paste0("log2FC_", comp_b) := dplyr::all_of(col_lfc_b),
      !!paste0("pvalue_", comp_b) := dplyr::all_of(col_pvalue_b),
      !!paste0("padj_", comp_b) := dplyr::all_of(col_padj_b),
      
      dplyr::all_of(col_dir_a),
      dplyr::all_of(col_dir_b),
      grupo_interpretacion
    )
  
  # Guardar CSV
  write.csv(
    tabla_ordenada,
    file.path(outdir, paste0(nombre_archivo, ".csv")),
    row.names = FALSE)
  
  # Guardar Excel
  write.xlsx(
    tabla_ordenada,
    file = file.path(outdir, paste0(nombre_archivo, ".xlsx")),
    rowNames = FALSE)
  
  return(tabla_ordenada)
}

# Basal TREG_WT vs TH0_WT cruzado con KO en TREG
basal_KO_TREG_ordenado <- ordenar_cruce_por_direccion(
  tabla = basal_afectados_por_KO_TREG,
  
  comp_a = "TREG_WT_vs_TH0_WT",
  test_a = "TREG_WT",
  ref_a  = "TH0_WT",
  
  comp_b = "TREG_KO_vs_TREG_WT",
  test_b = "TREG_KO",
  ref_b  = "TREG_WT",
  
  nombre_archivo = "ORDENADOS_genes_basal_afectados_por_KO_LAT1_en_TREG")

# Basal TREG_WT vs TH0_WT cruzado con KO en TH0
basal_KO_TH0_ordenado <- ordenar_cruce_por_direccion(
  tabla = basal_afectados_por_KO_TH0,
  
  comp_a = "TREG_WT_vs_TH0_WT",
  test_a = "TREG_WT",
  ref_a  = "TH0_WT",
  
  comp_b = "TH0_KO_vs_TH0_WT",
  test_b = "TH0_KO",
  ref_b  = "TH0_WT",
  
  nombre_archivo = "ORDENADOS_genes_basal_afectados_por_KO_LAT1_en_TH0")

# Genes globalmente asociados a LAT1: KO en TREG cruzado con KO en TH0
LAT1_globales_ordenados <- ordenar_cruce_por_direccion(
  tabla = genes_LAT1_globales,
  
  comp_a = "TREG_KO_vs_TREG_WT",
  test_a = "TREG_KO",
  ref_a  = "TREG_WT",
  
  comp_b = "TH0_KO_vs_TH0_WT",
  test_b = "TH0_KO",
  ref_b  = "TH0_WT",
  
  nombre_archivo = "ORDENADOS_genes_globalmente_asociados_a_LAT1")

###############################################################################
# TABLA MAESTRA: CUENTAS NORMALIZADAS + LOG2FC, PVALUE Y PADJ
# DE LAS TRES COMPARACIONES
###############################################################################
TABLA_MAESTRA_DIR <- file.path(OUTDIR, "Tabla_maestra_genes")
dir.create(TABLA_MAESTRA_DIR, showWarnings = FALSE, recursive = TRUE)

# Crear tabla con cuentas normalizadas de TODAS las muestras
tabla_cuentas_normalizadas <- as.data.frame(normalized_counts) %>%
  tibble::rownames_to_column("gene")

# Función para extraer log2FC, pvalue y padj de cada comparación
extraer_resultados_comparacion <- function(res_obj, nombre_comparacion) {
  
  tabla <- res_obj$res %>%
    as.data.frame() %>%
    dplyr::mutate(gene = as.character(gene)) %>%
    dplyr::select(
      gene,
      log2FoldChange,
      pvalue,
      padj
    )
  
  colnames(tabla) <- c(
    "gene",
    paste0("log2FC_", nombre_comparacion),
    paste0("pvalue_", nombre_comparacion),
    paste0("padj_", nombre_comparacion)
  )
  
  return(tabla)
}

# Extraer resultados de las tres comparaciones

# Comparación basal: TREG_WT vs TH0_WT
tabla_TREG_WT_vs_TH0_WT <- extraer_resultados_comparacion(
  res_obj = res_tipo_cel,
  nombre_comparacion = "TREG_WT_vs_TH0_WT")

# Comparación KO en Treg: TREG_KO vs TREG_WT
tabla_TREG_KO_vs_TREG_WT <- extraer_resultados_comparacion(
  res_obj = res_TREG,
  nombre_comparacion = "TREG_KO_vs_TREG_WT")

# Comparación KO en Th0: TH0_KO vs TH0_WT
tabla_TH0_KO_vs_TH0_WT <- extraer_resultados_comparacion(
  res_obj = res_TH0,
  nombre_comparacion = "TH0_KO_vs_TH0_WT")

# Unir todo en una sola tabla
tabla_maestra_genes <- tabla_cuentas_normalizadas %>%
  dplyr::left_join(tabla_TREG_WT_vs_TH0_WT,  by = "gene") %>%
  dplyr::left_join(tabla_TREG_KO_vs_TREG_WT, by = "gene") %>%
  dplyr::left_join(tabla_TH0_KO_vs_TH0_WT,   by = "gene")

# Agregar interpretación de dirección para cada comparación

tabla_maestra_genes <- tabla_maestra_genes %>%
  mutate(
    direccion_TREG_WT_vs_TH0_WT = case_when(
      !is.na(log2FC_TREG_WT_vs_TH0_WT) & log2FC_TREG_WT_vs_TH0_WT > 0 ~ "Mayor_en_TREG_WT",
      !is.na(log2FC_TREG_WT_vs_TH0_WT) & log2FC_TREG_WT_vs_TH0_WT < 0 ~ "Mayor_en_TH0_WT",
      TRUE ~ "Sin_direccion"
    ),
    
    direccion_TREG_KO_vs_TREG_WT = case_when(
      !is.na(log2FC_TREG_KO_vs_TREG_WT) & log2FC_TREG_KO_vs_TREG_WT > 0 ~ "Mayor_en_TREG_KO",
      !is.na(log2FC_TREG_KO_vs_TREG_WT) & log2FC_TREG_KO_vs_TREG_WT < 0 ~ "Mayor_en_TREG_WT",
      TRUE ~ "Sin_direccion"
    ),
    
    direccion_TH0_KO_vs_TH0_WT = case_when(
      !is.na(log2FC_TH0_KO_vs_TH0_WT) & log2FC_TH0_KO_vs_TH0_WT > 0 ~ "Mayor_en_TH0_KO",
      !is.na(log2FC_TH0_KO_vs_TH0_WT) & log2FC_TH0_KO_vs_TH0_WT < 0 ~ "Mayor_en_TH0_WT",
      TRUE ~ "Sin_direccion"
    )
  )


# Guardar tabla COMPLETA (incluye ceros)
write.csv(
  tabla_maestra_genes,
  file = file.path(TABLA_MAESTRA_DIR, "tabla_maestra_genes_normalized_counts_DESeq2.csv"),
  row.names = FALSE)

write.xlsx(
  tabla_maestra_genes,
  file = file.path(TABLA_MAESTRA_DIR, "tabla_maestra_genes_normalized_counts_DESeq2.xlsx"),
  rowNames = FALSE)


cat("\nTabla maestra generada correctamente.\n")
cat("Archivos guardados en:\n")
print(TABLA_MAESTRA_DIR)

cat("\nNúmero total de genes incluidos:\n")
print(nrow(tabla_maestra_genes))

# TABLA MAESTRA LIMPIA: eliminar genes con 0 cuentas en TODAS las muestras

# Identificar columnas de cuentas normalizadas
# Son las columnas de muestras, es decir, todas menos gene y columnas de resultados
columnas_cuentas <- colnames(normalized_counts)

# Crear tabla limpia: se quedan genes donde al menos una muestra tiene cuenta > 0
tabla_maestra_genes_limpia <- tabla_maestra_genes %>%
  filter(
    rowSums(across(all_of(columnas_cuentas), ~ .x > 0), na.rm = TRUE) > 0
  )

# Guardar CSV limpio
write.csv(
  tabla_maestra_genes_limpia,
  file = file.path(TABLA_MAESTRA_DIR, "tabla_maestra_genes_normalized_counts_DESeq2_LIMPIA_sin_ceros.csv"),
  row.names = FALSE)

# Guardar Excel limpio
write.xlsx(
  tabla_maestra_genes_limpia,
  file = file.path(TABLA_MAESTRA_DIR, "tabla_maestra_genes_normalized_counts_DESeq2_LIMPIA_sin_ceros.xlsx"),
  rowNames = FALSE)

cat("\nTabla maestra limpia generada correctamente.\n")
cat("Genes en tabla original:\n")
print(nrow(tabla_maestra_genes))

cat("\nGenes en tabla limpia sin genes con todas las cuentas en 0:\n")
print(nrow(tabla_maestra_genes_limpia))

cat("\nGenes eliminados:\n")
print(nrow(tabla_maestra_genes) - nrow(tabla_maestra_genes_limpia))

###############################################################################
# ANOTACIÓN Mus musculus
###############################################################################
library(biomaRt)

mouse_mart <- useEnsembl(
  biomart = "genes",
  dataset = "mmusculus_gene_ensembl")

anotar_mouse <- function(tabla, nombre_archivo, outdir) {
  
  annotations <- getBM(
    attributes = c(
      "external_gene_name",
      "ensembl_gene_id",
      "description",
      "gene_biotype",
      "chromosome_name",
      "start_position",
      "end_position",
      "mgi_symbol",
      "mgi_id",
      "entrezgene_id"
    ),
    filters = "external_gene_name",
    values = tabla$gene,
    mart = mouse_mart
  )
  
  tabla_annotated <- left_join(
    tabla,
    annotations,
    by = c("gene" = "external_gene_name")
  )
  
  write.csv(
    tabla_annotated,
    file.path(outdir, paste0(nombre_archivo, ".csv")),
    row.names = FALSE
  )
  return(tabla_annotated)
}


### ANOTACIONES GENERALES DE LAS 3 COMPARACIONES
#Crear carpeta
ANOT_GENERAL_DIR <- file.path(OUTDIR, "Anotaciones_generales")
dir.create(ANOT_GENERAL_DIR, showWarnings = FALSE, recursive = TRUE)

#Anotar TH0_KO vs TH0_WT
tabla_TH0_annotated <- anotar_mouse(
  tabla_TH0,
  "Tabla_TH0_KO_vs_TH0_WT_annotated",
  outdir = ANOT_GENERAL_DIR)

#Anotar TREG_KO vs TREG_WT
tabla_TREG_annotated <- anotar_mouse(
  tabla_TREG,
  "Tabla_TREG_KO_vs_TREG_WT_annotated",
  outdir = ANOT_GENERAL_DIR)

#Anotar TREG WT vs TH0_WT
tabla_tipo_cel_annotated <- anotar_mouse(
  tabla_tipo_cel,
  "Tabla_TREG_WT_vs_TH0_WT_annotated",
  outdir = ANOT_GENERAL_DIR)

### ANOTACIONES DEL ANÁLISIS FINAL
#Crear carpeta si no existe
ANALISIS_FINAL_LAT1_DIR <- file.path(OUTDIR, "ANALISIS_FINAL_LAT1")
dir.create(ANALISIS_FINAL_LAT1_DIR, showWarnings = FALSE, recursive = TRUE)

# 1. Genes basales TREG_WT vs TH0_WT afectados por KO LAT1 en TREG
basal_afectados_por_KO_LAT1_en_TREG_annotated <- anotar_mouse(
  tabla = basal_afectados_por_KO_TREG,
  nombre_archivo = "genes_basal_afectados_por_KO_LAT1_en_TREG_annotated",
  outdir = ANALISIS_FINAL_LAT1_DIR)

# 2. Genes basales TREG_WT vs TH0_WT afectados por KO LAT1 en TH0
basal_afectados_por_KO_LAT1_en_TH0_annotated <- anotar_mouse(
  tabla = basal_afectados_por_KO_TH0,
  nombre_archivo = "genes_basal_afectados_por_KO_LAT1_en_TH0_annotated",
  outdir = ANALISIS_FINAL_LAT1_DIR)

# 3. Genes globalmente asociados a LAT1
genes_globalmente_asociados_a_LAT1_annotated <- anotar_mouse(
  tabla = genes_LAT1_globales,
  nombre_archivo = "genes_globalmente_asociados_a_LAT1_annotated",
  outdir = ANALISIS_FINAL_LAT1_DIR)

############################################################
#### GO + rrvgo
############################################################
GO_DIR <- file.path(OUTDIR, "GO_enrichment")
dir.create(GO_DIR, showWarnings = FALSE, recursive = TRUE)

#### Función para preparar genes DEGs
preparar_genes_GO <- function(res,
                              nombre_comparacion,
                              padj_cutoff = 0.05,
                              log2fc_cutoff = 2) {
  
  # Convertir resultados DESeq2 a data.frame
  res_df <- as.data.frame(res)
  
  # Solo crear columna gene si NO existe
  if (!"gene" %in% colnames(res_df)) {
    res_df$gene <- rownames(res_df)
  }
  
  # Eliminar genes sin padj
  res_df <- res_df %>%
    filter(!is.na(padj))
  
  # Filtrar DEGs según criterio (padj y log2FC) (Como res$sigs ya está filtrado, esto solo mantiene coherencia)
  degs <- res_df %>%
    filter(
      padj < padj_cutoff,
      abs(log2FoldChange) > log2fc_cutoff
    )
  
  # Separar up y down si después quieres analizarlos aparte
  degs_up <- degs %>%
    filter(log2FoldChange > log2fc_cutoff)
  
  degs_down <- degs %>%
    filter(log2FoldChange < -log2fc_cutoff)
  
  # Crear carpeta específica para esta comparación
  COMP_DEG_DIR <- file.path(GO_DIR, nombre_comparacion)
  dir.create(COMP_DEG_DIR, showWarnings = FALSE, recursive = TRUE)
  
  # Guardar tablas de genes usados: CSV + XLSX
  write.csv(
    degs,
    file.path(COMP_DEG_DIR, paste0("DEGs_usados_GO_", nombre_comparacion, "_all.csv")),
    row.names = FALSE)
  
  write.xlsx(
    degs,
    file = file.path(COMP_DEG_DIR, paste0("DEGs_usados_GO_", nombre_comparacion, "_all.xlsx")),
    rowNames = FALSE)
  
  write.csv(
    degs_up,
    file.path(COMP_DEG_DIR, paste0("DEGs_usados_GO_", nombre_comparacion, "_up.csv")),
    row.names = FALSE)
  
  write.xlsx(
    degs_up,
    file = file.path(COMP_DEG_DIR, paste0("DEGs_usados_GO_", nombre_comparacion, "_up.xlsx")),
    rowNames = FALSE)
  
  write.csv(
    degs_down,
    file.path(COMP_DEG_DIR, paste0("DEGs_usados_GO_", nombre_comparacion, "_down.csv")),
    row.names = FALSE)
  
  write.xlsx(
    degs_down,
    file = file.path(COMP_DEG_DIR, paste0("DEGs_usados_GO_", nombre_comparacion, "_down.xlsx")),
    rowNames = FALSE)
  
  return(list(
    all = degs,
    up = degs_up,
    down = degs_down
  ))
}

#### Función principal para GO + plots + rrvgo
hacer_GO_rrvgo <- function(deg_table,
                           nombre_comparacion,
                           tipo = "all",
                           ontologia_rrvgo = "BP",
                           show_cat_dotplot = 25,
                           show_cat_cnet = 20,
                           titulo_comparacion = NULL) {
  
  message("Analizando: ", nombre_comparacion, " - ", tipo)
  
  #### Crear carpeta específica para esta comparación y tipo
  COMP_DIR <- file.path(GO_DIR, paste0(nombre_comparacion, "_", tipo))
  dir.create(COMP_DIR, showWarnings = FALSE, recursive = TRUE)
  
  crear_titulo_GO <- function(prefijo) {
    if (is.null(titulo_comparacion)) {
      bquote(bold(.(prefijo) ~ "-" ~ .(nombre_comparacion) ~ "-" ~ .(tipo)))
    } else {
      bquote(bold(.(prefijo) ~ "-" ~ .(titulo_comparacion) ~ "-" ~ .(tipo)))
    }
  }
  
  # Si no hay suficientes genes, cortar
  if (nrow(deg_table) < 5) {
    message("Muy pocos genes para GO en: ", nombre_comparacion, " - ", tipo)
    return(NULL)
  }
  
  #### Convertir de SYMBOL a ENTREZID (necesario para clusterProfiler)
  gene_map <- bitr(
    deg_table$gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )
  
  # Unir los ENTREZID a la tabla original
  deg_mapped <- dplyr::inner_join(
    deg_table,
    gene_map,
    by = c("gene" = "SYMBOL")
  )
  
  # Quitar duplicados de ENTREZID
  entrez_genes <- unique(deg_mapped$ENTREZID)
  
  if (length(entrez_genes) < 5) {
    message("Muy pocos genes mapeados a ENTREZID en: ", nombre_comparacion, " - ", tipo)
    return(NULL)
  }
  
  # Guardar genes mapeados
  write.csv(
    deg_mapped,
    file.path(COMP_DIR, paste0("genes_mapeados_", nombre_comparacion, "_", tipo, ".csv")),
    row.names = FALSE)
  
  write.xlsx(
    deg_mapped,
    file = file.path(COMP_DIR, paste0("genes_mapeados_", nombre_comparacion, "_", tipo, ".xlsx")),
    rowNames = FALSE)
  
  #### Enriquecimiento GO: buscar si los DEGs están enriquecidos en términos GO
  engo <- enrichGO(
    gene = entrez_genes,
    OrgDb = org.Mm.eg.db,
    keyType = "ENTREZID",
    ont = "ALL",             #analiza las 3 categorias: Biological Process, Molecular Function y Cellular Component
    pAdjustMethod = "fdr",
    pvalueCutoff = 0.05
  )
  
  # Si no hay términos enriquecidos, cortar
  if (is.null(engo) || nrow(as.data.frame(engo)) == 0) {
    message("No hay términos GO enriquecidos en: ", nombre_comparacion, " - ", tipo)
    return(NULL)
  }
  
  #### Pasar ENTREZID a nombres de genes legibles
  engo_readable <- setReadable(
    engo,
    OrgDb = org.Mm.eg.db,
    keyType = "ENTREZID"
  )
  
  # Ordenar resultados GO por significancia ajustada
  # Menor p.adjust = más significativo
  engo_readable@result <- engo_readable@result %>%
    arrange(p.adjust)
  
  engo_df <- as.data.frame(engo_readable)
  
  # Guardar resultados GO
  write.csv(
    engo_df,
    file.path(COMP_DIR, paste0("GO_", nombre_comparacion, "_", tipo, ".csv")),
    row.names = FALSE)
  
  write.xlsx(
    engo_df,
    file = file.path(COMP_DIR, paste0("GO_", nombre_comparacion, "_", tipo, ".xlsx")),
    rowNames = FALSE)
  
  #### Dotplot (ver términos GO enriquecidos)
  p_dot <- enrichplot::dotplot(
    engo_readable,
    showCategory = min(12, nrow(as.data.frame(engo_readable))),  # si quieres, puedes volver a 15
    title = paste0("GO enrichment ", nombre_comparacion, " - ", tipo),
    font.size = 6.2
  ) +
    scale_y_discrete(
      labels = function(x) stringr::str_wrap(x, width = 24)
    ) +
    scale_size_continuous(
      range = c(1.4, 3.2)
    ) +
    scale_colour_continuous(
      name = "p.adjust",
      breaks = scales::pretty_breaks(n = 3),
      labels = function(x) format(x, scientific = TRUE, digits = 1)
    ) +
    theme_bw(base_size = 6.8) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 8.8,
        colour = "black"
      ),
      
      axis.title.x = element_text(
        face = "bold",
        size = 7.2,
        colour = "black",
        margin = margin(t = 3)
      ),
      axis.title.y = element_blank(),
      
      axis.text.x = element_text(
        size = 5.8,
        colour = "black",
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = element_text(
        size = 5.5,
        colour = "black",
        lineheight = 0.84
      ),
      
      # Leyendas a la derecha, compactas
      legend.position = "right",
      legend.box = "vertical",
      legend.direction = "vertical",
      
      legend.title = element_text(
        size = 5.2,
        face = "bold",
        colour = "black"
      ),
      legend.text = element_text(
        size = 4.6,
        colour = "black"
      ),
      legend.key.size = unit(0.18, "cm"),
      legend.spacing.y = unit(0.03, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      
      panel.grid.major = element_line(
        linewidth = 0.18,
        colour = "grey85"
      ),
      panel.grid.minor = element_blank(),
      
      plot.margin = grid::unit(c(3, 2, 3, 2), "mm")
    ) +
    guides(
      colour = guide_colorbar(
        title = "p.adjust",
        title.position = "top",
        label.position = "right",
        title.theme = element_text(size = 5, face = "bold"),
        label.theme = element_text(size = 4.3),
        barheight = unit(1.6, "cm"),
        barwidth = unit(0.16, "cm"),
        order = 1
      ),
      size = guide_legend(
        title = "Nº genes",
        title.theme = element_text(size = 5, face = "bold"),
        label.theme = element_text(size = 4.5),
        override.aes = list(size = 1.8),
        ncol = 1,
        order = 2
      )
    )
  
  print(p_dot)
  
  guardar_tiff(
    plot = p_dot,
    archivo = file.path(COMP_DIR, paste0("dotplot_GO_", nombre_comparacion, "_", tipo, ".tiff")),
    ancho_cm = 8,
    alto_cm = 12,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(COMP_DIR, paste0("dotplot_GO_", nombre_comparacion, "_", tipo, ".png")),
    plot = p_dot,
    width = 7.5,
    height = 15,
    units = "cm",
    dpi = 300,
    bg = "white"
  )
  
  emf(
    file = file.path(COMP_DIR, paste0("dotplot_GO_", nombre_comparacion, "_", tipo, ".emf")),
    width = 8.5 / 2.54,
    height = 12 / 2.54
  )
  print(p_dot)
  dev.off()

  
  #### Cnetplot (conecta términos GO con los genes que participan en cada término)
  try({
    
    n_terms_GO <- nrow(engo_readable@result)
    show_cat_cnet_real <- min(8, n_terms_GO)   # cambiar a más términos para graficar aquí
    
    p_cnet_10 <- cnetplot(
      engo_readable,
      showCategory = show_cat_cnet_real,
      node_label = "none",
      size_item = 0.9,
      size_category = 4,
      color_category = "#4E79A7",
      color_item = "#F28E2B"
    ) +
      geom_cnet_label(
        node_label = "item",
        size = 3.8,
        color = "#5A5A5A",
        fontface = "bold",
        repel = TRUE
      ) +
      geom_cnet_label(
        node_label = "category",
        size = 5.5,
        color = "#003B73",
        fontface = "bold",
        repel = TRUE
      ) +
      ggtitle(crear_titulo_GO("Red gen-término GO")) +
      theme_void() +
      theme(
        plot.title = element_text(
          size = 12,
          face = "bold",
          hjust = 0.5,
          color = "grey15"
        ),
        plot.margin = margin(6, 6, 6, 6),
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.title = element_text(
          size = 8,
          face = "bold"
        ),
        legend.text = element_text(
          size = 7
        ),
        legend.key.size = unit(0.45, "cm")
      ) +
      guides(
        size = guide_legend(
          title = "Nº de genes",
          title.position = "top",
          override.aes = list(size = 4),
          nrow = 1
        )
      )
    
    print(p_cnet_10)
    
    # Guardar PNG
    ggsave(
      filename = file.path(COMP_DIR, paste0("cnetplot_GO_TOP10_", nombre_comparacion, "_", tipo, ".png")),
      plot = p_cnet_10,
      width = 14,
      height = 12,
      units = "cm",
      dpi = 600,
      bg = "white"
    )
    
    # Guardar EMF
    emf(
      file = file.path(COMP_DIR, paste0("cnetplot_GO_TOP10_", nombre_comparacion, "_", tipo, ".emf")),
      width = 5.5,
      height = 4.7
    )
    print(p_cnet_10)
    dev.off()
    
    # Guardar TIFF
    guardar_tiff(
      plot = p_cnet_10,
      archivo = file.path(COMP_DIR, paste0("cnetplot_GO_TOP10_", nombre_comparacion, "_", tipo, ".tiff")),
      ancho_cm = 14,
      alto_cm = 12,
      dpi = 300
    )
    
  }, silent = FALSE)
  
  #### rrvgo para reducir términos GO redundantes
  engo_bp <- enrichGO(
    gene = entrez_genes,
    OrgDb = org.Mm.eg.db,
    keyType = "ENTREZID",
    ont = ontologia_rrvgo,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = FALSE
  )
  
  if (!is.null(engo_bp) && nrow(as.data.frame(engo_bp)) > 1) {
    
    enrich_data <- as.data.frame(engo_bp)
    
    # Guardar GO BP usado para rrvgo
    write.csv(
      enrich_data,
      file.path(COMP_DIR, paste0("GO_BP_usado_para_rrvgo_", nombre_comparacion, "_", tipo, ".csv")),
      row.names = FALSE
    )
    
    write.xlsx(
      enrich_data,
      file = file.path(COMP_DIR, paste0("GO_BP_usado_para_rrvgo_", nombre_comparacion, "_", tipo, ".xlsx")),
      rowNames = FALSE
    )
    
    # Los scores suelen ser -log10(p.adjust)
    scores <- setNames(
      -log10(enrich_data$p.adjust),
      enrich_data$ID
    )
    
    archivo_simMatrix <- file.path(
      COMP_DIR,
      paste0("simMatrix_", nombre_comparacion, "_", tipo, ".rds")
    )
    
    if (file.exists(archivo_simMatrix)) {
      
      cat("Cargando simMatrix guardada...\n")
      simMatrix <- readRDS(archivo_simMatrix)
      
    } else {
      
      cat("Calculando simMatrix completa...\n")
      print(Sys.time())
      
      simMatrix <- calculateSimMatrix(
        enrich_data$ID,
        orgdb = "org.Mm.eg.db",
        ont = ontologia_rrvgo,
        method = "Rel",
        keytype = "ENTREZID",
        semdata = GOSemSim::godata(
          annoDb = "org.Mm.eg.db",
          ont = "BP",
          keytype = "ENTREZID"
        )
      )
      
      saveRDS(simMatrix, archivo_simMatrix)
      
      cat("simMatrix terminada:\n")
      print(Sys.time())
    }
    
    # Reducir términos redundantes
    reducedTerms <- reduceSimMatrix(
      simMatrix,
      scores,
      threshold = 0.7,
      orgdb = "org.Mm.eg.db"
    )
  
    n_parents_plot <- 12
    
    parents_top <- rownames(reducedTerms)[reducedTerms$parent == rownames(reducedTerms)] %>%
      .[order(reducedTerms[., "score"], decreasing = TRUE)] %>%
      head(n_parents_plot)
    
    reducedTerms_plot <- reducedTerms %>%
      dplyr::filter(parent %in% parents_top)
    
    # Guardar tabla reducida
    write.csv(
      reducedTerms,
      file.path(COMP_DIR, paste0("rrvgo_reduced_terms_", nombre_comparacion, "_", tipo, ".csv")),
      row.names = FALSE
    )
    
    write.xlsx(
      reducedTerms,
      file = file.path(COMP_DIR, paste0("rrvgo_reduced_terms_", nombre_comparacion, "_", tipo, ".xlsx")),
      rowNames = FALSE
    )
    
    # Scatter plot tipo rrvgo
    p_rrvgo <- rrvgo::scatterPlot(
      simMatrix,
      reducedTerms_plot,
      algorithm = "pca",
      onlyParents = TRUE,
      size = "score",
      addLabel = TRUE,
      labelSize = 2.4
    ) +
      ggtitle(crear_titulo_GO("Términos GO reducidos por rrvgo")) +
      
      scale_size_continuous(
        name = expression(-log[10]~"(p.adjust)"),
        range = c(2.2, 6.5)
      ) +
      
      guides(
        size = guide_legend(
          title = expression(-log[10]~"(p.adjust)"),
          title.position = "top",
          override.aes = list(alpha = 1),
          ncol = 1
        ),
        color = "none",
        fill = "none"
      ) +
      
      theme_bw(base_size = 7) +
      theme(
        plot.title = element_text(
          size = 8.5,
          face = "bold",
          hjust = 0.5,
          color = "grey15"
        ),
        
        axis.title = element_text(
          size = 7,
          face = "bold",
          color = "black"
        ),
        
        axis.text = element_text(
          size = 6,
          color = "black"
        ),
        
        # Leyenda más pequeña y compacta
        legend.position = "right",
        legend.title = element_text(
          size = 5.2,
          face = "bold"
        ),
        legend.text = element_text(
          size = 4.8
        ),
        legend.key.size = unit(0.20, "cm"),
        legend.spacing.y = unit(0.01, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        
        # Más espacio para el panel del gráfico
        panel.spacing = unit(0.03, "cm"),
        plot.margin = margin(2, 1, 2, 2)
      )
    
    print(p_rrvgo)
    
    guardar_tiff(
      plot = p_rrvgo,
      archivo = file.path(COMP_DIR, paste0("rrvgo_scatter_", nombre_comparacion, "_", tipo, ".tiff")),
      ancho_cm = 9.5,
      alto_cm = 8.5,
      dpi = 300
    )
    
    ggsave(
      filename = file.path(COMP_DIR, paste0("rrvgo_scatter_", nombre_comparacion, "_", tipo, ".png")),
      plot = p_rrvgo,
      width = 9.5,
      height = 8.5,
      units = "cm",
      dpi = 300,
      bg = "white"
    )
    
    emf(
      file = file.path(COMP_DIR, paste0("rrvgo_scatter_", nombre_comparacion, "_", tipo, ".emf")),
      width = 3.74,
      height = 3.35
    )
    print(p_rrvgo)
    dev.off()
    
  }
  
  return(list(
    deg_mapped = deg_mapped,
    enrichGO = engo_readable,
    dotplot = p_dot,
    cnetplot = p_cnet_10,
    rrvgo_scatter = p_rrvgo,
    carpeta_salida = COMP_DIR
  ))
}

############################################################
#### Aplicar a las tres comparaciones 
############################################################
#### Comparación 1: TREG_WT vs TH0_WT
genes_TREG_vs_TH0 <- preparar_genes_GO(
  res = res_tipo_cel$sigs,
  nombre_comparacion = "TREG_WT_vs_TH0_WT",
  padj_cutoff = 0.05,
  log2fc_cutoff = 2
)

#All
GO_TREG_vs_TH0_all <- hacer_GO_rrvgo(
  deg_table = genes_TREG_vs_TH0$all,
  nombre_comparacion = "TREG_WT_vs_TH0_WT",
  titulo_comparacion = quote(Treg^WT ~ "vs" ~ Th0^WT),
  tipo = "all")

#Up
GO_TREG_vs_TH0_up <- hacer_GO_rrvgo(
  deg_table = genes_TREG_vs_TH0$up,
  nombre_comparacion = "TREG_WT_vs_TH0_WT",
  titulo_comparacion = quote(Treg^WT ~ "vs" ~ Th0^WT),
  tipo = "up")

#Down
GO_TREG_vs_TH0_down <- hacer_GO_rrvgo(
  deg_table = genes_TREG_vs_TH0$down,
  nombre_comparacion = "TREG_WT_vs_TH0_WT",
  titulo_comparacion = quote(Treg^WT ~ "vs" ~ Th0^WT),
  tipo = "down")

# Juntar graficos Up y Down
p_rrvgo_up <- GO_TREG_vs_TH0_up$rrvgo_scatter +
  ggtitle(expression("GO reducidos - genes elevados en " ~ Treg^WT))

p_rrvgo_down <- GO_TREG_vs_TH0_down$rrvgo_scatter +
  ggtitle(expression("GO reducidos - genes elevados en " ~ Th0^WT))

p_rrvgo_up_down <- p_rrvgo_up + p_rrvgo_down +
  plot_layout(
    guides = "keep",
    widths = c(1, 1)
  ) +
  plot_annotation(
    title = expression("rrvgo - " ~ Treg^WT ~ " vs " ~ Th0^WT),
    theme = theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 14
      ),
      plot.margin = margin(2, 2, 2, 2)
    )
  ) &
  theme(
    axis.title = element_text(
      size = 8,
      face = "bold"
    ),
    axis.text = element_text(
      size = 6.5,
      color = "black"
    ),
    legend.position = "right",
    legend.title = element_text(
      size = 6.5,
      face = "bold"
    ),
    legend.text = element_text(
      size = 5.8
    ),
    legend.key.size = unit(0.22, "cm"),
    legend.spacing.y = unit(0.01, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    plot.margin = margin(2, 2, 2, 2)
  )

print(p_rrvgo_up_down)

ggsave(
  filename = file.path(GO_DIR, "rrvgo_scatter_TREG_WT_vs_TH0_WT_up_down_juntos.tiff"),
  plot = p_rrvgo_up_down,
  width = 20,
  height = 10,
  units = "cm",
  dpi = 300,
  bg = "white",
  device = "tiff",
  compression = "lzw"
)

ggsave(
  filename = file.path(GO_DIR, "rrvgo_scatter_TREG_WT_vs_TH0_WT_up_down_juntos.png"),
  plot = p_rrvgo_up_down,
  width = 55,
  height = 25,
  units = "cm",
  dpi = 600,
  bg = "white"
)

emf(
  file = file.path(GO_DIR, "rrvgo_scatter_TREG_WT_vs_TH0_WT_up_down_juntos.emf"),
  width = 55 / 2.54,
  height = 25 / 2.54
)

print(p_rrvgo_up_down)

dev.off()

#### Comparación 2: TREG_KO vs TREG_WT
genes_TREG <- preparar_genes_GO(
  res = res_TREG$sigs,
  nombre_comparacion = "TREG_KO_vs_TREG_WT",
  padj_cutoff = 0.05,
  log2fc_cutoff = 2)

#All
GO_TREG_all <- hacer_GO_rrvgo(
  deg_table = genes_TREG$all,
  nombre_comparacion = "TREG_KO_vs_TREG_WT",
  titulo_comparacion = quote(Treg^KO ~ "vs" ~ Treg^WT),
  tipo = "all")

#Up
GO_TREG_up <- hacer_GO_rrvgo(
  deg_table = genes_TREG$up,
  nombre_comparacion = "TREG_KO_vs_TREG_WT",
  titulo_comparacion = quote(Treg^KO ~ "vs" ~ Treg^WT),
  tipo = "up")

#Down
GO_TREG_down <- hacer_GO_rrvgo(
  deg_table = genes_TREG$down,
  nombre_comparacion = "TREG_KO_vs_TREG_WT",
  titulo_comparacion = quote(Treg^KO ~ "vs" ~ Treg^WT),
  tipo = "down")


#### Comparación 3: TH0_KO vs TH0_WT ----
genes_TH0 <- preparar_genes_GO(
  res = res_TH0$sigs,
  nombre_comparacion = "TH0_KO_vs_TH0_WT",
  padj_cutoff = 0.05,
  log2fc_cutoff = 2)

#All
GO_TH0_all <- hacer_GO_rrvgo(
  deg_table = genes_TH0$all,
  nombre_comparacion = "TH0_KO_vs_TH0_WT",
  titulo_comparacion = quote(Th0^KO ~ "vs" ~ Th0^WT),
  tipo = "all")

#Up
GO_TH0_up <- hacer_GO_rrvgo(
  deg_table = genes_TH0$up,
  nombre_comparacion = "TH0_KO_vs_TH0_WT",
  titulo_comparacion = quote(Th0^KO ~ "vs" ~ Th0^WT),
  tipo = "up")

#Down
GO_TH0_down <- hacer_GO_rrvgo(
  deg_table = genes_TH0$down,
  nombre_comparacion = "TH0_KO_vs_TH0_WT",
  titulo_comparacion = quote(Th0^KO ~ "vs" ~ Th0^WT),
  tipo = "down")

############################################################
# Aplicar a los archivos del ANÁLISIS FINAL LAT1
############################################################
# Carpeta de salida dentro de ANALISIS_FINAL_LAT1
ANALISIS_FINAL_LAT1_DIR <- file.path(OUTDIR, "ANALISIS_FINAL_LAT1")
dir.create(ANALISIS_FINAL_LAT1_DIR, showWarnings = FALSE, recursive = TRUE)

GO_DIR <- file.path(ANALISIS_FINAL_LAT1_DIR, "GO_rrvgo")
dir.create(GO_DIR, showWarnings = FALSE, recursive = TRUE)

# Preparar tablas de genes para GO
# IMPORTANTE:
# Estas tablas ya vienen filtradas/cruzadas desde el análisis final.
# Por eso NO usamos preparar_genes_GO(), sino que usamos directamente la columna gene.

# 1. Genes basales TREG_WT vs TH0_WT afectados por KO LAT1 en TREG
genes_GO_basal_KO_TREG <- basal_afectados_por_KO_TREG %>%
  dplyr::filter(!is.na(gene)) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

GO_basal_afectados_por_KO_LAT1_en_TREG <- hacer_GO_rrvgo(
  deg_table = genes_GO_basal_KO_TREG,
  nombre_comparacion = "genes_basal_afectados_por_KO_LAT1_en_TREG",
  titulo_comparacion = quote("Genes basales afectados por KO LAT1 en" ~ Treg^KO ~ "vs" ~ Treg^WT),
  tipo = "all",
  ontologia_rrvgo = "BP",
  show_cat_dotplot = 40,
  show_cat_cnet = 20)

# 2. Genes basales TREG_WT vs TH0_WT afectados por KO LAT1 en TH0
genes_GO_basal_KO_TH0 <- basal_afectados_por_KO_TH0 %>%
  dplyr::filter(!is.na(gene)) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

GO_basal_afectados_por_KO_LAT1_en_TH0 <- hacer_GO_rrvgo(
  deg_table = genes_GO_basal_KO_TH0,
  nombre_comparacion = "genes_basal_afectados_por_KO_LAT1_en_TH0",
  titulo_comparacion = quote("Genes basales afectados por KO LAT1 en" ~ Th0^KO ~ "vs" ~ Th0^WT),
  tipo = "all",
  ontologia_rrvgo = "BP",
  show_cat_dotplot = 40,
  show_cat_cnet = 20)

# 3. Genes afectados por KO LAT1 en TREG y TH0
genes_GO_LAT1_globales <- genes_LAT1_globales %>%
  dplyr::filter(!is.na(gene)) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

GO_genes_globalmente_asociados_a_LAT1 <- hacer_GO_rrvgo(
  deg_table = genes_GO_LAT1_globales,
  nombre_comparacion = "genes_globalmente_asociados_a_LAT1",
  titulo_comparacion = quote("Genes globalmente asociados a LAT1"),
  tipo = "all",
  ontologia_rrvgo = "BP",
  show_cat_dotplot = 40,
  show_cat_cnet = 20)

cat("\nGO + rrvgo del análisis final LAT1 terminado. Archivos guardados en:\n")
print(GO_DIR)

###############################################################################
# GSEA KEGG - MUS MUSCULUS
###############################################################################
set.seed(123)

OUTDIR_GSEA <- file.path(OUTDIR, "GSEA_KEGG")
dir.create(OUTDIR_GSEA, showWarnings = FALSE, recursive = TRUE)

hacer_gsea_kegg <- function(res_obj,
                            nombre_base,
                            titulo_plot = nombre_base,
                            caption_plot = NULL,
                            genes_filtrar = NULL,
                            outdir = OUTDIR_GSEA) {
  
  cat("\n==============================\n")
  cat("GSEA KEGG:", nombre_base, "\n")
  cat("==============================\n")
  
  #### Crear carpeta específica para esta comparación ----
  COMP_DIR <- file.path(outdir, nombre_base)
  dir.create(COMP_DIR, showWarnings = FALSE, recursive = TRUE)
  
  # Cargar resultados completos, no solo DEGs
  resLFC <- res_obj$res
  
  # Comprobar columnas necesarias
  if (!"gene" %in% colnames(resLFC)) {
    stop("No existe columna 'gene' en: ", nombre_base)
  }
  
  if (!"log2FoldChange" %in% colnames(resLFC)) {
    stop("No existe columna 'log2FoldChange' en: ", nombre_base)
  }
  
  # Preparar ranking: gene + log2FoldChange
  gene_abundance <- resLFC %>%
    dplyr::select(gene, log2FoldChange) %>%
    dplyr::filter(
      !is.na(gene),
      !is.na(log2FoldChange)
    )
  
  # Si se pasan genes específicos, hacer GSEA solo con esos genes
  if (!is.null(genes_filtrar)) {
    gene_abundance <- gene_abundance %>%
      dplyr::filter(gene %in% genes_filtrar)
  }
  
  # Convertir SYMBOL a ENTREZID
  gene_abundance_map <- clusterProfiler::bitr(
    gene_abundance$gene,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Mm.eg.db
  )
  
  # Unir log2FC con ENTREZID
  gene_abundance2 <- dplyr::inner_join(
    gene_abundance,
    gene_abundance_map,
    by = c("gene" = "SYMBOL")
  )
  
  # Evitar ENTREZID duplicados: quedarse con el mayor |log2FC|
  gene_abundance2 <- gene_abundance2 %>%
    dplyr::arrange(desc(abs(log2FoldChange))) %>%
    dplyr::distinct(ENTREZID, .keep_all = TRUE)
  
  # Ordenar de mayor a menor log2FC
  gene_abundance2 <- gene_abundance2 %>%
    dplyr::arrange(desc(log2FoldChange)) %>%
    tidyr::drop_na()
  
  # Crear geneList
  geneList <- setNames(
    gene_abundance2$log2FoldChange,
    as.character(gene_abundance2$ENTREZID)
  )
  
  geneList <- sort(geneList, decreasing = TRUE)
  
  # Control: GSEA necesita una lista suficientemente grande
  if (length(geneList) < 10) {
    message("Muy pocos genes mapeados para GSEA en: ", nombre_base)
    return(NULL)
  }
  
  # GSEA KEGG
  kk_gsea <- clusterProfiler::gseKEGG(
    geneList = geneList,
    organism = "mmu",
    keyType = "ncbi-geneid",
    eps = 0,
    pvalueCutoff = 1,
    pAdjustMethod = "fdr",
    seed = TRUE)
  
  # Tabla ordenada por p.adjust
  res_df <- as.data.frame(kk_gsea) %>%
    dplyr::arrange(p.adjust)
  
  # Guardar resultados completos
  write.csv(
    res_df,
    file = file.path(COMP_DIR, paste0("GSEA_KEGG_", nombre_base, ".csv")),
    row.names = FALSE)
  
  # Guardar ranking usado para GSEA
  write.csv(
    gene_abundance2,
    file = file.path(COMP_DIR, paste0("GeneList_GSEA_", nombre_base, ".csv")),
    row.names = FALSE)
  
  if (nrow(res_df) == 0) {
    message("No hay resultados GSEA para ", nombre_base)
    return(NULL)
  }
  
  # Seleccionar top 5 por p.adjust
  top5_tabla <- res_df %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = min(5, nrow(.))) %>%
    dplyr::select(ID, Description, NES, pvalue, p.adjust)
  
  top5_ids <- top5_tabla$ID
  
  cat("\nTop 5 rutas graficadas en gseaplot2:\n")
  print(top5_tabla)
  
  write.csv(
    top5_tabla,
    file = file.path(COMP_DIR, paste0("GSEA_top5_rutas_", nombre_base, ".csv")),
    row.names = FALSE)
  
  color <- c("#f7ca64", "#43a5bf", "#86c697", "#a670d6", "#ef998a")
  
  # Título específico para el gráfico top 5
  titulo_top5 <- gsub(
    "^GSEA KEGG - ",
    "Top 5 rutas KEGG por p.adjust - ",
    titulo_plot)
  
  # GSEA plot top 5 rutas más significativas por p.adjust
  kp1 <- enrichplot::gseaplot2(
    kk_gsea,
    geneSetID = top5_ids,
    color = color[seq_along(top5_ids)],
    pvalue_table = FALSE,
    base_size = 22,
    title = titulo_top5)
  
  print(kp1)
  
  guardar_tiff(
    plot = kp1,
    archivo = file.path(COMP_DIR, paste0("GSEA_plot_top5_", nombre_base, ".tiff")),
    ancho_cm = 9,
    alto_cm = 8,
    dpi = 300
  )
  
  # Guardar PNG de forma segura para gseaplot2
  png(
    filename = file.path(COMP_DIR, paste0("GSEA_plot_top5_", nombre_base, ".png")),
    width = 5200,
    height = 5200,
    res = 300)
  
  print(kp1)
  
  dev.off()
  
  # Upsetplot
  p_upset <- enrichplot::upsetplot(
    kk_gsea,
    n = min(10, nrow(res_df))
  ) +
    ggtitle(titulo_plot) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 18
      )
    )
  
  ggsave(
    filename = file.path(COMP_DIR, paste0("GSEA_upsetplot_", nombre_base, ".png")),
    plot = p_upset,
    width = 12,
    height = 8,
    dpi = 300,
    bg = "white")
  
  guardar_tiff(
    plot = p_upset,
    archivo = file.path(COMP_DIR, paste0("GSEA_upsetplot_", nombre_base, ".tiff")),
    ancho_cm = 18,
    alto_cm = 12,
    dpi = 300
  )
  
  ###############################################################################
  # GRÁFICOS ADICIONALES GSEA
  ###############################################################################
  # Dotplot
  
  p_dot <- enrichplot::dotplot(
    kk_gsea,
    showCategory = min(10, nrow(res_df)),
    split = ".sign",
    title = titulo_plot,
    font.size = 6.5
  ) +
    facet_grid(. ~ .sign) +
    scale_y_discrete(
      labels = function(x) stringr::str_wrap(x, width = 26)
    ) +
    scale_size_continuous(
      range = c(1.5, 3.6)
    ) +
    scale_colour_continuous(
      name = "p.adjust",
      breaks = scales::pretty_breaks(n = 3),
      labels = function(x) format(x, scientific = TRUE, digits = 1)
    ) +
    theme_bw(base_size = 7) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 10,
        colour = "black"
      ),
      
      axis.title.x = element_text(
        face = "bold",
        size = 8,
        colour = "black",
        margin = margin(t = 3)
      ),
      axis.title.y = element_blank(),
      
      axis.text.x = element_text(
        size = 6.5,
        colour = "black",
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = element_text(
        size = 6,
        colour = "black",
        lineheight = 0.85
      ),
      
      strip.text.x = element_text(
        size = 7,
        face = "bold",
        colour = "black"
      ),
      strip.background = element_rect(
        fill = "grey85",
        colour = "black",
        linewidth = 0.25
      ),
      
      # Leyendas al lado derecho
      legend.position = "right",
      legend.box = "vertical",
      legend.direction = "vertical",
      
      legend.title = element_text(
        size = 5.8,
        face = "bold",
        colour = "black"
      ),
      legend.text = element_text(
        size = 5,
        colour = "black"
      ),
      legend.key.size = unit(0.22, "cm"),
      legend.spacing.y = unit(0.04, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      
      panel.grid.major = element_line(
        linewidth = 0.22,
        colour = "grey85"
      ),
      panel.grid.minor = element_blank(),
      
      plot.margin = grid::unit(c(3, 3, 3, 3), "mm")
    ) +
    guides(
      colour = guide_colorbar(
        title = "p.adjust",
        title.position = "top",
        label.position = "right",
        title.theme = element_text(size = 5.5, face = "bold"),
        label.theme = element_text(size = 4.5),
        barheight = unit(1.8, "cm"),
        barwidth = unit(0.20, "cm"),
        order = 1
      ),
      size = guide_legend(
        title = "Count",
        title.theme = element_text(size = 5.8, face = "bold"),
        label.theme = element_text(size = 5),
        override.aes = list(size = 2.2),
        ncol = 1,
        order = 2
      )
    )
  
  guardar_tiff(
    plot = p_dot,
    archivo = file.path(COMP_DIR, paste0("GSEA_dotplot_", nombre_base, ".tiff")),
    ancho_cm = 9,
    alto_cm = 11,
    dpi = 300
  )
  
  # Ridgeplot
  p_ridge <- enrichplot::ridgeplot(kk_gsea) +
    labs(
      title = titulo_plot,
      x = "Distribución del log2FoldChange"
    ) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 18
      )
    )
  
  ggsave(
    filename = file.path(COMP_DIR, paste0("GSEA_ridgeplot_", nombre_base, ".png")),
    plot = p_ridge,
    width = 10,
    height = 12,
    dpi = 300,
    bg = "white")
  
  guardar_tiff(
    plot = p_ridge,
    archivo = file.path(COMP_DIR, paste0("GSEA_ridgeplot_", nombre_base, ".tiff")),
    ancho_cm = 10,
    alto_cm = 12,
    dpi = 300
  )
  
  return(list(
    kk_gsea = kk_gsea,
    resultados = res_df,
    geneList = geneList,
    gene_abundance = gene_abundance2,
    carpeta_salida = COMP_DIR
  ))
}

# APLICAR GSEA KEGG A LAS 3 COMPARACIONES PRINCIPALES
gsea_tipo_cel <- hacer_gsea_kegg(
  res_obj = res_tipo_cel,
  nombre_base = "TREG_WT_vs_TH0_WT",
  titulo_plot = paste(
    "GSEA KEGG -",
    label_condicion("TREG_WT"),
    "vs",
    label_condicion("TH0_WT")
  ),
  outdir = OUTDIR_GSEA)

gsea_TREG <- hacer_gsea_kegg(
  res_obj = res_TREG,
  nombre_base = "TREG_KO_vs_TREG_WT",
  titulo_plot = paste(
    "GSEA KEGG -",
    label_condicion("TREG_KO"),
    "vs",
    label_condicion("TREG_WT")
  ),
  outdir = OUTDIR_GSEA)

gsea_TH0 <- hacer_gsea_kegg(
  res_obj = res_TH0,
  nombre_base = "TH0_KO_vs_TH0_WT",
  titulo_plot = paste(
    "GSEA KEGG -",
    label_condicion("TH0_KO"),
    "vs",
    label_condicion("TH0_WT")
  ),
  outdir = OUTDIR_GSEA)

###############################################################################
# GSEA KEGG EN INTERSECCIONES DE GENES
###############################################################################
# 1. Genes basales afectados por KO de LAT1 en Treg
gsea_basal_KO_TREG <- hacer_gsea_kegg(
  res_obj = res_TREG,
  nombre_base = "INTERSECCION_basal_afectados_por_KO_LAT1_en_TREG",
  titulo_plot = paste(
    "GSEA KEGG - genes basales afectados por KO LAT1 en",
    label_condicion("TREG_KO"), "vs", label_condicion("TREG_WT")
  ),
  genes_filtrar = basal_afectados_por_KO_TREG$gene,
  outdir = OUTDIR_GSEA)

# 2. Genes basales afectados por KO de LAT1 en Th0
gsea_basal_KO_TH0 <- hacer_gsea_kegg(
  res_obj = res_TH0,
  nombre_base = "INTERSECCION_basal_afectados_por_KO_LAT1_en_TH0",
  titulo_plot = paste(
    "GSEA KEGG - genes basales afectados por KO LAT1 en",
    label_condicion("TH0_KO"), "vs", label_condicion("TH0_WT")
  ),
  genes_filtrar = basal_afectados_por_KO_TH0$gene,
  outdir = OUTDIR_GSEA)

# 3. Genes globalmente asociados a LAT1 usando ranking Treg
gsea_LAT1_globales_ranking_TREG <- hacer_gsea_kegg(
  res_obj = res_TREG,
  nombre_base = "INTERSECCION_genes_globalmente_asociados_LAT1_ranking_TREG",
  titulo_plot = paste(
    "GSEA KEGG - genes globalmente asociados a LAT1 - ranking",
    label_condicion("TREG_KO"), "vs", label_condicion("TREG_WT")
  ),
  genes_filtrar = genes_LAT1_globales$gene,
  outdir = OUTDIR_GSEA)

# 4. Genes globalmente asociados a LAT1 usando ranking Th0
gsea_LAT1_globales_ranking_TH0 <- hacer_gsea_kegg(
  res_obj = res_TH0,
  nombre_base = "INTERSECCION_genes_globalmente_asociados_LAT1_ranking_TH0",
  titulo_plot = paste(
    "GSEA KEGG - genes globalmente asociados a LAT1 - ranking",
    label_condicion("TH0_KO"), "vs", label_condicion("TH0_WT")
  ),
  genes_filtrar = genes_LAT1_globales$gene,
  outdir = OUTDIR_GSEA)

###############################################################################
# TABLAS INDIVIDUALES DESDE TABLA MAESTRA:
# 1) TÉRMINOS GO
# 2) RUTAS KEGG
###############################################################################
library(AnnotationDbi)
library(KEGGREST)

# Usar la tabla maestra limpia
tabla_base <- tabla_maestra_genes_limpia

# CARPETAS DE SALIDA
TABLAS_FUNCIONALES_DIR <- file.path(TABLA_MAESTRA_DIR, "Tablas_funcionales_GO_KEGG")
dir.create(TABLAS_FUNCIONALES_DIR, showWarnings = FALSE, recursive = TRUE)

TABLAS_GO_DIR <- file.path(TABLAS_FUNCIONALES_DIR, "Tablas_por_termino_GO")
dir.create(TABLAS_GO_DIR, showWarnings = FALSE, recursive = TRUE)

TABLAS_KEGG_DIR <- file.path(TABLAS_FUNCIONALES_DIR, "Tablas_por_ruta_KEGG")
dir.create(TABLAS_KEGG_DIR, showWarnings = FALSE, recursive = TRUE)


# 1. DEFINIR LOS TÉRMINOS GO QUE QUERÉS EXTRAER
terminos_GO <- c(
  # Procesos generales / inmunológicos
  Respuesta_inflamatoria_BP = "GO:0006954",
  Migracion_leucocitaria_BP = "GO:0050900",
  Proliferacion_leucocitaria_BP = "GO:0070661",
  Ciclo_celular_BP = "GO:0007049",
  
  # Hipoxia / bajo oxígeno
  Respuesta_hipoxia_BP = "GO:0001666",
  Respuesta_bajo_oxigeno_BP = "GO:0036293",
  
  # mTOR como proceso GO
  mTOR_senalizacion_BP = "GO:0031929",
  mTOR_complejo_CC = "GO:0038201",
  
  # Glicólisis y OXPHOS como términos GO
  Glicolisis_BP = "GO:0006096",
  OXPHOS_BP = "GO:0006119",
  
  # Glutatión
  Metabolismo_glutation_BP = "GO:0006749",
  
  # Arginina / prolina
  Metabolismo_arginina_BP = "GO:0006525",
  Metabolismo_prolina_BP = "GO:0006560",
  
  # Mevalonato / colesterol / esteroles
  Mevalonato_BP = "GO:0019287",
  Biosintesis_colesterol_BP = "GO:0006695",
  Biosintesis_esterol_BP = "GO:0016126"
)

# 2. FUNCIÓN PARA EXTRAER GENES DE UN TÉRMINO GO
extraer_genes_de_GO <- function(go_id) {
  
  genes_GO <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = go_id,
    keytype = "GOALL",
    columns = c("SYMBOL", "ENTREZID", "GOALL", "ONTOLOGYALL")
  ) %>%
    dplyr::filter(!is.na(SYMBOL)) %>%
    dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
    dplyr::arrange(SYMBOL)
  
  return(genes_GO$SYMBOL)
}

# 3. CREAR LISTA DE GENES POR TÉRMINO GO
genes_por_GO <- lapply(
  terminos_GO,
  extraer_genes_de_GO
)

names(genes_por_GO) <- names(terminos_GO)

cat("\nNúmero de genes extraídos por término GO:\n")
print(sapply(genes_por_GO, length))

# 4. RUTAS KEGG SELECCIONADAS
rutas_KEGG <- c(
  Glicolisis_KEGG = "mmu00010",              # Glycolysis / Gluconeogenesis
  OXPHOS_KEGG = "mmu00190",                 # Oxidative phosphorylation
  JAK_STAT_KEGG = "mmu04630",               # JAK-STAT signaling pathway
  HIF1_KEGG = "mmu04066",                   # HIF-1 signaling pathway
  Glutation_KEGG = "mmu00480",              # Glutathione metabolism
  Arginina_prolina_KEGG = "mmu00330",       # Arginine and proline metabolism
  Terpenoides_mevalonato_KEGG = "mmu00900", # Terpenoid backbone biosynthesis
  Biosintesis_esteroides_KEGG = "mmu00100", # Steroid biosynthesis
  mTOR_KEGG = "mmu04150"                    # mTOR signaling pathway
)

# 5. FUNCIÓN PARA EXTRAER GENES DE UNA RUTA KEGG
extraer_genes_de_KEGG <- function(kegg_id) {
  
  # keggLink devuelve genes Entrez asociados a la ruta
  genes_kegg <- KEGGREST::keggLink("mmu", kegg_id)
  
  if (length(genes_kegg) == 0) {
    warning("No se encontraron genes para la ruta KEGG: ", kegg_id)
    return(character(0))
  }
  
  # Limpiar IDs tipo "mmu:12345" para quedarnos con Entrez
  entrez_ids <- gsub("mmu:", "", genes_kegg)
  entrez_ids <- unique(entrez_ids)
  
  # Convertir Entrez a símbolos de gen
  genes_symbols <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = entrez_ids,
    keytype = "ENTREZID",
    columns = c("SYMBOL", "ENTREZID")
  ) %>%
    dplyr::filter(!is.na(SYMBOL)) %>%
    dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
    dplyr::arrange(SYMBOL)
  
  return(genes_symbols$SYMBOL)
}

# 6. CREAR LISTAS DE GENES POR RUTA KEGG
genes_por_KEGG <- lapply(
  rutas_KEGG,
  extraer_genes_de_KEGG
)

names(genes_por_KEGG) <- names(rutas_KEGG)

cat("\nNúmero de genes extraídos por ruta KEGG:\n")
print(sapply(genes_por_KEGG, length))

# 7. FUNCIÓN GENERAL PARA CREAR TABLA INDIVIDUAL DESDE TABLA MAESTRA
crear_tabla_funcional <- function(nombre_grupo,
                                  id_fuente,
                                  tipo_fuente,
                                  genes,
                                  tabla_base,
                                  outdir) {
  
  tabla_grupo <- tabla_base %>%
    dplyr::filter(gene %in% genes) %>%
    dplyr::mutate(
      fuente = tipo_fuente,
      termino_o_ruta = nombre_grupo,
      ID = id_fuente,
      orden_lista = match(gene, genes)
    ) %>%
    dplyr::arrange(orden_lista) %>%
    dplyr::select(
      fuente,
      termino_o_ruta,
      ID,
      gene,
      dplyr::everything(),
      -orden_lista
    )
  
  genes_encontrados <- intersect(genes, tabla_base$gene)
  genes_no_encontrados <- setdiff(genes, tabla_base$gene)
  
  cat("\n====================================\n")
  cat("Fuente:", tipo_fuente, "\n")
  cat("Nombre:", nombre_grupo, "\n")
  cat("ID:", id_fuente, "\n")
  cat("Genes en la fuente:", length(genes), "\n")
  cat("Genes encontrados en tabla maestra:", length(genes_encontrados), "\n")
  cat("Genes NO encontrados en tabla maestra:", length(genes_no_encontrados), "\n")
  print(genes_no_encontrados)
  cat("====================================\n")
  
  nombre_archivo <- paste0(
    "Tabla_",
    tipo_fuente,
    "_",
    nombre_grupo,
    "_",
    gsub(":", "", id_fuente)
  )
  
  # Guardar tabla filtrada
  write.csv(
    tabla_grupo,
    file = file.path(outdir, paste0(nombre_archivo, ".csv")),
    row.names = FALSE
  )
  
  write.xlsx(
    tabla_grupo,
    file = file.path(outdir, paste0(nombre_archivo, ".xlsx")),
    rowNames = FALSE
  )
  
  # Guardar lista completa de genes de la fuente
  writeLines(
    genes,
    con = file.path(outdir, paste0("Genes_completos_", nombre_archivo, ".txt"))
  )
  
  # Guardar genes no encontrados
  writeLines(
    genes_no_encontrados,
    con = file.path(outdir, paste0("Genes_NO_encontrados_", nombre_archivo, ".txt"))
  )
  
  return(tabla_grupo)
}

# 8. CREAR TABLAS INDIVIDUALES PARA TÉRMINOS GO
tablas_GO <- lapply(
  names(genes_por_GO),
  function(nombre_termino) {
    
    crear_tabla_funcional(
      nombre_grupo = nombre_termino,
      id_fuente = terminos_GO[[nombre_termino]],
      tipo_fuente = "GO",
      genes = genes_por_GO[[nombre_termino]],
      tabla_base = tabla_base,
      outdir = TABLAS_GO_DIR
    )
  }
)

names(tablas_GO) <- names(genes_por_GO)

cat("\nTablas GO guardadas en:\n")
print(TABLAS_GO_DIR)

# 9. CREAR TABLAS INDIVIDUALES PARA RUTAS KEGG
tablas_KEGG <- lapply(
  names(genes_por_KEGG),
  function(nombre_ruta) {
    
    crear_tabla_funcional(
      nombre_grupo = nombre_ruta,
      id_fuente = rutas_KEGG[[nombre_ruta]],
      tipo_fuente = "KEGG",
      genes = genes_por_KEGG[[nombre_ruta]],
      tabla_base = tabla_base,
      outdir = TABLAS_KEGG_DIR
    )
  }
)

names(tablas_KEGG) <- names(genes_por_KEGG)

cat("\nTablas KEGG guardadas en:\n")
print(TABLAS_KEGG_DIR)

###############################################################################
# TABLAS INDIVIDUALES USANDO MSigDB HALLMARK
###############################################################################
library(msigdbr)

TABLAS_MSIGDB_DIR <- file.path(TABLA_MAESTRA_DIR, "Tablas_por_MSigDB_Hallmark")
dir.create(TABLAS_MSIGDB_DIR, showWarnings = FALSE, recursive = TRUE)

tabla_base <- tabla_maestra_genes_limpia

# 1. CARGAR HALLMARK MSigDB PARA Mus musculus
msig_hallmark_mouse <- msigdbr(
  species = "Mus musculus",
  collection = "H"
)

# Ver qué gene sets hay
unique(msig_hallmark_mouse$gs_name)

# Buscar genes de MYC
msig_hallmark_mouse %>%
  filter(grepl("MYC", gs_name, ignore.case = TRUE)) %>%
  distinct(gs_name)

# 2. EXTRAER GENES HALLMARK MYC
genes_MYC_Hallmark_V1 <- msig_hallmark_mouse %>%
  filter(gs_name == "HALLMARK_MYC_TARGETS_V1") %>%
  pull(gene_symbol) %>%
  unique()

genes_MYC_Hallmark_V2 <- msig_hallmark_mouse %>%
  filter(gs_name == "HALLMARK_MYC_TARGETS_V2") %>%
  pull(gene_symbol) %>%
  unique()

genes_MYC_Hallmark <- unique(c(
  genes_MYC_Hallmark_V1,
  genes_MYC_Hallmark_V2
))

length(genes_MYC_Hallmark)
head(genes_MYC_Hallmark)

# 3. FILTRAR TABLA MAESTRA CON GENES HALLMARK MYC
tabla_MYC_Hallmark <- tabla_base %>%
  filter(gene %in% genes_MYC_Hallmark) %>%
  mutate(
    fuente = "MSigDB_Hallmark",
    termino_o_ruta = "HALLMARK_MYC_TARGETS_V1_V2",
    ID = "Hallmark_MYC"
  ) %>%
  dplyr::select(
    fuente,
    termino_o_ruta,
    ID,
    gene,
    everything()
  ) %>%
  arrange(gene)

#View(tabla_MYC_Hallmark)

write.xlsx(
  tabla_MYC_Hallmark,
  file = file.path(TABLAS_MSIGDB_DIR, "Tabla_MSigDB_Hallmark_MYC_targets_V1_V2.xlsx"),
  rowNames = FALSE
)

write.csv(
  tabla_MYC_Hallmark,
  file = file.path(TABLAS_MSIGDB_DIR, "Tabla_MSigDB_Hallmark_MYC_targets_V1_V2.csv"),
  row.names = FALSE
)

writeLines(
  genes_MYC_Hallmark,
  con = file.path(TABLAS_MSIGDB_DIR, "Genes_MSigDB_Hallmark_MYC_targets_V1_V2.txt")
)

cat("\nGenes MYC Hallmark totales:\n")
print(length(genes_MYC_Hallmark))

cat("\nGenes MYC Hallmark presentes en tu tabla maestra:\n")
print(nrow(tabla_MYC_Hallmark))

cat("\nTabla MYC Hallmark guardada en:\n")
print(TABLAS_MSIGDB_DIR)

# HEATMAPS FUNCIONALES GUARDADOS EN LAS MISMAS CARPETAS DE CADA TABLA
hacer_heatmap_tabla_funcional <- function(tabla_funcional,
                                          nombre_plot,
                                          outdir,
                                          max_genes = 50) {
  
  if (is.null(tabla_funcional) || nrow(tabla_funcional) == 0) {
    message("Tabla vacía: ", nombre_plot)
    return(NULL)
  }
  
  genes <- unique(tabla_funcional$gene)
  genes <- genes[genes %in% rownames(rld_mat_global)]
  
  # Limitar a máximo 50 genes
  genes <- genes[1:min(length(genes), max_genes)]
  
  if (length(genes) < 2) {
    message("Muy pocos genes para heatmap: ", nombre_plot)
    return(NULL)
  }
  
  mat <- rld_mat_global[genes, orden_muestras_global, drop = FALSE]
  
  # Z-score por gen
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0
  
  # Nombre limpio para archivo
  archivo_base <- gsub("[^A-Za-z0-9_]", "_", nombre_plot)
  
  ph <- pheatmap(
    mat_z,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    annotation_col = ann_global,
    annotation_colors = ann_colors_global,
    color = colorRampPalette(c("#440154FF", "white", "#ffa100"))(100),
    main = nombre_plot,
    show_rownames = TRUE,
    show_colnames = TRUE,
    fontsize_row = 10,
    fontsize_col = 12,
    angle_col = 45,
    border_color = NA,
    silent = TRUE
  )
  
  # Agregar margen derecho para que no se corte la leyenda
  ph$gtable <- gtable::gtable_add_cols(
    ph$gtable,
    widths = grid::unit(3, "cm"),
    pos = ncol(ph$gtable)
  )
  
  # Guardar PNG EN LA MISMA CARPETA DE LA TABLA
  png(
    filename = file.path(outdir, paste0("Heatmap_", archivo_base, ".png")),
    width = 3200,
    height = 5000,
    res = 300
  )
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  dev.off()
  
  # Guardar EMF EN LA MISMA CARPETA DE LA TABLA
  emf(
    file = file.path(outdir, paste0("Heatmap_", archivo_base, ".emf")),
    width = 11,
    height = 15
  )
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  dev.off()
  
  # Guardar TIFF EN LA MISMA CARPETA DE LA TABLA
  guardar_pheatmap_tiff(
    ph = ph,
    archivo = file.path(outdir, paste0("Heatmap_", archivo_base, ".tiff")),
    ancho_cm = 11,
    alto_cm = 16,
    dpi = 300
  )
  
  message("Heatmap guardado en: ", outdir)
  
  message("Heatmap guardado en: ", outdir)
  
  return(mat_z)
}

# HEATMAPS GO: se guardan en TABLAS_GO_DIR
heatmaps_GO_funcionales <- lapply(
  names(tablas_GO),
  function(nombre_termino) {
    hacer_heatmap_tabla_funcional(
      tabla_funcional = tablas_GO[[nombre_termino]],
      nombre_plot = paste0("GO - ", nombre_termino),
      outdir = TABLAS_GO_DIR,
      max_genes = 50
    )
  }
)

names(heatmaps_GO_funcionales) <- names(tablas_GO)

# HEATMAPS KEGG: se guardan en TABLAS_KEGG_DIR
heatmaps_KEGG_funcionales <- lapply(
  names(tablas_KEGG),
  function(nombre_ruta) {
    hacer_heatmap_tabla_funcional(
      tabla_funcional = tablas_KEGG[[nombre_ruta]],
      nombre_plot = paste0("KEGG - ", nombre_ruta),
      outdir = TABLAS_KEGG_DIR,
      max_genes = 50
    )
  }
)

names(heatmaps_KEGG_funcionales) <- names(tablas_KEGG)

# HEATMAP MYC HALLMARK: se guarda en TABLAS_MSIGDB_DIR
heatmap_MYC_funcional <- hacer_heatmap_tabla_funcional(
  tabla_funcional = tabla_MYC_Hallmark,
  nombre_plot = "MSigDB Hallmark - MYC targets V1 V2",
  outdir = TABLAS_MSIGDB_DIR,
  max_genes = 50
)


cat("\nHeatmaps guardados en las mismas carpetas de las tablas:\n")
cat("GO:\n")
print(TABLAS_GO_DIR)

cat("KEGG:\n")
print(TABLAS_KEGG_DIR)

cat("MSigDB:\n")
print(TABLAS_MSIGDB_DIR)

#############Función para graficar solo genes con padj<0.05
hacer_heatmap_ruta_padj005 <- function(tabla_funcional,
                                       nombre_plot,
                                       outdir,
                                       padj_col,
                                       muestras_usar,
                                       comparacion_label,
                                       prefijo_archivo,
                                       padj_cutoff = 0.05,
                                       max_genes = 50,
                                       ancho_cm = 7.5,
                                       alto_cm = 8) {
  
  if (is.null(tabla_funcional) || nrow(tabla_funcional) == 0) {
    message("Tabla vacía: ", nombre_plot)
    return(NULL)
  }
  
  # Filtrar genes significativos según la comparación elegida
  tabla_sig <- tabla_funcional %>%
    dplyr::filter(
      !is.na(.data[[padj_col]]),
      .data[[padj_col]] < padj_cutoff
    ) %>%
    dplyr::arrange(.data[[padj_col]])
  
  if (nrow(tabla_sig) == 0) {
    message("No hay genes con padj < ", padj_cutoff, " para: ", nombre_plot)
    return(NULL)
  }
  
  # Genes presentes en la matriz de expresión
  genes <- unique(tabla_sig$gene)
  genes <- genes[genes %in% rownames(rld_mat_global)]
  genes <- genes[1:min(length(genes), max_genes)]
  
  if (length(genes) < 2) {
    message("Muy pocos genes para heatmap: ", nombre_plot)
    return(NULL)
  }
  
  # Filtrar muestras que existan en la matriz
  muestras_usar <- muestras_usar[muestras_usar %in% colnames(rld_mat_global)]
  
  if (length(muestras_usar) < 2) {
    message("Muy pocas muestras para heatmap: ", nombre_plot)
    return(NULL)
  }
  
  # Matriz de expresión
  mat <- rld_mat_global[genes, muestras_usar, drop = FALSE]
  
  # Z-score por gen
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0
  
  # Anotaciones de las muestras usadas
  ann_usar <- ann_global[muestras_usar, , drop = FALSE]
  ann_usar$Condición <- droplevels(ann_usar$Condición)
  ann_usar$Réplica <- droplevels(ann_usar$Réplica)
  
  ann_colors_usar <- list(
    Condición = ann_colors_global$Condición[levels(ann_usar$Condición)],
    Réplica = ann_colors_global$Réplica[levels(ann_usar$Réplica)]
  )
  
  # Nombre de archivo
  archivo_base <- gsub(
    "[^A-Za-z0-9_]",
    "_",
    paste0(nombre_plot, "_", prefijo_archivo)
  )
  
  # Título del heatmap
  titulo_heatmap <- paste0(
    gsub("_", " ", sub("^(GO|KEGG) - ", "", nombre_plot)),
    " - ",
    comparacion_label
  )
  
  # Crear heatmap
  ph <- pheatmap(
    mat_z,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    
    annotation_col = ann_usar,
    annotation_colors = ann_colors_usar,
    
    color = colorRampPalette(c("#440154FF", "white", "#ffa100"))(100),
    main = titulo_heatmap,
    
    show_rownames = TRUE,
    show_colnames = FALSE,
    
    fontsize = 4.5,
    fontsize_row = 6,
    fontsize_col = 5,
    fontsize_annotation = 5,
    fontsize_legend = 4,
    
    annotation_names_col = FALSE,
    annotation_legend = TRUE,
    
    legend = TRUE,
    legend_breaks = c(-1.5, -1, -0.5, 0, 0.5, 1),
    legend_labels = c("-1.5", "-1", "-0.5", "0", "0.5", "1"),
    
    border_color = NA,
    treeheight_row = 0,
    treeheight_col = 0,
    
    silent = TRUE
  )
  
  # Guardar TIFF
  tiff(
    filename = file.path(outdir, paste0("Heatmap_PADJ005_", archivo_base, ".tiff")),
    width = ancho_cm,
    height = alto_cm,
    units = "cm",
    res = 300,
    compression = "lzw",
    bg = "white"
  )
  
  grid::grid.newpage()
  grid::grid.draw(ph$gtable)
  dev.off()
  
  # Guardar genes usados
  write.csv(
    tabla_sig %>%
      dplyr::filter(gene %in% genes),
    file.path(outdir, paste0("Genes_usados_Heatmap_PADJ005_", archivo_base, ".csv")),
    row.names = FALSE
  )
  
  message("Heatmap guardado en: ", outdir)
  
  return(mat_z)
}

## En Th0 KO vs Th0 WT
muestras_TH0 <- c(
  "TH0_LAT1WT2", "TH0_LAT1WT3", "TH0_LAT1WT4",
  "TH0_LAT1KO2", "TH0_LAT1KO3", "TH0_LAT1KO4"
)

heatmap_mevalonato_TH0 <- hacer_heatmap_ruta_padj005(
  tabla_funcional = tablas_GO[["Mevalonato_BP"]],
  nombre_plot = "GO - Mevalonato_BP",
  outdir = TABLAS_GO_DIR,
  padj_col = "padj_TH0_KO_vs_TH0_WT",
  muestras_usar = muestras_TH0,
  comparacion_label = "Th0 KO vs Th0 WT",
  prefijo_archivo = "TH0_KO_vs_TH0_WT",
  padj_cutoff = 0.05,
  max_genes = 50,
  ancho_cm = 7.5,
  alto_cm = 8
)

heatmap_esterol_TH0 <- hacer_heatmap_ruta_padj005(
  tabla_funcional = tablas_GO[["Biosintesis_esterol_BP"]],
  nombre_plot = "GO - Biosintesis_esterol_BP",
  outdir = TABLAS_GO_DIR,
  padj_col = "padj_TH0_KO_vs_TH0_WT",
  muestras_usar = muestras_TH0,
  comparacion_label = "Th0 KO vs Th0 WT",
  prefijo_archivo = "TH0_KO_vs_TH0_WT",
  padj_cutoff = 0.05,
  max_genes = 50,
  ancho_cm = 7.5,
  alto_cm = 8
)

## En TREG
muestras_TREG <- c(
  "TREG_LAT1WT2", "TREG_LAT1WT3", "TREG_LAT1WT4",
  "TREG_LAT1KO2", "TREG_LAT1KO3", "TREG_LAT1KO4"
)

heatmap_mevalonato_TREG <- hacer_heatmap_ruta_padj005(
  tabla_funcional = tablas_GO[["Mevalonato_BP"]],
  nombre_plot = "GO - Mevalonato_BP",
  outdir = TABLAS_GO_DIR,
  padj_col = "padj_TREG_KO_vs_TREG_WT",
  muestras_usar = muestras_TREG,
  comparacion_label = "Treg KO vs Treg WT",
  prefijo_archivo = "TREG_KO_vs_TREG_WT",
  padj_cutoff = 0.05,
  max_genes = 50,
  ancho_cm = 7.5,
  alto_cm = 8
)

heatmap_esterol_TREG <- hacer_heatmap_ruta_padj005(
  tabla_funcional = tablas_GO[["Biosintesis_esterol_BP"]],
  nombre_plot = "GO - Biosintesis_esterol_BP",
  outdir = TABLAS_GO_DIR,
  padj_col = "padj_TREG_KO_vs_TREG_WT",
  muestras_usar = muestras_TREG,
  comparacion_label = "Treg KO vs Treg WT",
  prefijo_archivo = "TREG_KO_vs_TREG_WT",
  padj_cutoff = 0.05,
  max_genes = 50,
  ancho_cm = 7.5,
  alto_cm = 8
)