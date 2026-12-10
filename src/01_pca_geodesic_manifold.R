# ==============================================================================
# Phase 1 (Export ACP 3D commun) & Phase 2 (Contrôle 50D + ACP)
# Entrée : pam50_final_all_samples.tsv (521 étiquetées + 710 Non_classé)
# ==============================================================================

library(tidyverse)
library(igraph)

# 1. LECTURE DE LA TABLE COMPLÈTE (1231 échantillons)
df_raw <- read.delim("pam50_final_all_samples.tsv", check.names = FALSE, stringsAsFactors = FALSE)

# Extraction des 50 gènes PAM50
gene_cols <- setdiff(colnames(df_raw), c("File ID", "Sample ID", "Subtype"))
gene_cols <- gene_cols[sapply(df_raw[, gene_cols], is.numeric)]
cat("Nombre de gènes détectés :", length(gene_cols), "\n")

meta_df <- tibble(
  Unique_ID = make.unique(as.character(df_raw[["File ID"]])),
  File_ID   = as.character(df_raw[["File ID"]]),
  Sample_ID = ifelse(trimws(as.character(df_raw[["Sample ID"]])) == "", NA, trimws(as.character(df_raw[["Sample ID"]]))),
  PAM50_raw = as.character(df_raw[["Subtype"]])
) %>%
  mutate(
    PAM50 = ifelse(
      is.na(PAM50_raw) | trimws(PAM50_raw) %in% c("", "NA", "NaN", "None", "[Not Available]", "Unlabeled", "Unknown", "Non_classé"),
      "Unlabeled",
      trimws(PAM50_raw)
    ),
    Status = ifelse(PAM50 == "Unlabeled", "Unlabeled (710)", "Labeled (521)")
  )

expr_mat <- as.data.frame(df_raw[, gene_cols])
rownames(expr_mat) <- meta_df$Unique_ID

if (max(expr_mat, na.rm = TRUE) > 100) {
  expr_mat <- log2(expr_mat + 1)
}

cat("\nRépartition des échantillons :\n")
print(table(meta_df$PAM50))

# ------------------------------------------------------------------------------
# 2. ACP 3D COMMUNE (ENTRAÎNÉE SUR LES 521 LABELED, PROJETÉE SUR LES 710 UNLABELED)
# ------------------------------------------------------------------------------
idx_labeled   <- which(meta_df$PAM50 != "Unlabeled")
idx_unlabeled <- which(meta_df$PAM50 == "Unlabeled")

pca_ref <- prcomp(expr_mat[idx_labeled, ], center = TRUE, scale. = TRUE)

var_exp <- round(100 * (pca_ref$sdev^2 / sum(pca_ref$sdev^2)), 2)
cat("\nVariance expliquée (sur les 521 références) : PC1 =", var_exp[1], "% | PC2 =", var_exp[2], "% | PC3 =", var_exp[3], "%\n")
cat("Variance cumulée 3D =", sum(var_exp[1:3]), "%\n")

coords_labeled   <- as.data.frame(pca_ref$x[, 1:5])
coords_unlabeled <- as.data.frame(predict(pca_ref, newdata = expr_mat[idx_unlabeled, ])[, 1:5])

all_pcs <- rbind(coords_labeled, coords_unlabeled)[meta_df$Unique_ID, ]

# ------------------------------------------------------------------------------
# 3. CONTRÔLE 50D : DISTANCES GÉODÉSIQUES (CŒUR VS PÉRIPHÉRIE SUR LES 521)
# ------------------------------------------------------------------------------
expr_50d_scaled <- scale(expr_mat)
dist_mat_50d <- as.matrix(dist(expr_50d_scaled[idx_labeled, ]))
knn_idx <- t(apply(dist_mat_50d, 1, function(x) order(x)[2:11]))
edges <- cbind(rep(1:length(idx_labeled), each = 10), as.vector(t(knn_idx)))

g_50d <- simplify(graph_from_edgelist(edges, directed = FALSE))
geo_dist_mat <- distances(g_50d)

meta_df$Mean_Geodesic_50D <- NA
meta_df$Mean_Geodesic_50D[idx_labeled] <- rowMeans(geo_dist_mat, na.rm = TRUE)

# ------------------------------------------------------------------------------
# 4. EXPORT PHASE 1 (FICHIERS À PARTAGER )
# ------------------------------------------------------------------------------
dir.create("outputs_personne1", showWarnings = FALSE)

coords_export <- cbind(
  meta_df %>% select(Unique_ID, File_ID, Sample_ID, PAM50, Status, Mean_Geodesic_50D),
  all_pcs
)

write.csv(coords_export, "data/processed/coords_acp_3d.csv", row.names = FALSE)
write.csv(expr_mat, "data/processed/expr_50genes_clean.csv", row.names = TRUE)
saveRDS(pca_ref, "data/processed/pca_model_521.rds")

cat("\n>>> PHASE 1 OK : Fichiers générés dans data/processed/ <<<\n")

# ------------------------------------------------------------------------------
# 5. PHASE 2 : LIVRABLES GRAPHIQUES PERSONNELS 
# ------------------------------------------------------------------------------
loadings_df <- as.data.frame(pca_ref$rotation[, 1:3]) %>%
  rownames_to_column("Gene") %>%
  mutate(Contribution_3D = PC1^2 + PC2^2 + PC3^2) %>%
  arrange(desc(Contribution_3D))
write.csv(loadings_df, "data/processed/top_genes_acp3d.csv", row.names = FALSE)

scree_df <- tibble(PC = paste0("PC", 1:10), Variance = var_exp[1:10])
p_scree <- ggplot(scree_df, aes(x = factor(PC, levels = PC), y = Variance)) +
  geom_col(fill = "#2c3e50") +
  geom_text(aes(label = paste0(Variance, "%")), vjust = -0.4, size = 3.5) +
  labs(title = "Variance expliquée par composante (ACP sur les 521 patientes PAM50)",
       x = "Composante Principale", y = "% de variance expliquée") +
  theme_minimal()
ggsave("data/processed/fig1_scree_plot.png", p_scree, width = 7, height = 4.5)

p_acp <- ggplot(coords_export, aes(x = PC1, y = PC2)) +
  geom_point(data = filter(coords_export, PAM50 == "Unlabeled"),
             color = "red", alpha = 0.35, size = 1.5) +
  geom_point(data = filter(coords_export, PAM50 != "Unlabeled"),
             aes(color = PAM50), size = 2.2, alpha = 0.85) +
  labs(title = "Espace ACP commun : 521 patientes PAM50 + 710 non classées (rouge)",
       subtitle = paste0("PC1 (", var_exp[1], "%) vs PC2 (", var_exp[2], "%)"),
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_minimal()
ggsave("data/processed/fig2_acp_commune.png", p_acp, width = 8, height = 6)

p_geo <- ggplot(filter(coords_export, PAM50 != "Unlabeled"),
                aes(x = reorder(PAM50, Mean_Geodesic_50D, median), y = Mean_Geodesic_50D, fill = PAM50)) +
  geom_boxplot(alpha = 0.8) +
  labs(title = "Contrôle 50D : Distance géodésique moyenne par sous-type PAM50",
       subtitle = "Faible distance = Cœur topologique | Forte distance = Périphérie isolée",
       x = "Sous-type PAM50", y = "Distance géodésique moyenne (50D)") +
  theme_minimal() +
  theme(legend.position = "none")
ggsave("data/processed/fig3_geodesic_50d_by_subtype.png", p_geo, width = 7, height = 5)