library(tidyverse)

# 1. Charger les données
df <- read_csv("data/processed/df_patients_with_hulls.csv", show_col_types = FALSE)
expr_raw <- read_csv("data/processed/expr_50genes_clean.csv", show_col_types = FALSE)
colnames(expr_raw)[1] <- "Unique_ID"

df <- df %>%
  mutate(
    n_hulls = Luminal_A + Luminal_B + Basal_like + HER2_enriched + normal_like,
    Groupe_Ref = case_when(
      Status != "Labeled (521)" ~ "Point_Gris",
      n_hulls == 1 & Basal_like ~ "B_Basal_like_pur",
      TRUE ~ "Autre_Labeled"
    )
  )

# 2. k=10 plus proches voisins dans PC1..PC5
coords <- df %>% select(PC1, PC2, PC3, PC4, PC5) %>% as.matrix()
rownames(coords) <- df$Unique_ID
dist_mat <- as.matrix(dist(coords))

labeled_idx <- which(df$Status == "Labeled (521)")
unlabeled_idx <- which(df$Status != "Labeled (521)")

k <- 10
predictions <- map_dfr(unlabeled_idx, function(i) {
  d <- dist_mat[i, labeled_idx]
  nn_ids <- names(sort(d))[1:k]
  nn_groups <- df$Groupe_Ref[match(nn_ids, df$Unique_ID)]
  tibble(
    Unique_ID = df$Unique_ID[i],
    Prop_Voisins_Basal = sum(nn_groups == "B_Basal_like_pur") / k
  )
})

ids_gris_basal <- predictions %>% filter(Prop_Voisins_Basal >= 0.7) %>% pull(Unique_ID)
ids_ref_basal  <- df %>% filter(Groupe_Ref == "B_Basal_like_pur") %>% pull(Unique_ID)
ids_autres     <- df %>% filter(Groupe_Ref == "Autre_Labeled") %>% pull(Unique_ID)

cat("Effectif référence B : Basal-like pur =", length(ids_ref_basal), "\n")
cat("Effectif points gris immergés dans Basal-like (kNN >= 70%) =", length(ids_gris_basal), "\n")

# 3. Gènes différentiellement surexprimés (Wilcoxon FDR < 0.05 & log2FC > 0.5)
expr_mat <- expr_raw %>% column_to_rownames("Unique_ID") %>% as.matrix()
genes <- colnames(expr_mat)

get_up_genes <- function(target_ids, bg_ids) {
  map_dfr(genes, function(g) {
    x <- expr_mat[target_ids, g]
    y <- expr_mat[bg_ids, g]
    tibble(
      Gene = g,
      log2FC = mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE),
      pval = wilcox.test(x, y)$p.value
    )
  }) %>%
    mutate(padj = p.adjust(pval, method = "BH")) %>%
    filter(padj < 0.05, log2FC > 0.5) %>%
    arrange(desc(log2FC))
}

res_ref  <- get_up_genes(ids_ref_basal, ids_autres)
res_gris <- get_up_genes(ids_gris_basal, ids_autres)

cat("\nGènes UP dans B : Basal-like pur (n=", nrow(res_ref), ") :\n", sep = "")
print(res_ref$Gene)
cat("\nGènes UP retrouvés dans Points Gris -> Basal-like (n=", nrow(res_gris), ") :\n", sep = "")
print(res_gris$Gene)

writeLines(res_ref$Gene, "outputs_GO_soustypes/genes_UP_Ref_Basal.txt")
writeLines(res_gris$Gene, "outputs_GO_soustypes/genes_UP_PointsGris_Basal.txt")

# 4. Heatmap Z-score comparant les signatures géniques
genes_union <- unique(c(res_ref$Gene, res_gris$Gene))
expr_scaled <- scale(expr_mat[, genes_union])

z_df <- bind_rows(
  tibble(Groupe = paste0("B : Basal-like pur\n(Référence, n=", length(ids_ref_basal), ")"),
         Gene = genes_union,
         Z = colMeans(expr_scaled[ids_ref_basal, , drop = FALSE], na.rm = TRUE)),
  tibble(Groupe = paste0("Points gris -> Basal-like\n(Prédits kNN, n=", length(ids_gris_basal), ")"),
         Gene = genes_union,
         Z = colMeans(expr_scaled[ids_gris_basal, , drop = FALSE], na.rm = TRUE)),
  tibble(Groupe = paste0("Autres sous-types\n(Référence non-Basal, n=", length(ids_autres), ")"),
         Gene = genes_union,
         Z = colMeans(expr_scaled[ids_autres, , drop = FALSE], na.rm = TRUE))
) %>%
  mutate(
    Groupe = factor(Groupe, levels = unique(Groupe)),
    Gene = factor(Gene, levels = rev(genes_union))
  )

p <- ggplot(z_df, aes(x = Groupe, y = Gene, fill = Z)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", Z)), size = 3.5, fontface = "bold",
            color = ifelse(abs(z_df$Z) > 0.7, "white", "black")) +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0, name = "Score Z\nmoyen") +
  labs(
    title = "Validation prédictive sur les « points gris » : signature Basal-like",
    subtitle = "Expression normalisée des gènes différentiels (Wilcoxon FDR < 0.05, log2FC > 0.5)",
    x = NULL, y = "Gènes PAM50 différentiels"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(face = "bold", size = 10.5),
    axis.text.y = element_text(face = "bold", size = 9.5),
    plot.title = element_text(face = "bold", size = 12),
    panel.grid = element_blank()
  )

ggsave("outputs_GO_soustypes/validation_points_gris_basal_genes.png", p, width = 8.5, height = 6.5, dpi = 300)
cat("\nFigure sauvegardée : outputs_GO_soustypes/validation_points_gris_basal_genes.png\n")
