# ==============================================================================
# PERSONNE 4 (Feyza) : Reclassification des 710 patientes non étiquetées,
#                      Analyse géodésique 50D & Validation biologique croisée
# ==============================================================================

library(igraph)
library(FNN)

dir.create("outputs_personne4", showWarnings = FALSE)

# 1. CHARGEMENT DU FICHIER ENVELOPPES DE LA PERSONNE 2 (1 231 ÉCHANTILLONS)
df_hulls <- read.csv("data/processed/df_patients_with_hulls.csv", check.names = FALSE, stringsAsFactors = FALSE)
df_hulls$Is_Labeled <- df_hulls$PAM50 != "Unlabeled"

hull_cols <- c("Luminal_A", "Luminal_B", "Basal_like", "HER2_enriched", "normal_like")

# Synthèse de l'appartenance aux enveloppes 3D
hull_mat <- as.matrix(df_hulls[, hull_cols])
storage.mode(hull_mat) <- "logical"

df_hulls$Nb_Enveloppes_3D <- rowSums(hull_mat)
df_hulls$Enveloppes_Match <- apply(hull_mat, 1, function(r) {
  m <- hull_cols[r]
  if (length(m) == 0) "Hors_Enveloppe" else paste(m, collapse = " + ")
})
df_hulls$Statut_Enveloppe_3D <- ifelse(
  df_hulls$Nb_Enveloppes_3D == 1, "Dans_1_Enveloppe (Coeur)",
  ifelse(df_hulls$Nb_Enveloppes_3D > 1, "Multi_Enveloppes (Hybride)", "Hors_Enveloppe (Peripherie)")
)

cat("Total patientes :", nrow(df_hulls),
    "| Étiquetées :", sum(df_hulls$Is_Labeled),
    "| Non étiquetées (Unlabeled) :", sum(!df_hulls$Is_Labeled), "\n")

# ------------------------------------------------------------------------------
# 2. GRAPHE GÉODÉSIQUE GLOBAL EN 50D (521 LABELED + 710 UNLABELED)
# ------------------------------------------------------------------------------
expr_clean <- read.csv("data/processed/expr_50genes_clean.csv", row.names = 1, check.names = FALSE)
expr_aligned <- as.matrix(expr_clean[df_hulls$Unique_ID, ])
expr_scaled  <- scale(expr_aligned)

k_nn <- 10
knn_global <- get.knn(expr_scaled, k = k_nn)

edges <- cbind(
  rep(1:nrow(expr_scaled), each = k_nn),
  as.vector(t(knn_global$nn.index))
)
g_50d_all <- simplify(graph_from_edgelist(edges, directed = FALSE))
geo_dist_all <- distances(g_50d_all)

idx_lab   <- which(df_hulls$Is_Labeled)
idx_unlab <- which(!df_hulls$Is_Labeled)

geo_list <- lapply(idx_unlab, function(i) {
  nbrs <- knn_global$nn.index[i, ]
  prop_labeled_k10 <- mean(df_hulls$Is_Labeled[nbrs])
  
  d_to_lab <- geo_dist_all[i, idx_lab]
  names(d_to_lab) <- df_hulls$PAM50[idx_lab]
  
  mean_top5_sub <- sapply(hull_cols, function(st) {
    vals <- sort(d_to_lab[names(d_to_lab) == st])
    mean(head(vals, 5), na.rm = TRUE)
  })
  
  best_sub_geo <- names(which.min(mean_top5_sub))
  min_geo_any  <- min(d_to_lab[is.finite(d_to_lab)], na.rm = TRUE)
  
  # Test de chemin géodésique entre points attribués du sous-type candidat
  idx_st <- which(df_hulls$PAM50 == best_sub_geo)
  sub_geo_mat <- geo_dist_all[idx_st, idx_st]
  d_i_st <- geo_dist_all[i, idx_st]
  sum_paths <- outer(d_i_st, d_i_st, "+")
  sur_chemin <- any(sum_paths == sub_geo_mat & sub_geo_mat > 1, na.rm = TRUE)
  
  regime <- if (is.infinite(min_geo_any) || (prop_labeled_k10 == 0 && min_geo_any >= 3)) {
    "Isolé (Connectés surtout entre eux)"
  } else if (sur_chemin && prop_labeled_k10 >= 0.3) {
    "Sur_Chemin_Geodesique (Prédicteur fort)"
  } else if (sur_chemin || prop_labeled_k10 >= 0.2) {
    "Connecté_Périphérie_Subtype"
  } else {
    "Groupe_Intermédiaire_Peu_Connecté"
  }
  
  data.frame(
    Unique_ID = df_hulls$Unique_ID[i],
    Prop_Voisins_Attribues_k10 = prop_labeled_k10,
    Dist_Geo_Min_Attribue = min_geo_any,
    Sur_Chemin_Geodesique_Subtype = sur_chemin,
    Regime_Geodesique_50D = regime,
    Pred_SousType_Geodesique = ifelse(regime == "Isolé (Connectés surtout entre eux)",
                                      "Atypique_Non_Rattaché", best_sub_geo),
    Score_Geo_Top5 = min(mean_top5_sub),
    stringsAsFactors = FALSE
  )
})

geo_unlab_stats <- do.call(rbind, geo_list)

# ------------------------------------------------------------------------------
# 3. RECLASSIFICATION FINALE DES 710 & CROISEMENT AVEC LES SCORES DE P3
# ------------------------------------------------------------------------------
unlabeled_base <- df_hulls[!df_hulls$Is_Labeled, ]
unlabeled_final <- merge(unlabeled_base, geo_unlab_stats, by = "Unique_ID", sort = FALSE)

unlabeled_final$Prediction_Finale_PAM50 <- mapply(function(nb_env, env_m, pred_g, reg_g) {
  if (nb_env == 1) {
    return(env_m)
  } else if (nb_env > 1 && grepl(pred_g, env_m, fixed = TRUE)) {
    return(pred_g)
  } else if (nb_env > 1) {
    return(paste0("Hybride (", env_m, ")"))
  } else if (reg_g == "Isolé (Connectés surtout entre eux)") {
    return("Atypique_Non_Rattaché")
  } else {
    return(pred_g)
  }
}, unlabeled_final$Nb_Enveloppes_3D, unlabeled_final$Enveloppes_Match,
   unlabeled_final$Pred_SousType_Geodesique, unlabeled_final$Regime_Geodesique_50D)

# Intégration des scores fonctionnels de la Personne 3 si présents
if (file.exists("pam50_with_functional_scores.tsv")) {
  p3_scores <- read.delim("pam50_with_functional_scores.tsv", check.names = FALSE, stringsAsFactors = FALSE)
  score_cols <- setdiff(colnames(p3_scores), c("File ID", "Sample ID", "Subtype", colnames(expr_clean)))
  if (length(score_cols) > 0 && "File ID" %in% colnames(p3_scores)) {
    unlabeled_final <- merge(unlabeled_final, p3_scores[, c("File ID", score_cols)],
                             by.x = "File_ID", by.y = "File ID", all.x = TRUE, sort = FALSE)
  }
}

write.csv(unlabeled_final, "outputs_personne4/predictions_710_unlabeled.csv", row.names = FALSE)

# Tableau de validation biologique interne (Z-scores moyens par classe prédite)
expr_unlab_df <- as.data.frame(expr_scaled[unlabeled_final$Unique_ID, ])
classes <- unique(unlabeled_final$Prediction_Finale_PAM50)

val_list <- lapply(classes, function(cl) {
  idx <- which(unlabeled_final$Prediction_Finale_PAM50 == cl)
  sub_e <- expr_unlab_df[idx, , drop = FALSE]
  data.frame(
    Prediction_Finale_PAM50 = cl,
    Effectif = length(idx),
    Pct = round(100 * length(idx) / nrow(unlabeled_final), 1),
    ESR1_Hormonal = round(mean(sub_e$ESR1, na.rm = TRUE), 2),
    PGR_Hormonal  = round(mean(sub_e$PGR, na.rm = TRUE), 2),
    ERBB2_HER2    = round(mean(sub_e$ERBB2, na.rm = TRUE), 2),
    MKI67_Prolif  = round(mean(sub_e$MKI67, na.rm = TRUE), 2),
    KRT5_Basal    = round(mean(sub_e$KRT5, na.rm = TRUE), 2),
    stringsAsFactors = FALSE
  )
})
validation_bio <- do.call(rbind, val_list)
validation_bio <- validation_bio[order(-validation_bio$Effectif), ]

write.csv(validation_bio, "outputs_personne4/validation_biologique_710.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. FIGURES POUR LE RAPPORT ET LA SOUTENANCE (ggplot2 ou R base)
# ------------------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  
  # Figure 1 : Croisement Enveloppes 3D (P2) x Régime géodésique 50D (P4)
  tab_p1 <- as.data.frame(table(
    Statut_Enveloppe_3D = unlabeled_final$Statut_Enveloppe_3D,
    Regime_Geodesique_50D = unlabeled_final$Regime_Geodesique_50D
  ))
  tab_p1 <- tab_p1[tab_p1$Freq > 0, ]
  
  p1 <- ggplot(tab_p1, aes(x = Statut_Enveloppe_3D, y = Freq, fill = Regime_Geodesique_50D)) +
    geom_col(position = "stack", width = 0.7) +
    geom_text(aes(label = Freq), position = position_stack(vjust = 0.5), size = 3.5, color = "white", fontface = "bold") +
    labs(
      title = "Répartition topologique des 710 patientes non étiquetées",
      subtitle = "Enveloppes convexes 3D (Personne 2) x Trajets géodésiques en 50D (Personne 4)",
      x = "Position vis-à-vis des enveloppes convexes 3D",
      y = "Nombre de patientes",
      fill = "Comportement géodésique (50D)"
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 15, hjust = 1))
  
  ggsave("outputs_personne4/fig1_repartition_710_topologie.png", p1, width = 9.5, height = 5.5, dpi = 300)
  
  # Figure 2 : Espace ACP commun avec reclassification des 710
  ref_df <- df_hulls[df_hulls$Is_Labeled, ]
  p2 <- ggplot() +
    geom_point(data = ref_df, aes(x = PC1, y = PC2), color = "grey75", alpha = 0.4, size = 1.8) +
    geom_point(data = unlabeled_final, aes(x = PC1, y = PC2, color = Prediction_Finale_PAM50), alpha = 0.85, size = 2.2) +
    labs(
      title = "Reclassification des 710 patientes non étiquetées dans l'espace ACP",
      subtitle = "Gris = 521 références PAM50 | Couleurs = Classe attribuée (Enveloppes 3D + Géodésiques 50D)",
      x = "PC1", y = "PC2", color = "Classe prédite"
    ) +
    theme_minimal(base_size = 11)
  
  ggsave("outputs_personne4/fig2_reclassification_710_acp.png", p2, width = 9.5, height = 6, dpi = 300)
  
  # Figure 3 : Profil d'expression des marqueurs clés par classe prédite
  non_hyb <- unlabeled_final[!grepl("^Hybride", unlabeled_final$Prediction_Finale_PAM50), ]
  sub_expr_p3 <- expr_unlab_df[non_hyb$Unique_ID, c("ESR1", "PGR", "ERBB2", "MKI67", "KRT5")]
  long_p3 <- stack(sub_expr_p3)
  long_p3$Classe <- rep(non_hyb$Prediction_Finale_PAM50, times = 5)
  
  p3 <- ggplot(long_p3, aes(x = Classe, y = values, fill = ind)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.85) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    labs(
      title = "Validation biologique des 710 patientes reclassées (Marqueurs PAM50)",
      subtitle = "Expression standardisée (Z-score) de ESR1, PGR, ERBB2, MKI67 et KRT5 par classe prédite",
      x = "Sous-type PAM50 prédit",
      y = "Expression standardisée (Z-score)",
      fill = "Gène marqueur"
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  
  ggsave("outputs_personne4/fig3_validation_marqueurs_710.png", p3, width = 10, height = 5.5, dpi = 300)
} else {
  cat("Note : ggplot2 non installé, génération des graphiques en R base...\n")
  png("outputs_personne4/fig1_repartition_710_topologie.png", width = 1000, height = 600)
  par(mar = c(8, 5, 4, 2))
  barplot(table(unlabeled_final$Regime_Geodesique_50D, unlabeled_final$Statut_Enveloppe_3D),
          col = c("#2b5c8f", "#e67e22", "#c0392b", "#27ae60"), legend = TRUE,
          main = "Répartition topologique des 710 patientes non étiquetées", las = 2)
  dev.off()
}

# ------------------------------------------------------------------------------
# 5. AFFICHAGE DES RÉSULTATS EN CONSOLE
# ------------------------------------------------------------------------------
cat("\n=== 1. APPARTENANCE DES 710 AUX ENVELOPPES DE LA PERSONNE 2 ===\n")
print(table(unlabeled_final$Statut_Enveloppe_3D))

cat("\n=== 2. POSITION DES 710 SUR LES GÉODÉSIQUES 50D ===\n")
print(table(unlabeled_final$Regime_Geodesique_50D))

cat("\n=== 3. PRÉDICTION FINALE DES 710 PATIENTES ===\n")
print(table(unlabeled_final$Prediction_Finale_PAM50))

cat("\n=== 4. VALIDATION BIOLOGIQUE (Z-SCORES MOYENS PAR CLASSE PRÉDITE) ===\n")
print(validation_bio, row.names = FALSE)
