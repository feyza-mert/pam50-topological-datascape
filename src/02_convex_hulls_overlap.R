library(ggplot2)
library(dplyr)
library(tidyr)

# 1. Chargement des sorties de P2
df <- read.csv("data/processed/df_patients_with_hulls.csv", stringsAsFactors = FALSE)
mat <- read.csv("data/processed/matrice_chevauchement.csv", row.names = 1, check.names = FALSE)

# Calcul du statut topologique à partir des 5 colonnes booléennes d'enveloppes
hull_cols <- c("Luminal_A", "Luminal_B", "Basal_like", "HER2_enriched", "normal_like")
df <- df %>%
  mutate(
    nb_enveloppes = rowSums(across(all_of(hull_cols), ~ as.logical(.)), na.rm = TRUE),
    Statut_Topologique = case_when(
      nb_enveloppes == 0 ~ "Hors enveloppe (Périphérie)",
      nb_enveloppes == 1 ~ "Pure (1 enveloppe)",
      nb_enveloppes >= 2 ~ "Hybride (Chevauchement)"
    )
  )

df_labeled <- df %>% filter(Status == "Labeled (521)")

pam50_colors <- c(
  "Luminal_A"     = "#2b5c8f",
  "Luminal_B"     = "#5da5da",
  "HER2_enriched" = "#d95f02",
  "Basal_like"    = "#e41a1c",
  "normal_like"   = "#4daf4a"
)

# Enveloppes convexes 2D (PC1 vs PC2 et PC1 vs PC3) sur les 521 références
hulls_12 <- df_labeled %>% group_by(PAM50) %>% slice(chull(PC1, PC2))
hulls_13 <- df_labeled %>% group_by(PAM50) %>% slice(chull(PC1, PC3))

# FIGURE 1A : Enveloppes convexes PC1 vs PC2
p1_12 <- ggplot(df_labeled, aes(x = PC1, y = PC2, color = PAM50, fill = PAM50)) +
  geom_polygon(data = hulls_12, alpha = 0.16, linewidth = 0.9) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = pam50_colors, name = "Sous-type PAM50") +
  scale_fill_manual(values = pam50_colors, name = "Sous-type PAM50") +
  theme_minimal(base_size = 13) +
  labs(
    title = "Enveloppes convexes Datascape dans l'espace ACP (PC1 vs PC2)",
    subtitle = "Patientes de référence (n = 521)",
    x = "PC1", y = "PC2"
  )
ggsave("data/processed/fig1a_enveloppes_PC1_PC2.png", p1_12, width = 9, height = 6.5, dpi = 300, bg = "white")

# FIGURE 1B : Enveloppes convexes PC1 vs PC3 (séparation Basal-like vs continuum Luminal)
p1_13 <- ggplot(df_labeled, aes(x = PC1, y = PC3, color = PAM50, fill = PAM50)) +
  geom_polygon(data = hulls_13, alpha = 0.16, linewidth = 0.9) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = pam50_colors, name = "Sous-type PAM50") +
  scale_fill_manual(values = pam50_colors, name = "Sous-type PAM50") +
  theme_minimal(base_size = 13) +
  labs(
    title = "Enveloppes convexes Datascape dans l'espace ACP (PC1 vs PC3)",
    subtitle = "Isolement du pôle Basal-like vs continuum Luminal A / Luminal B / HER2",
    x = "PC1", y = "PC3"
  )
ggsave("data/processed/fig1b_enveloppes_PC1_PC3.png", p1_13, width = 9, height = 6.5, dpi = 300, bg = "white")

# FIGURE 2 : Pures vs Hybrides (sur les 521 références)
p2_statut <- ggplot(df_labeled, aes(x = PC1, y = PC3, color = Statut_Topologique)) +
  geom_polygon(data = hulls_13, aes(group = PAM50), fill = NA, color = "grey65", linetype = "dashed", linewidth = 0.6) +
  geom_point(size = 2.2, alpha = 0.9) +
  scale_color_manual(
    values = c(
      "Pure (1 enveloppe)"          = "#1b9e77",
      "Hybride (Chevauchement)"     = "#d95f02",
      "Hors enveloppe (Périphérie)" = "#7570b3"
    ),
    name = "Statut topologique"
  ) +
  theme_minimal(base_size = 13) +
  labs(
    title = "Patientes Pures vs Hybrides au sein des enveloppes PAM50",
    subtitle = "Identification des états intermédiaires pour l'analyse différentielle et GO",
    x = "PC1", y = "PC3"
  )
ggsave("data/processed/fig2_pures_vs_hybrides_PC1_PC3.png", p2_statut, width = 9.5, height = 6.5, dpi = 300, bg = "white")

# FIGURE 3 : Heatmap de la matrice de chevauchement
mat_long <- mat %>%
  tibble::rownames_to_column("SousType_Origine") %>%
  pivot_longer(-SousType_Origine, names_to = "Enveloppe_Hote", values_to = "Pourcentage")

p3_heat <- ggplot(mat_long, aes(x = Enveloppe_Hote, y = SousType_Origine, fill = Pourcentage)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(round(Pourcentage, 1), "%")), color = "black", size = 4.2, fontface = "bold") +
  scale_fill_gradient(low = "#f7fbff", high = "#2171b5", name = "% inclus") +
  theme_minimal(base_size = 13) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1)) +
  labs(
    title = "Matrice de chevauchement des enveloppes convexes 3D (%)",
    x = "Enveloppe convexe hôte", y = "Sous-type PAM50 d'origine"
  )
ggsave("data/processed/fig3_heatmap_chevauchement.png", p3_heat, width = 8.5, height = 6, dpi = 300, bg = "white")

cat("Les 4 figures ont été sauvegardées dans data/processed/ !\n")