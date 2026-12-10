library(dplyr)
library(UpSetR)

# 1. Charger les 521 patientes de référence
df_hulls <- read.csv("data/processed/df_patients_with_hulls.csv", check.names = FALSE, stringsAsFactors = FALSE)
df_521 <- df_hulls %>% filter(PAM50 != "Unlabeled")

subtypes <- c("Luminal_A", "Luminal_B", "Basal_like", "HER2_enriched", "normal_like")

df_521$Combinaison_Exacte <- apply(df_521[, subtypes], 1, function(r) {
  actifs <- subtypes[which(as.logical(r))]
  if (length(actifs) == 0) "Aucune" else paste(actifs, collapse = " ∩ ")
})

# Ordre strict décroissant de l'UpSet
ordre_bars <- df_521 %>%
  count(Combinaison_Exacte, name = "Nb_Patientes") %>%
  arrange(desc(Nb_Patientes))

ordre_bars$Code_Lettre <- LETTERS[seq_len(nrow(ordre_bars))]
ordre_bars$Label_Complet <- paste0(ordre_bars$Code_Lettre, " : ", ordre_bars$Combinaison_Exacte, " (n=", ordre_bars$Nb_Patientes, ")")

# Palette officielle du groupe (A à G + Gris foncé #666666 pour H à R)
palette_groupe <- c(
  "#1F4E78", # A : Luminal_A (Bleu foncé)
  "#D62728", # B : Basal_like (Rouge)
  "#2CA02C", # C : Luminal_A ∩ Luminal_B (Vert émeraude)
  "#9467BD", # D : Luminal_B (Violet)
  "#E6AB02", # E : Luminal_A ∩ Basal_like (Jaune / Ocre)
  "#17BECF", # F : Luminal_B ∩ HER2_enriched (Cyan / Bleu clair)
  "#FF7F0E"  # G : HER2_enriched (Orange)
)

ordre_bars$Couleur_Hex <- ifelse(
  seq_len(nrow(ordre_bars)) <= 7,
  palette_groupe[seq_len(nrow(ordre_bars))],
  "#666666"
)

ordre_bars$Analyse_GO <- ifelse(ordre_bars$Nb_Patientes >= 19, "OUI (A-G)", "NON (n < 19)")

# Export des tables de correspondance pour Yuna (Gephi) et Charlotte (GO)
write.csv(ordre_bars, "results/tables/correspondance_categories_upset_521.csv", row.names = FALSE)

df_521_export <- df_521 %>%
  left_join(ordre_bars %>% select(Combinaison_Exacte, Code_Lettre, Label_Complet, Couleur_Hex, Analyse_GO),
            by = "Combinaison_Exacte")
write.csv(df_521_export, "results/tables/patients_521_avec_code_upset.csv", row.names = FALSE)

# 2. Génération de l'UpSet Plot avec les couleurs exactes des 7 premières barres
upset_521 <- df_521 %>%
  select(all_of(subtypes)) %>%
  mutate(across(everything(), ~ as.integer(as.logical(.)))) %>%
  as.data.frame()

bar_colors <- ordre_bars$Couleur_Hex

png("results/figures/fig4_upset_plot_521_colore.png", width = 2800, height = 1700, res = 300)
upset(
  upset_521,
  sets = subtypes,
  nsets = 5,
  nintersects = nrow(ordre_bars),
  order.by = "freq",
  decreasing = TRUE,
  mb.ratio = c(0.65, 0.35),
  main.bar.color = bar_colors,
  sets.bar.color = "#34495e",
  matrix.color = "#2c3e50",
  point.size = 3.5,
  line.size = 1.1,
  text.scale = c(1.5, 1.3, 1.3, 1.1, 1.4, 1.3),
  mainbar.y.label = "Nombre de patientes (Cohorte 521)",
  sets.x.label = "Effectif par enveloppe"
)
dev.off()

cat("\n>>> UpSet plot coloré généré : results/figures/fig4_upset_plot_521_colore.png <<<\n")
