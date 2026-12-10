library(dplyr)
library(tidyr)
library(ggplot2)

# ==============================================================================
# PARTIE 1 : HEATMAP D'ACTIVITÉ Z-SCORE SUR LES 7 CATÉGORIES UPSET (A à G)
# ==============================================================================

patients_521 <- read.csv("results/tables/patients_521_avec_code_upset.csv", check.names = FALSE, stringsAsFactors = FALSE)
expr <- read.csv("data/processed/expr_50genes_clean.csv", check.names = FALSE, stringsAsFactors = FALSE)

best_n <- 0
best_pair <- c(NA, NA)
for (c1 in colnames(patients_521)) {
  for (c2 in colnames(expr)) {
    n_match <- length(intersect(as.character(patients_521[[c1]]), as.character(expr[[c2]])))
    if (n_match > best_n) {
      best_n <- n_match
      best_pair <- c(c1, c2)
    }
  }
}

if (best_n == 0 && file.exists("pam50_final_all_samples.tsv")) {
  expr <- read.delim("pam50_final_all_samples.tsv", check.names = FALSE, stringsAsFactors = FALSE)
  for (c1 in colnames(patients_521)) {
    for (c2 in colnames(expr)) {
      n_match <- length(intersect(as.character(patients_521[[c1]]), as.character(expr[[c2]])))
      if (n_match > best_n) {
        best_n <- n_match
        best_pair <- c(c1, c2)
      }
    }
  }
}

patients_521$join_key <- as.character(patients_521[[best_pair[1]]])
expr$join_key <- as.character(expr[[best_pair[2]]])

codes_retenus <- c("A", "B", "C", "D", "E", "F", "G")
labels_ordonnes <- c(
  "A\nLumA pur\n(n=170)",
  "B\nBasal pur\n(n=77)",
  "C\nLumA ∩ LumB\n(n=71)",
  "D\nLumB pur\n(n=68)",
  "E\nLumA ∩ Basal\n(n=26)",
  "F\nLumB ∩ HER2\n(n=23)",
  "G\nHER2 pur\n(n=19)"
)
map_code_label <- setNames(labels_ordonnes, codes_retenus)

pathways <- list(
  "Cycle cellulaire & Mitose"            = c("MKI67", "CCNB1", "BIRC5", "AURKA", "CDC20", "UBE2C", "PTTG1", "CENPF", "CEP55", "NDC80", "NUF2", "RRM2", "TYMS", "EXO1", "ANLN", "MELK", "MYBL2", "CCNE1", "ORC6"),
  "Voie des récepteurs hormonaux"        = c("ESR1", "PGR", "FOXA1", "GATA3", "BCL2", "NAT1", "MLPH", "MAPT", "CXXC5", "SLC39A6"),
  "Différenciation épithéliale/Kératine" = c("KRT5", "KRT14", "KRT17", "EGFR", "FOXC1", "MIA", "SFRP1", "ACTR3B", "PHGDH"),
  "Signalisation HER2 / ERBB2"           = c("ERBB2", "GRB7", "FGFR4", "TMEM45B")
)

find_gene_cols <- function(gene_list, all_cols) {
  matched <- unlist(lapply(gene_list, function(g) {
    grep(paste0("(^|[^A-Za-z0-9])", g, "($|[^A-Za-z0-9])"), all_cols, ignore.case = TRUE, value = TRUE)
  }))
  unique(matched)
}

df_all_521 <- inner_join(patients_521[, c("join_key", "Code_Lettre")], expr, by = "join_key")
all_matched_genes <- unique(unlist(lapply(pathways, find_gene_cols, all_cols = colnames(df_all_521))))

expr_z_all <- df_all_521 %>%
  select(Code_Lettre, all_of(all_matched_genes)) %>%
  mutate(across(-Code_Lettre, ~ as.numeric(scale(as.numeric(.))))) %>%
  filter(Code_Lettre %in% codes_retenus)

score_list <- lapply(names(pathways), function(pw) {
  g_sub <- find_gene_cols(pathways[[pw]], colnames(expr_z_all))
  rowMeans(expr_z_all[, g_sub, drop = FALSE], na.rm = TRUE)
})
names(score_list) <- names(pathways)
score_mat <- as.data.frame(score_list, check.names = FALSE)
score_mat$Code_Lettre <- expr_z_all$Code_Lettre

score_df <- score_mat %>%
  group_by(Code_Lettre) %>%
  summarise(across(everything(), ~ mean(., na.rm = TRUE))) %>%
  pivot_longer(-Code_Lettre, names_to = "Voie_GO", values_to = "Score") %>%
  mutate(
    Categorie_X = factor(map_code_label[Code_Lettre], levels = labels_ordonnes),
    Voie_GO     = factor(Voie_GO, levels = rev(names(pathways)))
  )

p1 <- ggplot(score_df, aes(x = Categorie_X, y = Voie_GO, fill = Score)) +
  geom_tile(color = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.2f", Score)), size = 4.2, fontface = "bold",
            color = ifelse(abs(score_df$Score) > 0.65, "white", "black")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, name = "Score Z\nmoyen") +
  labs(
    title = "Activité des processus biologiques (Z-score moyen) — Ordre strict UpSet (A à G)",
    subtitle = "Catégories avec effectif suffisant (n >= 19) ; barres H-R (n < 19) exclues par manque de puissance",
    x = "Catégories topologiques ordonnées selon l'UpSet plot",
    y = "Processus biologique (GO:BP)"
  ) +
  theme_minimal(base_size = 11.5) +
  theme(
    axis.text.x   = element_text(face = "bold", size = 9.5, lineheight = 1.15),
    axis.text.y   = element_text(face = "bold", size = 10.5),
    axis.title.x  = element_text(margin = margin(t = 10)),
    plot.title    = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 10),
    plot.margin   = margin(12, 20, 12, 12),
    panel.grid    = element_blank()
  )

ggsave("results/figures/fig4_go_zscore_heatmap_A_to_G.png", p1, width = 13.5, height = 5.6, dpi = 300)

# ==============================================================================
# PARTIE 2 : HEATMAP GO:BP DES CHEVAUCHEMENTS ALIGNÉE SUR LES CODES C, E, F
# ==============================================================================

csv_path <- "data/processed/gProfiler_chevauchements_multiquery.csv"
first_line <- readLines(csv_path, n = 1)
df_go <- if (grepl(";", first_line)) {
  read.csv2(csv_path, check.names = TRUE, stringsAsFactors = FALSE)
} else {
  read.csv(csv_path, check.names = TRUE, stringsAsFactors = FALSE)
}

bp <- df_go %>% filter(source == "GO:BP", term_name != "biological_process")
p_cols <- colnames(bp)[grepl("p_adj", colnames(bp), ignore.case = TRUE) & !grepl("color", colnames(bp), ignore.case = TRUE)]

noms_alignes <- c(
  "C1\nLumA -> LumB\n(Cat. C, n=31/71)",
  "C2\nLumB -> LumA\n(Cat. C, n=38/71)",
  "EXCLU_L",
  "F\nLumB ∩ HER2\n(Cat. F, n=23)",
  "E\nLumA ∩ Basal\n(Cat. E, n=26)"
)
names(p_cols) <- noms_alignes

p_cols_retenus <- p_cols[c(
  "C1\nLumA -> LumB\n(Cat. C, n=31/71)",
  "C2\nLumB -> LumA\n(Cat. C, n=38/71)",
  "E\nLumA ∩ Basal\n(Cat. E, n=26)",
  "F\nLumB ∩ HER2\n(Cat. F, n=23)"
)]

top_terms <- c()
for (col in p_cols_retenus) {
  vals <- suppressWarnings(as.numeric(bp[[col]]))
  idx  <- which(!is.na(vals) & vals < 0.05)
  if (length(idx) > 0) {
    top_idx <- idx[order(vals[idx])][1:min(3, length(idx))]
    top_terms <- unique(c(top_terms, bp$term_name[top_idx]))
  }
}

map_labels <- setNames(names(p_cols_retenus), unname(p_cols_retenus))

plot_df <- bp %>%
  filter(term_name %in% top_terms) %>%
  select(term_name, all_of(unname(p_cols_retenus))) %>%
  mutate(across(-term_name, ~ suppressWarnings(as.numeric(.)))) %>%
  pivot_longer(-term_name, names_to = "Condition", values_to = "padj") %>%
  mutate(
    Score = ifelse(is.na(padj) | padj >= 0.05, 0, pmin(-log10(padj), 20)),
    Label_X = factor(map_labels[Condition], levels = names(p_cols_retenus)),
    term_name = factor(term_name, levels = rev(top_terms))
  )

p2 <- ggplot(plot_df, aes(x = Label_X, y = term_name, fill = Score)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.1f", Score)), size = 3.8, fontface = "bold",
            color = ifelse(plot_df$Score > 10, "white", "black")) +
  scale_fill_distiller(palette = "YlGnBu", direction = 1, name = expression(-log[10](p[adj]))) +
  labs(
    title = "Processus biologiques GO:BP enrichis aux intersections retenues (Catégories C, E, F)",
    subtitle = "Ordonnées selon l'UpSet plot (HER2 ∩ Basal exclu car n < 19)",
    x = "Intersections topologiques retenues (seuil n >= 19)",
    y = "Processus biologique (GO:BP)"
  ) +
  theme_minimal(base_size = 11.5) +
  theme(
    axis.text.x   = element_text(face = "bold", size = 9.5, lineheight = 1.15),
    axis.text.y   = element_text(face = "bold"),
    axis.title.x  = element_text(margin = margin(t = 10)),
    plot.title    = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 10),
    plot.margin   = margin(12, 20, 12, 12),
    panel.grid    = element_blank()
  )

ggsave("results/figures/fig5_go_enrichment_intersections.png", p2, width = 12, height = 6.2, dpi = 300)
cat("\n>>> SUCCES : Les 2 heatmaps corrigees ont ete generees ! <<<\n")
