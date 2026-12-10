library(png)
library(grid)

img <- readPNG("results/figures/fig4_upset_plot_521_colore.png")
h <- dim(img)[1]
w <- dim(img)[2]

out_file <- "results/figures/fig3_upset_topology_521.png"
png(out_file, width = w, height = h, res = 300)
grid.newpage()
grid.raster(img, width = unit(1, "npc"), height = unit(1, "npc"))

# Coordonnees X des 7 premieres colonnes (A a G)
x_pos <- c(0.376, 0.410, 0.443, 0.477, 0.511, 0.545, 0.579)

# Coordonnees Y des 5 lignes de la matrice (de bas en haut : Luminal_A, Luminal_B, Basal_like, HER2_enriched, normal_like)
y_rows <- c(0.105, 0.160, 0.215, 0.270, 0.325)

# Couleurs exactes des 7 premieres barres
cols <- c("#1F4E78", "#D62728", "#2CA02C", "#9467BD", "#E6AB02", "#17BECF", "#FF7F0E")

# Lignes actives par colonne (1=LumA, 2=LumB, 3=Basal, 4=HER2, 5=normal)
actives <- list(
  c(1),       # A : Luminal_A
  c(3),       # B : Basal_like
  c(1, 2),    # C : Luminal_A x Luminal_B
  c(2),       # D : Luminal_B
  c(1, 3),    # E : Luminal_A x Basal_like
  c(2, 4),    # F : Luminal_B x HER2_enriched
  c(4)        # G : HER2_enriched
)

# 0. Colorer les traits de liaison et les points de la matrice pour A a G
for (i in seq_along(x_pos)) {
  rows <- actives[[i]]
  if (length(rows) > 1) {
    grid.lines(
      x = unit(c(x_pos[i], x_pos[i]), "npc"),
      y = unit(c(min(y_rows[rows]), max(y_rows[rows])), "npc"),
      gp = gpar(col = cols[i], lwd = 3.2)
    )
  }
  for (r in rows) {
    grid.points(
      x = unit(x_pos[i], "npc"),
      y = unit(y_rows[r], "npc"),
      pch = 19,
      size = unit(3.6, "mm"),
      gp = gpar(col = cols[i])
    )
  }
}

# 1. Ligne pointillee entre barre 7 (19, orange) et barre 8 (17, gris)
x_seuil <- 0.596
grid.lines(
  x = unit(c(x_seuil, x_seuil), "npc"),
  y = unit(c(0.06, 0.96), "npc"),
  gp = gpar(col = "#333333", lty = "dashed", lwd = 2.5)
)

# 2. Texte du seuil en haut a droite
grid.text(
  label = "Seuil n >= 19 :\ncategories a droite non analysees\n(effectif insuffisant)",
  x = unit(x_seuil + 0.015, "npc"),
  y = unit(0.955, "npc"),
  just = c("left", "top"),
  gp = gpar(col = "#333333", fontsize = 9.5, fontface = "bold")
)

# 3. Lettres A a G bien degagees AU-DESSUS des chiffres
lettres <- c("A", "B", "C", "D", "E", "F", "G")
y_pos   <- c(0.945, 0.660, 0.642, 0.633, 0.508, 0.499, 0.487)

for (i in seq_along(lettres)) {
  grid.text(
    label = lettres[i],
    x = unit(x_pos[i], "npc"),
    y = unit(y_pos[i], "npc"),
    just = c("center", "bottom"),
    gp = gpar(col = "#111111", fontsize = 11.5, fontface = "bold")
  )
}

# 4. Encadre de legende
grid.roundrect(
  x = unit(0.80, "npc"), y = unit(0.625, "npc"),
  width = unit(0.37, "npc"), height = unit(0.32, "npc"),
  gp = gpar(fill = "white", col = "#cccccc", lwd = 1.5)
)

legende_txt <- paste(
  "Legende des categories (Cohorte 521) :",
  "A : Luminal_A pur (n=170) - Bleu fonce",
  "B : Basal_like pur (n=77) - Rouge",
  "C : Luminal_A x Luminal_B (n=71) - Vert",
  "D : Luminal_B pur (n=68) - Violet",
  "E : Luminal_A x Basal_like (n=26) - Jaune",
  "F : Luminal_B x HER2 (n=23) - Cyan",
  "G : HER2_enriched pur (n=19) - Orange",
  "H-R : Autres (n < 19) - Gris fonce",
  sep = "\n"
)

grid.text(
  label = legende_txt,
  x = unit(0.628, "npc"),
  y = unit(0.768, "npc"),
  just = c("left", "top"),
  gp = gpar(col = "#222222", fontsize = 8.0, lineheight = 1.22)
)

dev.off()
cat("OK GENEREE :", out_file, "\n")
