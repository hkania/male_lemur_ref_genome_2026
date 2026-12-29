# This R script was used to generate the Y chromosome schematic with gene locations.
# The schematic was then further edited in a figure editor (to edit fonts) to produce the final figure.
library(dplyr)
library(grid)
library(readxl)

#ADD IN GENE TABLE
genes <- read_excel("plotting/data/genes_table.xlsx")
genes <- genes %>%
  add_row(
    Name = "SD",
    Start = 10069000,
    End = 10259797,
    Category = "SD"
  )

genes <- genes %>% filter(Start > 0)

genes <- genes[order(genes$Start), ]
chr_length <- 10270627

genes <- genes[order(genes$Start), ]

#ADD IN COLORS
category_colors <- c(
  "Y" = "#4477AA",
  "PAR" = "#F28E2B",
  "X" = "#EE6677",
  "SD" = "#228833"
)

#Set the plot layout
chr_x <- 0.15
label_x <- 0.27
label_right <- 0.97

chr_length <- 10270627
#Add space for chromosome labels
y_min <- chr_length * 0.04
y_max <- chr_length * 0.96

#Calculate label spacing in genomic units
label_spacing <- chr_length * 0.035

#Sort genes by genomic position
genes <- genes[order(genes$Start), ]

#Assign non-overlapping label positions
label_y <- numeric(nrow(genes))
last_y <- y_min - label_spacing

for (i in seq_len(nrow(genes))) {
  
  gene_mid <- (genes$Start[i] + genes$End[i]) / 2
  
  proposed_y <- max(gene_mid, last_y + label_spacing)
  
  label_y[i] <- proposed_y
  last_y <- proposed_y
}

#If labels exceed available space, distribute evenly
if (max(label_y) > y_max) {
  label_y <- seq(y_min, y_max, length.out = nrow(genes))
}

pushViewport(viewport(
  x = 0.5,
  y = 0.5,
  width = 0.95,
  height = 0.95,
  xscale = c(0, 1),
  yscale = c(-chr_length * 0.03, chr_length * 1.03),
  clip = "on"
))

#Build the chromosome background in grey
grid.roundrect(
  x = chr_x,
  y = chr_length / 2,
  width = 0.055,
  height = chr_length,
  r = unit(0.025, "native"),
  default.units = "native",
  gp = gpar(fill = "grey90", col = NA)
)

#Add in the genes, coloring by how they were identified (M. murinus X or human Y)
for (i in seq_len(nrow(genes))) {
  
  grid.rect(
    x = chr_x,
    y = (genes$Start[i] + genes$End[i]) / 2,
    width = 0.055,
    height = max(genes$End[i] - genes$Start[i], chr_length * 0.001),
    default.units = "native",
    gp = gpar(
      fill = category_colors[as.character(genes$Category[i])],
      col = NA
    )
  )
}

#Add in lines and labels for genes
for (i in seq_len(nrow(genes))) {
  
  if (genes$Category[i] == "PAR") next
  if (genes$Category[i] == "PAR_sub") next
  if (genes$Category[i] == "PAR_broke") next
  
  gene_mid <- (genes$Start[i] + genes$End[i]) / 2
  
  elbow_x <- 0.23
  
  grid.lines(
    x = unit(c(chr_x + 0.03, elbow_x, label_x - 0.015), "native"),
    y = unit(c(gene_mid, gene_mid, label_y[i]), "native"),
    gp = gpar(lwd = 0.6, col = category_colors[as.character(genes$Category[i])])
  )
  
  grid.text(
    genes$Name[i],
    x = label_x,
    y = label_y[i],
    default.units = "native",
    just = "left",
    gp = gpar(
      fontsize = 8,
      col = category_colors[as.character(genes$Category[i])]
    )
  )
}

#Add in PAR label  (note that genes here does not refer to real genes, just the start
#and stop positions of the putative PAR we identified with minimap2)
par_genes <- genes[genes$Category == "PAR", ]

if (nrow(par_genes) > 0) {
  
  par_mid <- (min(par_genes$Start) + max(par_genes$End)) / 2
  
  grid.text(
    "PAR",
    x = chr_x - 0.06,
    y = par_mid,
    default.units = "native",
    just = "right",
    gp = gpar(
      fontsize = 9,
      fontface = "bold",
      col = category_colors["PAR"]
    )
  )
}

#Add in the chromosome outline
grid.roundrect(
  x = chr_x,
  y = chr_length / 2,
  width = 0.055,
  height = chr_length,
  r = unit(0.025, "native"),
  default.units = "native",
  gp = gpar(fill = NA, col = "grey30", lwd = 1.2)
)

par_region <- genes %>% filter(Category == "PAR")

scale_x <- 0.095
tick_len <- 0.012

# Generate ticks every 1 Mb (1,000,000 bp) up to chr_length
tick_positions <- seq(0, floor(chr_length / 1e6) * 1e6, by = 1e6)
grid.lines(
  x = c(scale_x, scale_x),
  y = c(0, chr_length),
  default.units = "native",
  gp = gpar(col = "black", lwd = 1)
)
grid.segments(
  x0 = scale_x - tick_len,
  x1 = scale_x,
  y0 = tick_positions,
  y1 = tick_positions,
  default.units = "native",
  gp = gpar(col = "black", lwd = 1)
)

grid.text(
  label = paste0(tick_positions / 1e6, " Mb"),
  x = scale_x - tick_len - 0.008,
  y = tick_positions,
  just = "right",
  default.units = "native",
  gp = gpar(fontsize = 8, col = "black")
)

dev.copy2pdf(file = "plotting/raw_plots/Y_schematic.pdf", width = 8, height = 11)
