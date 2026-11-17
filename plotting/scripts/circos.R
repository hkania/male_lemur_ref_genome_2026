#This script was used to build circos plots with the human hg38 genome. The plot
#was further edited in a figure editor for clarity.

#LOAD PACKAGES
library(circlize)
library(dplyr)
library(tidyverse)
library(RColorBrewer)
library(grid)

################# Hops haplotype 1
coords_hops_hap1 <- read_tsv("plotting/data/hops_hap1_cln.coords", col_names = FALSE)
colnames(coords_hops_hap1) <- c("ref_start", "ref_end", "qry_start", "qry_end", 
                          "ref_len", "qry_len", "identity", "V1", "V2", "V3", "V4", "ref", "qry")

hum_size <- read_tsv("plotting/data/human_len.tsv", col_names = FALSE)
hum_size <- hum_size %>% rename(chr = X1) %>%  rename(len = X2)

hops_hap1_size <- read_tsv("plotting/data/hops_hap1_len.tsv", col_names = FALSE)
hops_hap1_size <- hops_hap1_size %>% rename(chr = X1) %>%  rename(len = X2)

coords_hops_hap1 <- coords_hops_hap1 %>% mutate(aln_length = abs(ref_end - ref_start))
coords_hops_hap1 <- coords_hops_hap1 %>% group_by(qry) %>% slice_max(order_by = aln_length, n = 5000) %>%  ungroup()

#Show select 3-5 chromosomes of Hops Assemblies Compared to Human
hops_hap1_4_24_28_32 <- subset(coords_hops_hap1, qry %in% c("CHROMOSOME_24", "CHROMOSOME_28", "CHROMOSOME_4", "CHROMOSOME_32", "CHROMOSOME_30"))
hops_hap1_4_24_28_32 <- subset(hops_hap1_4_24_28_32, ref %in% c("chr02", "chr04", "chr03", "chr21", "chr19"))

hops_hap1_4_24_28_32 <- hops_hap1_4_24_28_32 %>%
  arrange(qry, qry_start) %>%
  group_by(qry) %>%
  mutate(
    gap = qry_start - lag(qry_end, default = first(qry_start)),
    block = cumsum(replace_na(gap > 100, FALSE))
  ) %>%
  group_by(qry, block) %>%
  mutate(
    block_length = sum(aln_length),
    n_alignments = n()
  ) %>%
  ungroup() %>%
  filter(block_length >= 2000)

valid_chroms <- unique(c(hops_hap1_4_24_28_32$ref, hops_hap1_4_24_28_32$qry))
sectors <- rbind(hops_hap1_size, hum_size)
sectors$start <- 0
sectors <- sectors[c("chr", "start", "len")]
sectors <- subset(sectors, chr %in% valid_chroms)

links <- hops_hap1_4_24_28_32 %>% 
  select(ref, ref_start, ref_end, qry, qry_start, qry_end) %>%
  rename(chr1 = ref, start1 = ref_start, end1 = ref_end,
         chr2 = qry, start2 = qry_start, end2 = qry_end)

links <- links %>%
  dplyr::mutate(start1 = as.numeric(start1), end1 = as.numeric(end1),
                start2 = as.numeric(start2), end2 = as.numeric(end2))

links <- subset(links, chr1 %in% valid_chroms)
links <- subset(links, chr2 %in% valid_chroms)

human_regions <- links[, c("chr1", "start1", "end1")]
hops_hap1_regions <-  links[, c("chr2", "start2", "end2")]

human_regions <- human_regions %>% rename(chr = chr1) %>% rename(start = start1) %>% rename(end = end1)
hops_hap1_regions <- hops_hap1_regions %>% rename(chr = chr2) %>% rename(start = start2) %>% rename(end = end2)

hops_hap1_regions$chr <- str_replace(hops_hap1_regions$chr, "CHROMOSOME_", "Chr")
sectors$chr <- str_replace(sectors$chr, "CHROMOSOME_", "Chr")

unique_hops_hap1_scaff <- unique(hops_hap1_regions$chr)
tol_bright <- c(
  "#4477AA",
  "#EE6677",
  "#228833",
  "#CCBB44",
  "#66CCEE",
  "#AA3377",
  "#BBBBBB"
)
color_palette <- setNames(rep(tol_bright, length.out = length(unique_hops_hap1_scaff)),unique_hops_hap1_scaff)
scaff_colors <- setNames(color_palette, unique_hops_hap1_scaff)
print(color_palette)
link_colors <- color_palette[hops_hap1_regions$chr]
chr_colors <- c(
  "Chr24" = "#4477AA",
  "Chr28" = "#EE6677",
  "Chr30" = "#228833",
  "Chr32" = "#CCBB44",
  "Chr4"  = "#66CCEE",
  "chr03" = "grey",
  "chr02" = "grey",
  "chr04" = "grey",
  "chr19" = "grey"
)
sector_order <- get.all.sector.index()
chr_colors_ordered <- chr_colors[sector_order]

circos.clear()
circos.par("track.height" = 0.1, cell.padding = c(0.02, 0, 0.02, 0))
circos.genomicInitialize(sectors, plotType = NULL)
circos.track(ylim = c(0,1), 
             panel.fun = function(x, y) {
               circos.text(CELL_META$xcenter, 
                           CELL_META$ylim[2] + mm_y(2), 
                           gsub(".*chr", "", CELL_META$sector.index),
                           cex = 0.6, niceFacing = TRUE)},
             track.height = mm_h(1), 
             cell.padding = c(0, 0, 0, 0), 
             bg.border = NA)

circos.track(ylim = c(0, 1), bg.col = chr_colors_ordered, bg.border = "white")
circos.genomicLink(human_regions, hops_hap1_regions, col = link_colors)

#ADD TITLE
title("Hops Hap1 Top 5000 Alignments per Human Chromosome", cex = 0.6)

#ADD LEGEND BOX
grid.rect(x = unit(0.845, "npc"), y = unit(0.90, "npc"),
          width = unit(3.5, "lines"), height = unit(3, "lines"),
          gp = gpar(fill = "white", col = "black"))

#ADD Human LABEL
grid.rect(x = unit(0.870, "npc"), y = unit(0.915, "npc"),
          width = unit(0.4, "lines"), height = unit(0.4, "lines"),
          gp = gpar(fill = "#009988", col = "black"))
grid.text("Human",
          x = unit(0.818, "npc"), y = unit(0.915, "npc"),
          just = "left", gp = gpar(fontsize = 10))

#ADD Hops LABEL
grid.rect(x = unit(0.870, "npc"), y = unit(0.885, "npc"),
          width = unit(0.4, "lines"), height = unit(0.4, "lines"),
          gp = gpar(fill = "#AA3377", col = "black"))
grid.text("Hops",
          x = unit(0.818, "npc"), y = unit(0.885, "npc"),
          just = "left", gp = gpar(fontsize = 10))

#SAVE PDF
dev.copy(pdf, 'plotting/raw_plots/Hops_synt.pdf', width = 8, height = 8)
dev.off()

################# Inina Haplotype 1
coords_inina_hap1 <- read_tsv("plotting/data/inina_mat_cln.coords", col_names = FALSE)
colnames(coords_inina_hap1) <- c("ref_start", "ref_end", "qry_start", "qry_end", 
                                "ref_len", "qry_len", "identity", "V1", "V2", "V3", "V4", "ref", "qry")

hum_size <- read_tsv("plotting/data/human_len.tsv", col_names = FALSE)
hum_size <- hum_size %>% rename(chr = X1) %>%  rename(len = X2)

inina_hap1_size <- read_tsv("plotting/data/inina_mat_len.tsv", col_names = FALSE)
inina_hap1_size <- inina_hap1_size %>% rename(chr = X1) %>%  rename(len = X2)

coords_inina_hap1 <- coords_inina_hap1 %>% mutate(aln_length = abs(ref_end - ref_start))
coords_inina_hap1 <- coords_inina_hap1 %>% group_by(qry) %>% slice_max(order_by = aln_length, n = 5000) %>%  ungroup()

inina_hap1_4_24_28_32 <- subset(coords_inina_hap1, qry %in% c("CHROMOSOME_24", "CHROMOSOME_28", "CHROMOSOME_4", "CHROMOSOME_32", "CHROMOSOME_30"))
inina_hap1_4_24_28_32 <- subset(inina_hap1_4_24_28_32, ref %in% c("chr03", "chr08", "chr11", "chr21", "chr19"))

inina_hap1_4_24_28_32 <- inina_hap1_4_24_28_32 %>%
  arrange(qry, qry_start) %>%
  group_by(qry) %>%
  mutate(
    gap = qry_start - lag(qry_end, default = first(qry_start)),
    block = cumsum(replace_na(gap > 100, FALSE))
  ) %>%
  group_by(qry, block) %>%
  mutate(
    block_length = sum(aln_length),
    n_alignments = n()
  ) %>%
  ungroup() %>%
  filter(block_length >= 2000)

valid_chroms <- unique(c(inina_hap1_4_24_28_32$ref, inina_hap1_4_24_28_32$qry))
sectors <- rbind(inina_hap1_size, hum_size)
sectors$start <- 0
sectors <- sectors[c("chr", "start", "len")]
sectors <- subset(sectors, chr %in% valid_chroms)

links <- inina_hap1_4_24_28_32 %>% 
  select(ref, ref_start, ref_end, qry, qry_start, qry_end) %>%
  rename(chr1 = ref, start1 = ref_start, end1 = ref_end,
         chr2 = qry, start2 = qry_start, end2 = qry_end)

links <- links %>%
  dplyr::mutate(start1 = as.numeric(start1), end1 = as.numeric(end1),
                start2 = as.numeric(start2), end2 = as.numeric(end2))

links <- subset(links, chr1 %in% valid_chroms)
links <- subset(links, chr2 %in% valid_chroms)

human_regions <- links[, c("chr1", "start1", "end1")]
inina_hap1_regions <-  links[, c("chr2", "start2", "end2")]

human_regions <- human_regions %>% rename(chr = chr1) %>% rename(start = start1) %>% rename(end = end1)
inina_hap1_regions <- inina_hap1_regions %>% rename(chr = chr2) %>% rename(start = start2) %>% rename(end = end2)

inina_hap1_regions$chr <- str_replace(inina_hap1_regions$chr, "CHROMOSOME_", "Chr")
sectors$chr <- str_replace(sectors$chr, "CHROMOSOME_", "Chr")

unique_inina_hap1_scaff <- unique(inina_hap1_regions$chr)
tol_bright <- c(
  "#4477AA",
  "#EE6677",
  "#228833",
  "#CCBB44",
  "#66CCEE",
  "#AA3377",
  "#BBBBBB"
)
color_palette <- setNames(rep(tol_bright, length.out = length(unique_inina_hap1_scaff)),unique_inina_hap1_scaff)
scaff_colors <- setNames(color_palette, unique_inina_hap1_scaff)
print(color_palette)
link_colors <- color_palette[inina_hap1_regions$chr]
print(link_colors)
chr_colors <- c(
  "Chr24" = "#4477AA",
  "Chr28" = "#EE6677",
  "Chr30" = "#228833",
  "Chr32" = "#CCBB44",
  "Chr4"  = "#66CCEE",
  "chr03" = "grey",
  "chr08" = "grey",
  "chr11" = "grey",
  "chr19" = "grey",
  "chr21" = "grey"
)
sector_order <- get.all.sector.index()
chr_colors_ordered <- chr_colors[sector_order]

circos.clear()
circos.par("track.height" = 0.1, cell.padding = c(0.02, 0, 0.02, 0))
circos.genomicInitialize(sectors, plotType = NULL)
circos.track(ylim = c(0,1), 
             panel.fun = function(x, y) {
               circos.text(CELL_META$xcenter, 
                           CELL_META$ylim[2] + mm_y(2), 
                           gsub(".*chr", "", CELL_META$sector.index),
                           cex = 0.6, niceFacing = TRUE)},
             track.height = mm_h(1), 
             cell.padding = c(0, 0, 0, 0), 
             bg.border = NA)

circos.track(ylim = c(0, 1), bg.col = chr_colors_ordered, bg.border = "white")
circos.genomicLink(human_regions, inina_hap1_regions, col = link_colors)

#ADD TITLE
title("Mmur4.0 Mat Top 5000 Alignments per Human Chromosome", cex = 0.6)

#ADD LEGEND BOX
grid.rect(x = unit(0.845, "npc"), y = unit(0.90, "npc"),
          width = unit(3.5, "lines"), height = unit(3, "lines"),
          gp = gpar(fill = "white", col = "black"))

#ADD Human LABEL
grid.rect(x = unit(0.870, "npc"), y = unit(0.915, "npc"),
          width = unit(0.4, "lines"), height = unit(0.4, "lines"),
          gp = gpar(fill = "#009988", col = "black"))
grid.text("Human",
          x = unit(0.818, "npc"), y = unit(0.915, "npc"),
          just = "left", gp = gpar(fontsize = 10))

#ADD Inina LABEL
grid.rect(x = unit(0.870, "npc"), y = unit(0.885, "npc"),
          width = unit(0.4, "lines"), height = unit(0.4, "lines"),
          gp = gpar(fill = "#332288", col = "black"))
grid.text("Mmur4.0",
          x = unit(0.818, "npc"), y = unit(0.885, "npc"),
          just = "left", gp = gpar(fontsize = 10))

#SAVE PDF
dev.copy(pdf, 'plotting/raw_plots/Mmur_4.0_synt.pdf', width = 8, height = 8)
dev.off()
