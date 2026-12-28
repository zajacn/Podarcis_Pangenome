##This script is for analysis of phylogenetic discordance across all species (distribution across the genome)

library(ggplot2)
library(ggh4x)
library(dplyr)
library(tidyverse)
library(readr)
library(data.table)
library(stringr)
library(ezRun)
source("../scripts/functions.R")

#Define params
clade_colors <- c(
  "Iberian"           = "magenta2",
  "Muralis"           = "green",
  "Tiliguerta"        = "blue3",
  "Western"           = "blue3",
  "Siculus"           = "gold2",
  "Sicilian-Maltese"  = "darkcyan",
  "Raffonei"          = "darkcyan",
  "Filfolensis"       = "darkcyan",
  "Balkan"            = "brown"
)

theme_pub <- function(base_size = 7, base_family = "Helvetica") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      axis.line        = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks       = element_line(linewidth = 0.3, colour = "black"),
      axis.text        = element_text(size = base_size - 1, colour = "black"),
      axis.title       = element_text(size = base_size, colour = "black"),
      strip.background = element_rect(fill = "grey95", colour = NA),
      strip.text       = element_text(size = base_size - 1, face = "bold", margin = margin(2,2,2,2)),
      panel.spacing    = unit(0.3, "lines"),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.3, "cm"),
      plot.title       = element_text(size = base_size + 1, face = "bold")
    )
}

no_x_axis <- theme(
  axis.title.x = element_blank(),
  axis.text.x  = element_blank(),
  axis.ticks.x = element_blank()
)

order_chr = c("acrocentrics", "no centromere", "18", "Z")
chr_map = read.delim("../chromosome_sets/community.chr.map")

#Phylogenetic distances
tree <- read.tree("/groups/mpistaff/Zajac/genomes/pruned_tree.assembly_names.nwk")
phylo_dist <- cophenetic.phylo(tree)
distance_df <- as.data.frame(as.table(phylo_dist)) %>%
  dplyr::rename(
    Focal_genome = Var1,
    Compared_genome = Var2,
    Phylo_distance = Freq
  )
distance_df = distance_df[distance_df$Focal_genome != distance_df$Compared_genome,]
distance_df = distance_df %>% group_by(Focal_genome) %>% mutate(min_dist = min(Phylo_distance), closest_relative = if_else(Phylo_distance == min_dist, TRUE, FALSE))
distance_df[distance_df$Focal_genome == "rPodSic1" & distance_df$Compared_genome == "PodMur1",]$closest_relative = TRUE
distance_df[distance_df$Focal_genome == "rPodSic1" & distance_df$Compared_genome == "rPodMur119",]$closest_relative = TRUE
distance_df[distance_df$Focal_genome == "rPodSic1" & distance_df$Compared_genome == "rPodVau1",]$closest_relative = TRUE

#Load bed files for all species
beds = list.files("/groups/mpistaff/Zajac/genomes/ncbi_dataset/data/ALL_corrected_unmasked/", pattern = "fai", full.names = TRUE)
beds = lapply(beds, function(x){ 
  bed = read.delim(x, header = F)
  bed$Start = 1
  bed = bed[,c(1,6,2)]
  colnames(bed) = c("Chr", "Start", "End")
  bed  = bed %>% separate(Chr, into = c("Focal_genome",  "Focal_hap", "Focal_chr"), sep = "#")
  return(bed)
})
beds = bind_rows(beds)

sample_data = read.delim("/groups/mpistaff/Zajac/genomes/sample_data.tsv")
smp = c(setNames(sample_data$clade,paste0(sample_data$MyName, "#1")), setNames(sample_data$clade,paste0(sample_data$MyName, "#2")))
sample_data$clade = factor(sample_data$clade, levels = c("Balkan", "Muralis", "Siculus", "Iberian", "Sicilian-Maltese", "Western"))

#Make sure centromeres are on the same side
chrs_to_flip <- c("1","4","7","8","11","12")

#Centromeres 
centrs = read.delim("/groups/mpistaff/Zajac/analyses/Centromers/manually_curated_centromeres_quartet.txt")
centrs = unique(centrs[,c(1:4)])
centrs = centrs %>% 
  left_join(beds %>% mutate(Species = paste0(Focal_genome, "#", Focal_hap), Chr = Focal_chr)) %>% dplyr::select(1:4,9) 
centrs = centrs[centrs$centromere_start != 0,]
centrs <- reverse_chromosomes(centrs, 
                              chrs_to_reverse = chrs_to_flip,
                              species = "Species",
                              chrom_col = "Chr", 
                              start_col = "centromere_start", 
                              end_col = "centromere_end")
centrs = centrs[centrs$Chr != "18",]


#Define a helper function for below
assign_block <- function(df, group_cols, total_col, position_col, divisor, labels, offset_col = NULL) {
  n_breaks <- length(labels) - 1
  df %>%
    group_by(across(all_of(group_cols))) %>%
    group_modify(~ {
      offset <- if (!is.null(offset_col)) unique(.x[[offset_col]]) else 0
      total  <- unique(.x[[total_col]])
      blockwidth <- round(total / divisor, 0)
      breaks <- offset + seq(blockwidth, total - blockwidth, length.out = n_breaks)
      .x %>% mutate(block = as.character(ezCut(.data[[position_col]], breaks, labels = as.character(labels))))
    }) %>%
    ungroup()
}

#Now load in the disp node sharing across chromosomes
all_noncolinear = NULL
for (i in seq(0,18,1)){
  
  df = read.delim(paste0("../PhyloTree/GenomicMosaicism/Disp.node.sharing.combined.50kb.community", i, "colinear.csv"), sep = ",")
  
  df = df %>% 
    mutate(Species = paste0(sapply(str_split(Focal_Path, "#"), .subset, 1), "#", sapply(str_split(Focal_Path, "#"), .subset, 2)), 
           Chr = sapply(str_split(Focal_Path, "#"), .subset, 3))
  
  df = df %>% 
    left_join(beds %>% mutate(Species = paste0(Focal_genome, "#", Focal_hap), Chr = Focal_chr) %>% 
                dplyr::select(Species, Chr, End), 
              by = c("Species", "Chr"))
  df = df %>% left_join(unique(centrs[,1:4]), by = c("Species", "Chr"))
  
  this_chrom_flip = i %in% chr_map[chr_map$chromosome %in% chrs_to_flip,]$community
  if (this_chrom_flip){
    flip_chrs = chr_map[chr_map$community == i,]$chromosome
    df = reverse_chromosomes(df, chrs_to_reverse = flip_chrs,
                             species = "Species", chrom_col = "Chr", 
                             start_col = "Chromosome_Window_Start", 
                             end_col = "Chromosome_Window_End")
  }
  
  df = df %>% dplyr::select(-Species, -Chr)
  
  df  = df %>% 
    separate(Compared_Path, into = c("Compared_genome", "Compared_hap", "Compared_chr"), sep = "#") %>% 
    separate(Focal_Path, into = c("Focal_genome", "Focal_hap", "Focal_chr"), sep = "#")
  
  ## 1. Collapse to one value per Compared_genome (ignore which hap)
  genome_level <- df %>%
    group_by(Focal_genome, Focal_hap, Focal_chr,
             Chromosome_Window_Start, Chromosome_Window_End,
             Compared_genome) %>%
    summarise(Shared_pct_genome = max(Shared_pct, na.rm = TRUE), .groups = "drop")
  # (use max() rather than mean() so a single well-aligned hap isn't 
  #  dragged down by a poorly-assembled sister hap; swap to mean() if you'd 
  #  rather be conservative about hap-specific noise)
  
  ## 2. Compute robust stats *at the genome level*
  genome_level <- genome_level %>%
    group_by(Focal_genome, Focal_hap, Focal_chr,
             Chromosome_Window_Start, Chromosome_Window_End) %>%
    mutate(
      rank_desc   = rank(-Shared_pct_genome, ties.method = "first"),
      top_val     = max(Shared_pct_genome, na.rm = TRUE),
      second_val  = sort(Shared_pct_genome, decreasing = TRUE)[2],
      rest_median = median(Shared_pct_genome[rank_desc != 1], na.rm = TRUE),
      rest_mad    = mad(Shared_pct_genome[rank_desc != 1], na.rm = TRUE),
      margin_abs  = top_val - second_val,
      robust_z    = (top_val - rest_median) / (rest_mad + 1e-3)
    ) %>%
    ungroup()
  
  ## 3. Identify the winning genome + robustness flag, per window
  winners <- genome_level %>%
    filter(rank_desc == 1) %>%
    dplyr::select(Focal_genome, Focal_hap, Focal_chr,
                  Chromosome_Window_Start, Chromosome_Window_End,
                  Compared_genome, margin_abs, robust_z, top_val)
  
  margin_cutoff <- 1    # tune empirically, see below
  z_cutoff      <- quantile(genome_level$robust_z, 0.2, na.rm = TRUE)
  min_shared    <- 10    # optional floor on absolute signal
  
  winners <- winners %>%
    mutate(is_robust_best = margin_abs >= margin_cutoff &
             robust_z  >= z_cutoff &
             top_val   >= min_shared)
  
  ## 4. Join back to the original hap-level df, then pick best hap of winner
  df <- df %>%
    inner_join(winners,
               by = c("Focal_genome", "Focal_hap", "Focal_chr",
                      "Chromosome_Window_Start", "Chromosome_Window_End",
                      "Compared_genome")) %>%
    group_by(Focal_genome, Focal_hap, Focal_chr,
             Chromosome_Window_Start, Chromosome_Window_End) %>%
    slice_max(Shared_pct, n = 1, with_ties = TRUE) %>%
    ungroup() %>%
    unique()
  
  df <- df  %>%
    left_join(distance_df %>% ungroup() %>%
                mutate(across(c(Focal_genome, Compared_genome), as.character)) %>%
                dplyr::select(Focal_genome, Compared_genome, closest_relative),
              by = c("Focal_genome", "Compared_genome")) %>%
    mutate(closest_relative = coalesce(closest_relative, FALSE))
  df = merge(df, sample_data[,c(3,16,17)], by.x = "Focal_genome", by.y = "MyName", all.x = TRUE) %>% unique()
  df = merge(df, sample_data[,c(16,17)] %>% dplyr::rename("Compared_clade" = clade), by.x = "Compared_genome", by.y = "MyName", all.x = TRUE) %>% unique()
  df <- df %>%
    mutate(window_description = case_when(
      is.na(is_robust_best) | is.na(Compared_clade) | is.na(clade) ~ "ambiguous_low_confidence",
      !is_robust_best           ~ "ambiguous_low_confidence",
      closest_relative          ~ "phylogenetically_concordant",
      clade == Compared_clade   ~ "phylogenetically_concordant",
      TRUE                      ~ "phylogenetically_discordant"
    ))
  
  # Arm-aware block labeling (6 p-arm / 1 centromere / 21 q-arm = 28 total)
  # Borderline windows kept, just tagged -- not dropped
  df_has_cen <- df %>% filter(!is.na(centromere_start)) %>%
    mutate(cat = case_when(
      Chromosome_Window_Start >= centromere_start & Chromosome_Window_End <= centromere_end ~ "within centromere",
      Chromosome_Window_Start <  centromere_start & Chromosome_Window_End <  centromere_start ~ "p-arm",
      Chromosome_Window_Start >  centromere_end   & Chromosome_Window_End >  centromere_end   ~ "q-arm",
      .default = "borderline"
    )) %>%
    group_by(Focal_genome, Focal_hap, Focal_chr, cat) %>%
    mutate(total = case_when(
      cat == "within centromere" ~ unique(centromere_end - centromere_start),
      cat == "p-arm"             ~ unique(centromere_start),
      cat == "q-arm"             ~ unique(End) - unique(centromere_end),
      .default = NA_real_
    )) %>%
    ungroup()
  
  df_no_cen <- df %>% filter(is.na(centromere_start))
  
  if (nrow(df_has_cen) > 0){
    
    df_acros <- split(df_has_cen, df_has_cen$cat)
    
    if (!is.null(df_acros$`p-arm`)){
      df_acros$`p-arm` <- assign_block(
        df_acros$`p-arm`, group_cols = c("Focal_genome","Focal_hap","Focal_chr"),
        total_col = "total", position_col = "Chromosome_Window_End",
        divisor = 6, labels = 1:6
      )
    }
    
    if (!is.null(df_acros$`q-arm`)){
      df_acros$`q-arm` <- assign_block(
        df_acros$`q-arm`, group_cols = c("Focal_genome","Focal_hap","Focal_chr"),
        total_col = "total", position_col = "Chromosome_Window_End",
        divisor = 21, labels = 8:28, offset_col = "centromere_end"
      )
    }
    
    if (!is.null(df_acros$`within centromere`)){
      df_acros$`within centromere` <- df_acros$`within centromere` %>% mutate(block = "7")
    }
    
    if (!is.null(df_acros$borderline)){
      df_acros$borderline <- df_acros$borderline %>% mutate(block = "borderline")
    }
    df_has_cen <- bind_rows(df_acros)
  }
  
  df_has_cen <- df_has_cen %>% dplyr::select(-any_of(c("cat", "total")))
  
  if (nrow(df_no_cen) > 0){
    df_no_cen <- assign_block(
      df_no_cen, group_cols = c("Focal_genome","Focal_hap","Focal_chr"),
      total_col = "End", position_col = "Chromosome_Window_End",
      divisor = 28, labels = 1:28
    )
  }
  df <- bind_rows(df_has_cen, df_no_cen) %>% 
    dplyr::select(-centromere_start, -centromere_end, -End)
  all_noncolinear = rbind(all_noncolinear,df)
}


# Final region assignment -- based on chromosome identity
all_noncolinear <- all_noncolinear %>%
  mutate(region = case_when(
    Focal_chr %in% as.character(1:14)  ~ "acrocentrics",
    Focal_chr %in% c("15", "16", "17") ~ "no centromere",
    Focal_chr == "18" ~ "18",
    Focal_chr == "Z"  ~ "Z",
    .default = "unidentified"
  ))
  
# Check if multiple species equally related (Filtering):
xx = all_noncolinear %>% 
  group_by(Focal_genome, Focal_hap, Focal_chr, Chromosome_Window_Start, Chromosome_Window_End) %>% 
  summarise(n_distinct(Compared_genome), n_distinct(Compared_clade))

nrow(xx[xx$`n_distinct(Compared_genome)` > 1 | xx$`n_distinct(Compared_clade)` > 1,])

all_noncolinear_modified = all_noncolinear
all_noncolinear_modified$queries = paste0(all_noncolinear_modified$Focal_genome, "#", 
all_noncolinear_modified$Focal_hap, "#", 
all_noncolinear_modified$Focal_chr, ":", 
all_noncolinear_modified$Chromosome_Window_Start, "-", 
all_noncolinear_modified$Chromosome_Window_End)


##Plot matrix of shared ancestry
min_perc     <- 1.5        
clade_levels <- c("Iberian", "Muralis", "Siculus", "Sicilian-Maltese", "Western", "Balkan")
clade_fill   <- c(Iberian = "magenta2", Muralis = "green", Siculus = "yellow",
                  `Sicilian-Maltese` = "cyan4", Western = "blue", Balkan = "brown")
strip_text_col <- c(Iberian = "white", Muralis = "black", Siculus = "black",
                    `Sicilian-Maltese` = "white", Western = "white", Balkan = "white")

genome_order <- sample_data %>%
  mutate(clade = factor(as.character(clade), levels = clade_levels)) %>%
  filter(!is.na(clade)) %>%
  mutate(ord = if_else(clade == "Western", -rank(MyName), rank(MyName))) %>%   # Western reversed
  arrange(clade, ord) %>%
  pull(MyName) %>% unique()

genome_clade <- setNames(as.character(sample_data$clade), sample_data$MyName)
genome_names <- setNames(sample_data$Organism.Name, sample_data$MyName)   # axis labels

perc <- all_noncolinear_modified %>%
  group_by(Focal_genome, Compared_genome) %>%
  summarise(shared = sum(Shared_bp), .groups = "drop") %>%
  group_by(Focal_genome) %>%
  mutate(perc = shared * 100 / sum(shared)) %>%
  ungroup() %>%
  mutate(perc = if_else(perc >= min_perc, perc, NA_real_))


focal_g    <- intersect(genome_order, unique(perc$Focal_genome))
compared_g <- intersect(genome_order, unique(perc$Compared_genome))

mat <- expand_grid(Focal_genome = focal_g, Compared_genome = compared_g) %>%
  left_join(perc, by = c("Focal_genome", "Compared_genome")) %>%
  mutate(clade           = factor(genome_clade[Focal_genome],    levels = clade_levels),
         Compared_clade  = factor(genome_clade[Compared_genome], levels = clade_levels),
         Focal_genome    = factor(Focal_genome,    levels = genome_order),
         Compared_genome = factor(Compared_genome, levels = rev(genome_order))) %>%   # diagonal top-left to bottom-right
  droplevels()

theme_matrix <- theme_classic(base_size = 9, base_family = "Helvetica") +
  theme(axis.text         = element_text(size = 6.5, colour = "black", face = "italic"),
        axis.text.x       = element_text(angle = 45, hjust = 1, vjust = 1),
        axis.title        = element_text(size = 8),
        axis.line         = element_line(linewidth = 0.3),
        axis.ticks        = element_line(linewidth = 0.3),
        strip.text        = element_text(size = 7, margin = margin(2, 2, 2, 2)),
        strip.text.y      = element_text(angle = 0),
        panel.spacing     = unit(0.15, "lines"),
        legend.position   = "bottom",
        legend.title      = element_text(size = 7),
        legend.text       = element_text(size = 6.5),
        legend.key.height = unit(6, "pt"),
        legend.key.width  = unit(28, "pt"),
        plot.title        = element_text(size = 9),
        plot.title.position = "plot")

p_matrix <- ggplot(mat, aes(Focal_genome, Compared_genome, fill = perc)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(data = filter(mat, !is.na(perc)),
            aes(label = round(perc), colour = perc > 50),
            size = 6 / .pt, family = "Helvetica", show.legend = FALSE) +
  scale_fill_viridis_c(na.value = "grey90", name = "Shared ancestry (%)") +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white")) +
  scale_x_discrete(labels = genome_names, expand = c(0, 0)) +
  scale_y_discrete(labels = genome_names, expand = c(0, 0)) +
  facet_grid2(Compared_clade ~ clade, space = "free", scales = "free",
              strip = strip_themed(
                background_x = elem_list_rect(fill = clade_fill[levels(mat$clade)], colour = NA),
                background_y = elem_list_rect(fill = clade_fill[levels(mat$Compared_clade)], colour = NA),
                text_x = elem_list_text(colour = strip_text_col[levels(mat$clade)]),
                text_y = elem_list_text(colour = strip_text_col[levels(mat$Compared_clade)]))) +
  labs(x = "Focal genome", y = "Compared genome",
       title = "Shared ancestry between genomes (% of focal genome)") +
  theme_matrix

p_matrix

pdf("../Figures/Matrix_shared_ancestry.pdf", width = 7, height = 5)
p_matrix
dev.off()

# Load fDM to compare the ditribution
dsuite_dir   <- "../SYRI/Dsuite/Dinvestigate_50kb/useful_tests/"
dsuite_files <- list.files(dsuite_dir, pattern = "_100_100.txt")
trios <- unique(gsub("_localFstats_community[0-9]+.Dinvestigate_100_100.txt", "", dsuite_files))

til_p3 <- c("rPodErh1_rPodFil1_rPodTil1", "rPodErh1_rPodRaf1_rPodTil1",
            "rPodGai1_rPodFil1_rPodTil1", "rPodGai1_rPodRaf1_rPodTil1",
            "rPodMel1_rPodFil1_rPodTil1", "rPodMel1_rPodRaf1_rPodTil1")
trios = trios[!trios %in% til_p3]

dsuite_files_sub = NULL
for (i in trios){ dsuite_files_sub = c(dsuite_files_sub, dsuite_files[grepl(i,dsuite_files)])}
dsuite_files = dsuite_files_sub
dsuite_results <- lapply(trios, function(i) {
  files <- dsuite_files[grepl(i, dsuite_files)]
  bind_rows(lapply(files, function(x) read.delim(paste0(dsuite_dir, x))))
})
names(dsuite_results) <- trios

fdm <- bind_rows(dsuite_results, .id = "trio") %>%
  mutate(P1 = str_split_fixed(trio, "_", 3)[, 1],
         P2 = str_split_fixed(trio, "_", 3)[, 2],
         P3 = str_split_fixed(trio, "_", 3)[, 3],
         Focal_genome    = if_else(trio %in% til_p3, P3, P2),
         focal_role      = if_else(trio %in% til_p3, "P3", "P2"),
         Compared_genome = if_else(trio %in% til_p3, P2, P3),
         Compared_clade  = as.character(sample_data$clade[match(Compared_genome, sample_data$MyName)]),
         fdM_focal       = f_dM)

count(fdm, trio, P1, Focal_genome, Compared_genome, Compared_clade, focal_role)

# One row per Dsuite window and trio (unflipped coordinates)
fdm_win <- fdm  %>%
  mutate(Chr = sapply(str_split(chr, "#"), .subset, 3),
         Species = paste0(sapply(str_split(chr, "#"), .subset, 1), "#",
                          sapply(str_split(chr, "#"), .subset, 2)),
         Chromosome_Window_Start = as.numeric(windowStart),
         Chromosome_Window_End   = as.numeric(windowEnd)) %>%
  dplyr::select(trio, P1, Species, Chr, chr, Chromosome_Window_Start, Chromosome_Window_End,
                Focal_genome, Compared_genome, Compared_clade, fdM_focal)

fdm_win <- merge(
  fdm_win, unique(centrs[, 1:4]),
  by.x = c("Species", "Chr"), by.y = c("Species", "Chr"),
  all.x = TRUE
) %>%
  unique() %>%
  left_join(beds %>%
              mutate(Species = paste0(Focal_genome, "#", Focal_hap), Chr = Focal_chr) %>%
              dplyr::select(Species, Chr, End),
            by = c("Species", "Chr"))

# Flip
fdm_win <- reverse_chromosomes(
  fdm_win,
  chrs_to_reverse = chrs_to_flip,
  species    = "Species",
  chrom_col  = "Chr",
  start_col  = "Chromosome_Window_Start",
  end_col    = "Chromosome_Window_End"
)

fdm_win <- fdm_win %>%
  mutate(start = Chromosome_Window_Start,
         end   = Chromosome_Window_End,
         Value = fdM_focal,
         window_width = end - start) %>%
  filter(!is.na(End))

# Flag strong windows
# main: one threshold per trio (95% of fdM)
fdm_win <- fdm_win %>%
  group_by(trio) %>%
  mutate(thr = quantile(Value, 0.95, na.rm = TRUE),
         hi  = Value >  thr) %>%
  ungroup()

# Strong windows only count if a neighbouring window is also strong (tracts)
fdm_win <- fdm_win %>%
  arrange(trio, Chr, start) %>%
  group_by(trio, Chr) %>%
  mutate(hi_run = hi & (dplyr::lag(hi, default = FALSE) | dplyr::lead(hi, default = FALSE))) %>%
  ungroup()

bin_size <- 5e4
win_bins <- fdm_win %>%
  mutate(b1  = floor(start / bin_size),
         b2  = floor((end - 1) / bin_size),
         n_b = b2 - b1 + 1) %>%
  tidyr::uncount(n_b, .id = "k") %>%
  mutate(bin = b1 + k - 1)

bins_clade <- win_bins %>%
  group_by(Focal_genome, P1, Compared_clade, Chr, bin,
           centromere_start, centromere_end, End) %>%
  summarise(hi_run = any(hi_run), hi     = any(hi), 
            .groups = "drop")

add_blocks <- function(d, gc) {
  d <- d %>% mutate(start = bin * bin_size,
                    end   = pmin((bin + 1) * bin_size, End))
  has <- d %>% filter(!is.na(centromere_start)) %>%
    mutate(cat = case_when(
      end >= centromere_start & end <= centromere_end ~ "within centromere",
      end <  centromere_start                          ~ "p-arm",
      end >  centromere_end                            ~ "q-arm",
      .default = "borderline"),
      total = case_when(cat == "p-arm" ~ centromere_start,
                        cat == "q-arm" ~ End - centromere_end,
                        .default = NA_real_))
  bind_rows(
    assign_block(filter(has, cat == "p-arm"), gc, total_col = "total", position_col = "end",
                 divisor = 6, labels = 1:6),
    assign_block(filter(has, cat == "q-arm"), gc, total_col = "total", position_col = "end",
                 divisor = 21, labels = 8:28, offset_col = "centromere_end"),
    filter(has, cat == "within centromere") %>% mutate(block = "7"),
    assign_block(filter(d, is.na(centromere_start)), gc, total_col = "End", position_col = "end",
                 divisor = 28, labels = 1:28)
  )
}

bins_blk <- add_blocks(bins_clade, c("Focal_genome", "P1", "Compared_clade", "Chr"))

#Counts per block, separately for each P1
fdm_per_P1 <- bins_blk %>%
  group_by(Focal_genome, P1, Compared_clade, Chr, block) %>%
  summarise(n_bins        = n(),             # bins with any Dsuite window (total)
            n_hi_run_bins = sum(hi_run),     # bins in strong fdM tracts (main)
            n_hi_bins     = sum(hi),         # without tract requirement
            .groups = "drop") %>%
  mutate(block = as.numeric(block))

#fdm_final: maximum over P1 per focal genome x clade x block 
fdm_final <- fdm_per_P1 %>%
  group_by(Focal_genome, Compared_clade, Chr, block) %>%
  slice_max(order_by = n_hi_bins, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::rename(P1_used = P1) %>%
  mutate(prop_hi = n_hi_bins / n_bins,
         chr_category = case_when(
           Chr %in% as.character(1:14)  ~ "acrocentrics",
           Chr %in% c("15", "16", "17") ~ "no centromere",
           Chr == "18" ~ "18",
           Chr == "Z"  ~ "Z",
           .default = "unidentified"))

## one row per focal genome x clade x block
stopifnot(!any(duplicated(fdm_final[c("Focal_genome", "Compared_clade", "Chr", "block")])))

## Check for distribution of phylogenetically discordant windows across chromosomes of all species
x_blocks <- all_noncolinear_modified %>% 
  mutate(window_description == if_else(closest_relative == "TRUE", "phylogenetically_concordant", "phylogenetically_discordant")) %>% 
  group_by(Focal_genome, Focal_hap, Focal_chr, block, window_description, clade, region) %>%
  summarise(tot = n_distinct(Chromosome_Window_Start), .groups = "drop") %>%
  group_by(Focal_genome, Focal_hap, Focal_chr, block, clade) %>%
  mutate(sumt = sum(tot)) %>%
  ungroup() %>%
  filter(window_description == "phylogenetically_discordant") %>%
  mutate(res   = tot * 100 / sumt,
         clade = case_when(Focal_genome == "rPodTil1" ~ "Tiliguerta",
                           Focal_genome == "rPodRaf1" ~ "Raffonei",
                           Focal_genome == "rPodFil1" ~ "Filfolensis",
                           TRUE ~ clade))

admixed <- c("Raffonei", "Filfolensis", "Tiliguerta", "Siculus")
others  <- c("Iberian", "Muralis", "Western", "Balkan")

plot_data <- x_blocks %>%
  filter(block != "borderline", region == "acrocentrics") %>%
  mutate(block  = factor(block, levels = as.character(1:28)),
         clade  = factor(clade, levels = c(admixed, others)))

theme_fig <- theme_classic(base_size = 9, base_family = "Helvetica") +
  theme(axis.text  = element_text(size = 7, colour = "black"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 8),
        strip.text.y = element_text(size = 7, angle = 0),
        panel.spacing.x = unit(0.25, "lines"),
        panel.spacing.y = unit(0.4, "lines"),
        legend.position = "none",
        plot.margin = margin(2, 2, 2, 2))

centromere <- annotate("rect", xmin = 6.5, xmax = 7.5, ymin = -Inf, ymax = Inf,
                       fill = "#D73027", alpha = 0.2)

panel_plot <- function(clades) {
  ggplot(plot_data %>% filter(clade %in% clades) %>% mutate(clade = factor(clade, levels = clades)),
         aes(block, res, fill = clade)) +
    centromere +
    geom_violin(linewidth = 0.15, colour = "grey25", scale = "width", trim = TRUE) +
    stat_summary(fun = median, geom = "point", shape = 21, fill = "black",
                 colour = "black", size = 0.5, stroke = 0.2) +
    facet_grid(. ~ clade, drop = FALSE) +
    scale_fill_manual(values = clade_colors) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    coord_cartesian(ylim = c(0, 60)) +       # zooms without dropping data from the violins
    labs(x = NULL, y = NULL) +
    theme_fig
}

p_adm <- panel_plot(admixed) +
  labs(y = "Phylogenetically discordant windows (%)") +
  theme(strip.text.y = element_blank())
p_oth <- panel_plot(others) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())

bracket <- ggplot() +
  annotate("segment", x = 0.02, xend = 0.98, y = 0, yend = 0, linewidth = 0.3) +
  annotate("segment", x = c(0.02, 0.98), xend = c(0.02, 0.98), y = 0, yend = -0.6, linewidth = 0.3) +
  annotate("text", x = 0.5, y = 0.35, label = "admixed", size = 8 / .pt, vjust = 0) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.6, 1.2), expand = c(0, 0)) +
  theme_void()


## Add high-f_dM windows along the same blocks 
fdm_blocks <- fdm_final %>%
  filter(chr_category == "acrocentrics", block %in% 1:28) %>% 
  group_by(Focal_genome, Chr, block) %>%
  summarise(prop_hi = (sum(n_hi_bins)*100)/mean(n_bins)) %>%
  mutate(clade = case_when(Focal_genome == "rPodTil1" ~ "Tiliguerta",
                           Focal_genome == "rPodRaf1" ~ "Raffonei",
                           Focal_genome == "rPodFil1" ~ "Filfolensis")) %>%
  filter(!is.na(clade)) %>%
  mutate(block = factor(block, levels = 1:28),
         clade = factor(clade, levels = admixed))            # keeps an empty Siculus column

p_fdm_blocks <- ggplot(fdm_blocks, aes(block, prop_hi, fill = clade)) +
  centromere +
  geom_violin(linewidth = 0.15, colour = "grey25", scale = "width", trim = TRUE) +
  stat_summary(fun = median, geom = "point", shape = 21, fill = "black",
               colour = "black", size = 0.5, stroke = 0.2) +
  facet_grid(. ~ clade, drop = FALSE) +
  scale_fill_manual(values = clade_colors) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = NULL, y = expression("Windows with high" ~ f[dM] ~ "(%)")) +
  theme_fig +
  theme(strip.text.y = element_blank()) + ylim(0,60)


## Combine
# one flat grid, so the bracket and the f_dM panels line up with the admixed panels
fig3 <- bracket + plot_spacer() +
  p_adm + p_oth +
  p_fdm_blocks + plot_spacer() +
  plot_layout(ncol = 2, widths = c(1, 1), heights = c(0.08, 1, 1)) +
  plot_annotation(caption = "Chromosomal block (p-arm → centromere → q-arm); shaded: centromere",
                  theme = theme(plot.caption = element_text(size = 8, hjust = 0.5)))

ggsave("../Figures/Phylogenetically_disc_distribution_acrocentric.pdf", fig3,device = cairo_pdf, width = 10, height = 5, units = "in")
## Check for distribution of phylogenetically discordant windows across chromosomes of the most admixed species

p1 = all_noncolinear_modified %>% 
  filter(Focal_genome %in% c("rPodRaf1", "rPodFil1", "rPodTil1", "rPodSic1") & block != "borderline") %>% 
  group_by(Focal_genome, Focal_hap, Focal_chr, block, window_description, Organism.Name) %>% 
  dplyr::summarise(windows = n_distinct(Chromosome_Window_Start)) %>% 
  group_by(Focal_genome, Focal_hap, Focal_chr, block) %>% 
  mutate(total_windows = sum(windows)) %>% 
  mutate(windows = windows * 100/total_windows) %>% 
  group_by(Focal_genome, Focal_chr, block, window_description, Organism.Name)  %>% 
  dplyr::summarise(windows = mean(windows)) %>% filter(window_description == "phylogenetically_discordant") %>%
  ggplot(aes(factor(block, levels = as.character(seq(1,28,1))), windows)) + 
  geom_violin(fill = "darkblue") + 
  facet_grid2(Organism.Name~., scales = "free", strip = strip_themed(background_y = elem_list_rect(fill = c("cyan4", "cyan4","yellow","blue")))) + 
  theme_bw() + 
  labs(x = "Chromosomal block", y = "Percentage of windows") +
  theme(text = element_text(size = 18),legend.position = "top")

pdf("../Figures/Distribution_discordant_concordant_regions.genome.pdf", width = 9, height = 9)
p1
dev.off()

#Load INVs
all_invs = read.delim("../INVERSIONS/inversions.syri.impg.mapc.filtered.clustered.0.9.txt")
all_invs$chr = sapply(str_split(all_invs$species, "#"), .subset, 3)
shared = all_invs[all_invs$is_singleton == "FALSE",] %>% 
  dplyr::select("species","chr", "max_start" ,"min_end", "mean_length") %>% 
  separate(species, into = c("species", "haplotype", "chr"), sep = "#") %>%
  dplyr::select(1,3,4,5,6) %>% 
  unique() %>% 
  pivot_wider(names_from = species, values_from = mean_length) %>% 
  replace(is.na(.),0) %>% mutate(across(c(4:17), ~ if_else(. > 0, 1,0))) %>%
  mutate(N = rowSums(.[4:17])) 
all_invs$shared_between_species = ""
all_invs[paste0(all_invs$chr, "-", all_invs$max_start, "-", all_invs$min_end) %in% paste0(shared[shared$N >1,]$chr, "-", shared[shared$N >1,]$max_start,"-",shared[shared$N >1,]$min_end),]$shared_between_species = "Yes"

# 1. Flip REFERENCE coordinates: chr/start/end AND chr/max_start/min_end
all_invs <- all_invs %>% left_join(beds %>% mutate(chr = paste0(Focal_genome, "#", Focal_hap, "#",Focal_chr)), by = "chr")
all_invs <- all_invs %>% mutate(dummy_ref = "x", chr_num = sapply(str_split(chr, "#"), .subset, 3))
all_invs <- reverse_chromosomes(
  all_invs, chrs_to_reverse = chrs_to_flip,
  species = "dummy_ref", chrom_col = "chr_num",
  start_col = "start", end_col = "end"
)
all_invs <- reverse_chromosomes(
  all_invs, chrs_to_reverse = chrs_to_flip,
  species = "dummy_ref", chrom_col = "chr_num",
  start_col = "max_start", end_col = "min_end"
)
all_invs <- all_invs %>% dplyr::select(-dummy_ref, -Start, -End)

# 2. Merge in QUERY chromosome length (needed for both syri + impg flips)
# ---------------------------------------------------------------
all_invs <- all_invs %>%
  left_join(
    beds %>% mutate(species = paste0(Focal_genome, "#", Focal_hap, "#", Focal_chr)),
    by = c("species")
  )
all_invs <- all_invs %>% mutate(dummy_query = "x")
all_invs <- reverse_chromosomes(
  all_invs, chrs_to_reverse = chrs_to_flip,
  species = "dummy_query", chrom_col = "chr_num",
  start_col = "start_species_syri", end_col = "end_species_syri"
)
all_invs <- reverse_chromosomes(
  all_invs, chrs_to_reverse = chrs_to_flip,
  species = "dummy_query", chrom_col = "chr_num",
  start_col = "start_species_impg", end_col = "end_species_impg"
)
all_invs <- all_invs %>%
  dplyr::select(-dummy_query, -chr_num, -Start, -End)
  
##Compute proportion of phylogenetically discordant nodes in different regions in the genome (compared to phylogenetically concordant nodes)

## Select high_SV_regions - remember to load all_comb
centrs = read.delim("/groups/mpistaff/Zajac/analyses/Centromers/manually_curated_centromeres_quartet.txt")

bin_by_blocks <- function(df, group_cols, total_col, value_col, divisor, labels,
                          normalize = TRUE, offset_col = NULL) {
  n_breaks <- length(labels) - 1
  
  df %>%
    group_by(across(all_of(group_cols))) %>%
    group_modify(~ {
      tot    <- unique(.x[[total_col]])
      b      <- round(tot / divisor)
      offset <- if (!is.null(offset_col)) unique(.x[[offset_col]]) else 0
      breaks <- offset + seq(b, tot - b, length.out = n_breaks)
      
      # boundaries of every block (ezCut intervals are (a, b])
      lims <- tibble(block       = as.character(labels),
                     block_start = c(offset, breaks) + 1,
                     block_end   = c(breaks, offset + tot),
                     blocks      = b)
      
      .x %>%
        mutate(block = as.character(ezCut(end, breaks, labels = as.character(labels)))) %>%
        group_by(block) %>%
        summarise(value   = sum(.data[[value_col]]),
                  min_end = min(end),
                  max_end = max(end), .groups = "drop") %>%
        right_join(lims, by = "block") %>%          # keep empty blocks
        mutate(value = coalesce(value, 0))
    }) %>%
    ungroup() %>%
    dplyr::rename(!!value_col := value) %>%
    { if (normalize) mutate(., !!value_col := .data[[value_col]] * 100 / blocks) else . }
}

win_size <- 50000
cre_len <- bed %>%
  filter(grepl("^rPodCre2.1#1#", Chr)) %>%
  group_by(Chr) %>% summarise(End = max(End), .groups = "drop")
# 1. All 50-kb windows (0-based, unflipped)
# ---------------------------------------------------------------
win_cre <- cre_len %>%
  group_by(Chr) %>%
  reframe(start = seq(0, End - 1, by = win_size), End = End) %>%
  mutate(end = pmin(start + win_size, End),
         chr = sapply(str_split(Chr, "#"), .subset, 3))
# 2. Count SVs per window (by VCF POS)
# ---------------------------------------------------------------
sv_counts <- all_comb %>%
  filter(nb_species >= 1) %>%
  transmute(Chr = CHROM,
            start = floor((as.numeric(POS) - 1) / win_size) * win_size) %>%
  count(Chr, start, name = "n_SV")
win_cre <- win_cre %>%
  left_join(sv_counts, by = c("Chr", "start")) %>%
  mutate(n_SV = coalesce(n_SV, 0L),
         SV_per_kb = n_SV / (end - start) * 1000)

# 3. Remove centromeric windows and short end windows
# ---------------------------------------------------------------
cen_cre <- unique(centrs[centrs$Species == "rPodCre2.1#1", 1:4])

win_cre <- win_cre %>%
  left_join(cen_cre %>% dplyr::select(chr = Chr, centromere_start, centromere_end), by = "chr") %>%
  filter(is.na(centromere_start) |
           !(end > centromere_start & start < centromere_end)) %>%
  filter(end - start >= win_size / 2)

# 4. Top 15% of windows per chromosome
# ---------------------------------------------------------------
top_bed <- win_cre %>%
  group_by(Chr) %>%
  mutate(cutoff = quantile(SV_per_kb, 0.85, type = 1)) %>%
  filter(n_SV > 0, SV_per_kb >= cutoff) %>%
  ungroup() %>%
  mutate(region = paste0(Chr, ":", start, "-", end))

# sanity check: share of windows selected per chromosome (~0.15)
top_bed %>% count(Chr) %>%
  left_join(win_cre %>% count(Chr, name = "n_total"), by = "Chr") %>%
  mutate(frac = n / n_total)

# 2. Project each block onto all other genomes with impg
# ---------------------------------------------------------------
lifted <- list()
for (k in seq_len(nrow(top_bed))) {
  r <- top_bed[k, ]
  community <- chr_map[chr_map$chromosome == r$chr, ]$community
  cmd <- paste0("impg query -r ", r$region,
                " -p ../pggb_allcommunities/community", community, ".s5000.paf")
  res <- system(cmd, intern = TRUE)
  if (length(res) == 0) next
  
  f <- str_split(res, "\t", simplify = TRUE)
  lifted[[k]] <- data.frame(target  = f[, 1],
                            t_start = as.numeric(f[, 2]),
                            t_end   = as.numeric(f[, 3]),
                            cre_region = r$region) %>%
    filter(!grepl("^rPodCre2.1#", target))           # drop the reference itself
}
lifted <- bind_rows(lifted)

# 3. Merge nearby fragments per genome (gap <= 10 kb)
# ---------------------------------------------------------------
lifted_gr <- GRanges(lifted$target, IRanges(lifted$t_start + 1, lifted$t_end))
lifted_gr <- reduce(lifted_gr, min.gapwidth = 10000)

lifted_df <- data.frame(lifted_gr) %>%
  transmute(target  = as.character(seqnames), start, end,
            Species = sub("^([^#]+#[^#]+)#.*", "\\1", target),
            Chr     = sub(".*#", "", target))

# 4. Flip into the same orientation as your windows
# ---------------------------------------------------------------
lifted_df <- lifted_df %>%
  left_join(beds %>% mutate(Species = paste0(Focal_genome, "#", Focal_hap)) %>%
              dplyr::select(Species, Chr = Focal_chr, End),
            by = c("Species", "Chr"))

lifted_df <- reverse_chromosomes(lifted_df, chrs_to_reverse = chrs_to_flip,
                                 species = "Species", chrom_col = "Chr",
                                 start_col = "start", end_col = "end")

# 5. Mark 50-kb windows overlapping a lifted high-SV block
# ---------------------------------------------------------------
win <- all_noncolinear_modified %>%
  distinct(Chr, start = Chromosome_Window_Start, end = Chromosome_Window_End)

hits <- findOverlaps(makeGRangesFromDataFrame(win, seqnames.field = "Chr"),
                     makeGRangesFromDataFrame(lifted_df[,-6], seqnames.field = "target", start.field = "start", end.field = "end"))

high_SV_regions <- win[unique(queryHits(hits)), ]

###Overlap phylogenetically discordant nodes with inversions and with high SV regions
all_noncolinear_modified$Chr = paste0(all_noncolinear_modified$Focal_genome, "#", all_noncolinear_modified$Focal_hap, "#", all_noncolinear_modified$Focal_chr)
high_SV_regions$chr = high_SV_regions$Chr

  
phylogenetic_discordance_two_categories = NULL
inversion_overlap_keys = NULL 
for (i in unique(all_noncolinear_modified$Chr)) {
  
  chr_data = all_noncolinear_modified[all_noncolinear_modified$Chr == i, ]
  
  cld = unique(chr_data$clade)
  if (length(cld) != 1) {
    warning(sprintf("Chr '%s' has %d distinct 'clade' values (expected 1) - using the first one. Please check your data.", i, length(cld)))
    cld = cld[1]
  }
  
  windows_df = chr_data %>%
    dplyr::select(Compared_clade, queries, Window_length_bp, window_description) %>% unique() %>%
    separate(queries, into = c("seqnames", "ranges"), sep = ":") %>%
    separate(ranges, into = c("start", "end"), sep = "-", convert = TRUE)  # convert = TRUE -> numeric start/end
  
  windows = makeGRangesFromDataFrame(windows_df, keep.extra.columns = TRUE)
  
  inv_sub = all_invs[all_invs$species == i, ] %>%
    dplyr::select(species, start_species_syri, end_species_syri, shared_between_species)
  
  final = windows_df[0, ]  # empty template; filled in below if there are overlaps
  
  if (nrow(inv_sub) > 0) {
    inversions = makeGRangesFromDataFrame(inv_sub,
                                          seqnames.field = "species",
                                          start.field    = "start_species_syri",
                                          end.field      = "end_species_syri",
                                          keep.extra.columns = TRUE)
    
    hits = findOverlaps(windows, inversions)
    
    if (length(hits) > 0) {
      query_hits   = windows[queryHits(hits)]
      subject_hits = inversions[subjectHits(hits)]
      overlaps     = pintersect(query_hits, subject_hits)
      
      final = unique(data.frame(data.frame(query_hits), data.frame(subject_hits),
                                overlap_length = GenomicRanges::width(overlaps)))
    }
  }
  
  ## ---- record which (Chr, window, Compared_clade) combos overlap an inversion ----
  if (nrow(final) > 0) {
    inversion_overlap_keys = rbind(
      inversion_overlap_keys,
      unique(data.frame(Chr = i, start = final$start, end = final$end,
                        Compared_clade = final$Compared_clade, window_description = final$window_description))
    )
  }
  
  ## ---- category 1: within inversions ----
  ## NB: numerator uses full Window_length_bp (not the clipped overlap width),
  ## so it's on the same scale as the other two categories below.
  if (nrow(final) > 0) {
    within_inversions = final %>%
      distinct(seqnames, start, end, Compared_clade, shared_between_species, Window_length_bp, window_description) %>%
      group_by(shared_between_species, window_description) %>%
      summarise(windows = sum(Window_length_bp), .groups = "drop") %>%
      group_by(shared_between_species) %>%
      mutate(total = sum(windows)) %>%   # denominator computed *within* the shared/unique subset
      ungroup() %>%
      mutate(Chr = i, clade = cld, category2 = "within inversions")
  } else {
    within_inversions = NULL
  }
  
  ## ---- category 2: highly variable regions ----
  ## Exclude any window already counted in "within inversions" for this Chr,
  ## matching on window coordinates AND Compared_clade (since desc depends on both).
  hv = high_SV_regions[high_SV_regions$Chr == i, ]
  
  if (nrow(final) > 0) {
    hv = anti_join(hv, final,
                   by = c("start" = "start",
                          "end"   = "end"))
  }
  
  hv = merge(all_noncolinear_modified[all_noncolinear_modified$Chr == i,], 
        hv, 
        by.x =c("Chr", "Chromosome_Window_Start", "Chromosome_Window_End"), 
        by.y = c("Chr", "start", "end"))
  
  highly_variable_regions = hv %>% 
    dplyr::select(-"Compared_hap") %>% 
    unique() %>% 
    group_by(Chr, window_description, clade) %>%
    summarise(windows = sum(Window_length_bp), .groups = "drop") %>%
    group_by(Chr) %>%
    mutate(total = sum(windows)) %>%
    ungroup() %>%
    mutate(category2 = "highly variable regions")
  
  out = dplyr::bind_rows(within_inversions, highly_variable_regions)
  phylogenetic_discordance_two_categories = dplyr::bind_rows(phylogenetic_discordance_two_categories, out)
}

#"Rest of chromosome" = everything NOT in high_SV_regions AND NOT
rest_of_chr = all_noncolinear_modified %>%
  anti_join(high_SV_regions,
            by = c("Chr" = "Chr",
                   "Chromosome_Window_Start" = "start",
                   "Chromosome_Window_End"   = "end"))

if (!is.null(inversion_overlap_keys)) {
  rest_of_chr = rest_of_chr %>%
    anti_join(inversion_overlap_keys,
              by = c("Chr" = "Chr",
                     "Chromosome_Window_Start" = "start",
                     "Chromosome_Window_End"   = "end",
                     "Compared_clade"          = "Compared_clade"))
}

rest_of_chr = rest_of_chr %>% 
  dplyr::select(-"Compared_hap") %>% 
  unique() %>% 
  group_by(Chr, window_description, clade) %>%
  summarise(windows = sum(Window_length_bp), .groups = "drop") %>%
  group_by(Chr) %>%
  mutate(total = sum(windows)) %>%
  ungroup() %>%
  mutate(category2 = "rest of chromosome") 

#Combine all three categories
phylogenetic_discordance_three_categories = dplyr::bind_rows(phylogenetic_discordance_two_categories, rest_of_chr)

phylogenetic_discordance_three_categories = phylogenetic_discordance_three_categories %>%
  mutate(species = sapply(str_split(Chr, "#"), .subset, 1)) 

phylogenetic_discordance_three_categories = phylogenetic_discordance_three_categories %>%
  mutate(category2 = case_when(
    category2 == "within inversions" & shared_between_species == "Yes" ~ "within inversions shared between species",
    category2 == "within inversions" & shared_between_species == ""   ~ "within inversions unique to each species",
    TRUE ~ category2
  ))

phylogenetic_discordance_three_categories = phylogenetic_discordance_three_categories %>% mutate(clade = if_else(species == "rPodTil1", "Tiliguerta", clade))  %>% mutate(clade = if_else(species == "rPodRaf1", "Raffonei", clade)) %>% mutate(clade = if_else(species == "rPodFil1", "Filfolensis", clade))
phylogenetic_discordance_three_categories$clade = factor(phylogenetic_discordance_three_categories$clade, levels = c("Iberian", "Muralis",  "Siculus", "Raffonei", "Filfolensis", "Tiliguerta", "Western", "Balkan"))

#Group into the desc categories and plot
my_plot = phylogenetic_discordance_three_categories %>%
  mutate(perc = windows * 100 / total) %>%
  filter(window_description == "phylogenetically_discordant")

my_plot = my_plot %>%
  unique() %>%
  filter(species != "rPodCre2.1")

my_plot_data = unique(my_plot)
comparisons_list = combn(as.character(unique(my_plot_data$category2)), 2, simplify = FALSE)[c(3,5,6)]
p = ggplot(my_plot_data, aes(category2, perc, fill = category2)) +
  geom_boxplot() + 
  facet_wrap2(~factor(clade, levels = clade_levels), strip = strip_themed(
    background_x = elem_list_rect(fill = clade_colors[clade_levels])), nrow = 1) +
  stat_compare_means(comparisons = comparisons_list,
                     method = "wilcox.test",
                     label = "p.signif",
                     hide.ns = TRUE,
                     label.y = c(45, 50, 55)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "bottom") +
  labs(x = NULL, y = "% phylogenetically discordant windows")

my_theme <- theme_bw(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.3, color = "grey90"),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


pdf("../Figures/Proportion_of_phylogenetically_disc_per_feature_v2.pdf", width = 10, height = 4)
p + my_theme + guides(fill=guide_legend(ncol=2)) + ylim(0,60)
dev.off()

##Network plots
library(igraph)
## keep one row per (Chr, Compared_clade, clade, category2, desc) - no info lost yet
disc_conc = phylogenetic_discordance_three_categories %>%
  distinct(Chr, Compared_clade, clade, category2, desc, windows, total)

## Denominator: total windows for a given (clade, category2), pooled across its chromosomes.
## `total` is per-Chr (identical across Compared_clade rows for that Chr), so dedupe by Chr first
## to avoid summing the same chromosome's total multiple times.
denom = disc_conc %>%
  distinct(Chr, clade, category2, total) %>%
  group_by(clade, category2) %>%
  summarise(total = sum(total), .groups = "drop")

## Self-loops: concordant windows where clade == Compared_clade (own-clade agreement)
self_loops = disc_conc %>%
  filter(clade == Compared_clade, desc == "Phylogenetically concordant") %>%
  group_by(clade, category2) %>%
  summarise(windows = sum(windows), .groups = "drop") %>%
  left_join(denom, by = c("clade", "category2")) %>%
  mutate(perc = windows * 100 / total,
         Compared_clade = clade)   # from == to -> self-loop

## Cross-clade edges: discordant windows where clade != Compared_clade
## (this naturally EXCLUDES the rPodSic1/Muralis override rows, since those were
## manually recoded to "concordant" - so they reduce this edge's weight without
## being misattributed to a self-loop or elsewhere)
cross_edges = disc_conc %>%
  filter(clade != Compared_clade, desc == "Phylogenetically discordant") %>%
  group_by(clade, Compared_clade, category2) %>%
  summarise(windows = sum(windows), .groups = "drop") %>%
  left_join(denom, by = c("clade", "category2")) %>%
  mutate(perc = windows * 100 / total)

for_igraph = dplyr::bind_rows(self_loops, cross_edges)

edges_rest        = for_igraph %>% filter(category2 == "rest of chromosome") %>%
  select(from = clade, to = Compared_clade, weight = perc)
edges_within_sp    = for_igraph %>% filter(category2 == "within inversions shared between species") %>%
  select(from = clade, to = Compared_clade, weight = perc)
edges_within_uniq  = for_igraph %>% filter(category2 == "within inversions unique to each species") %>%
  select(from = clade, to = Compared_clade, weight = perc)
edges_outside      = for_igraph %>% filter(category2 == "highly variable regions") %>%
  select(from = clade, to = Compared_clade, weight = perc)

filter_edges = function(df, thresh = 5) {
  df %>% filter(from == to | weight > thresh)   # always keep self-loops; threshold only cross-edges
}

edges_rest        = filter_edges(edges_rest)
edges_within_sp    = filter_edges(edges_within_sp)
edges_within_uniq  = filter_edges(edges_within_uniq)
edges_outside      = filter_edges(edges_outside)
g_within_uniq <- graph_from_data_frame(edges_within_uniq, directed = FALSE)
g_within_sp   <- graph_from_data_frame(edges_within_sp,   directed = FALSE)
g_outside     <- graph_from_data_frame(edges_outside,     directed = FALSE)
g_rest        <- graph_from_data_frame(edges_rest,        directed = FALSE)


par(mfrow = c(2, 2),
    mar = c(3, 3, 3, 3),
    xpd = TRUE)

plot(g_within_uniq,
     edge.width = E(g_within_uniq)$weight / max(E(g_within_uniq)$weight) * 5,
     edge.label = round(E(g_within_uniq)$weight, 1),
     vertex.size = 30,
     vertex.color = "lightblue",
     vertex.label.cex = 0.8,
     main = "Within Inversions unique to each species")

plot(g_within_sp,
     edge.width = E(g_within_sp)$weight / max(E(g_within_sp)$weight) * 5,
     edge.label = round(E(g_within_sp)$weight, 1),
     vertex.size = 30,
     vertex.color = "lightblue",
     vertex.label.cex = 0.8,
     main = "Within Inversions shared between species")

plot(g_outside,
     edge.width = E(g_outside)$weight / max(E(g_outside)$weight) * 5,
     edge.label = round(E(g_outside)$weight, 1),
     vertex.size = 30,
     vertex.color = "lightgreen",
     vertex.label.cex = 0.8,
     main = "Within high SV regions")

plot(g_rest,
     edge.width = E(g_rest)$weight / max(E(g_rest)$weight) * 5,
     edge.label = round(E(g_rest)$weight, 1),
     vertex.size = 30,
     vertex.color = "lightpink",
     vertex.label.cex = 0.8,
     main = "Rest of Chromosome length")

## Check if the inversions unique to each species don't consist of mostly private sequence
invs_annot = read.delim("../INVERSIONS/inversions.clustered.0.9proc.mapq.mapc.filtered.node_annotation.txt")
for (i in c("private", "core")){
  print(invs_annot[invs_annot$shared_between_species == "Yes",] %>% replace(is.na(.), 0) %>% pull(i) %>% mean())
  print(invs_annot[invs_annot$shared_between_species == "Yes",] %>% replace(is.na(.), 0) %>% pull(i) %>% median())
  print(invs_annot[invs_annot$shared_between_species == "",] %>% replace(is.na(.), 0) %>% pull(i) %>% mean())
  print(invs_annot[invs_annot$shared_between_species == "",] %>% replace(is.na(.), 0) %>% pull(i) %>% median())
}

#First check if density of inversions and SVs and proportion of phylogenetically discordant regions correlates
library(ggrepel)
inversion_density = invs %>% 
  separate(species_list, into = c("Focal_genome", "Focal_hap"), sep = "#") %>% 
  group_by(Chrom, clusters.membership, Focal_genome, Focal_hap) %>% 
  summarise(n_distinct(start, end)) %>% 
  ungroup() %>% 
  group_by(Chrom, clusters.membership) %>% 
  summarise(n_distinct(Focal_genome)) %>% 
  ungroup() %>% 
  group_by(Chrom) %>% 
  summarise(total_inversions = sum(`n_distinct(Focal_genome)`)) %>% 
  mutate(Focal_chr = str_remove(Chrom, "rPodCre2.1#1#")) %>% 
  left_join(beds[beds$Focal_genome == "rPodCre2.1",], by = "Focal_chr") %>% 
  mutate(density = total_inversions * 1000000/End) %>% dplyr::select(c(3,8)) %>% mutate(cat = "inversions")

sv_density = kary %>% group_by(Chr) %>% summarise(sum(Value)) %>% 
  mutate(Focal_chr = str_remove(Chr, "rPodCre2.1#1#")) %>% 
  left_join(beds[beds$Focal_genome == "rPodCre2.1",], by = "Focal_chr") %>% 
  mutate(density = `sum(Value)` * 1000000/End) %>% dplyr::select(c(3,8)) %>% mutate(cat = "SVs")

hvr = rbind(inversion_density, sv_density)

pdf("../Figures/Phylogenetically_disc_disp_vs_inv_sv_density.pdf", width = 9, height = 8)
all_noncolinear_modified %>% 
  group_by(Focal_genome, Focal_hap, Focal_chr, window_description) %>% 
  summarise(wind = n_distinct(Chromosome_Window_Start, Chromosome_Window_End)) %>% 
  group_by(Focal_genome, Focal_hap, Focal_chr) %>%
  mutate(total = sum(wind)) %>% 
  mutate(perc = wind*100/total) %>% 
  group_by(Focal_chr, window_description) %>% 
  summarise(perc = mean(perc)) %>% 
  left_join(hvr, by = "Focal_chr") %>% 
  filter(window_description == "phylogenetically_discordant") %>% 
  ggplot(aes(perc, density)) + facet_grid(cat~., scales = "free_y") +
  geom_point() + 
  geom_text_repel(aes(label = Focal_chr)) + 
  geom_smooth(method = "lm") + stat_cor() + theme_bw()
dev.off()



