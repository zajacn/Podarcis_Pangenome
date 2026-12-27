##This script is for analysis of phylogenetic discordance across all species (distribution across the genome) excluding P. lilfordi or P. pityusensis (one at a time)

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
per_sp_table = NULL
for (spminus in c("rPodLil1.2", "rPodPit1")){
  all_noncolinear = NULL
  for (i in seq(0,18,1)){
    
    df = read.delim(paste0("../PhyloTree/GenomicMosaicism/Disp.node.sharing.combined.50kb.community", i, ".csv"), sep = ",")
    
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
    
    df = df[df$Focal_genome != spminus,]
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
  all_noncolinear$excluded_species = spminus
  per_sp_table[[spminus]] = all_noncolinear
}

# Check if multiple species equally related (Filtering):
all_noncolinear = bind_rows(all_noncolinear)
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


p = all_noncolinear_modified %>% 
  group_by(Focal_genome,clade,Compared_genome, Compared_clade, excluded_species) %>% 
  summarise(sum(Shared_bp)) %>% 
  group_by(Focal_genome,clade) %>%  
  mutate(total = sum(`sum(Shared_bp)`)) %>% 
  mutate(perc = `sum(Shared_bp)` *100/total) %>% 
  ggplot(aes(Focal_genome, perc, fill = Compared_clade)) + geom_col(position = "dodge") + scale_fill_manual(values = clade_colors) + theme_pub() + facet_grid(~excluded_species)

pdf("../Figures/Matrix_shared_ancestry_onlyLilandPit.pdf", width = 4, height = 4)
p
dev.off()
