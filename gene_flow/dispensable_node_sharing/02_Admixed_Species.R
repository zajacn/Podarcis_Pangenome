## This script analyses discrodance in Podarcis raffonei, Podarcis filfolensis and Podarcis tiliguerta

library(dplyr)
library(tidyverse)
library(GenomicRanges)
library(ggplot2)
library(stringr)
library(viridis)
library(ggh4x)
library(stringr)
library(purrr)
library(patchwork)
source("../scripts/functions.R")
chrs_to_flip <- c("1","4","7","8","11","12")

## Load community to map
chr_map = read.delim("/home/zajac/chromosome_sets/community.chr.map")

## Load metadata
sample_data = read.delim("/groups/mpistaff/Zajac/genomes/sample_data.tsv")
smp = c(setNames(sample_data$clade,paste0(sample_data$MyName, "#1")), setNames(sample_data$clade,paste0(sample_data$MyName, "#2")))
sample_data$clade = factor(sample_data$clade, levels = c("Balkan", "Muralis", "Siculus", "Iberian", "Sicilian-Maltese", "Western"))

clade_colors <- c(
  "Iberian"           = "magenta2",
  "Muralis"           = "green",
  "Tiliguerta"        = "blue3",
  "Western"           = "blue3",
  "Siculus"           = "gold2",
  "Sicilian-Maltese"  = "darkcyan",
  "Balkan"            = "brown"
)

## Load bed files for all species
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

## Load phylogenetic distances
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
closest <- distance_df %>% ungroup() %>% filter(closest_relative) %>%
  group_by(Focal_genome = as.character(Focal_genome)) %>%
  summarise(closest_set = list(as.character(Compared_genome)), .groups = "drop")


## Load in the disp node sharing across chromosomes
all_noncolinear = NULL
for (i in seq(0,18,1)){
  df = read.delim(paste0("../PhyloTree/GenomicMosaicism/Disp.node.sharing.combined.50kb.community", i, ".csv"), sep = ",")
  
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
  #  dragged down by a poorly-assembled sister hap)
  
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
  
  df <- df %>% left_join(closest, by = "Focal_genome") %>%
    mutate(is_closest = purrr::map2_lgl(Compared_genome, closest_set, ~ .x %in% .y)) %>%
    dplyr::select(-closest_set)
 
   df = merge(df, sample_data[,c(3,16,17)], by.x = "Focal_genome", by.y = "MyName", all.x = TRUE) %>% unique()
  
   df = merge(df, sample_data[,c(16,17)] %>% 
                dplyr::rename("Compared_clade" = clade), by.x = "Compared_genome", by.y = "MyName", all.x = TRUE) %>% 
     unique()
  
   df <- df %>%
    mutate(window_description = case_when(
      !is.na(is_robust_best) & !is_robust_best ~ "ambiguous_low_confidence",
      is_closest                              ~ "phylogenetically_concordant",
      clade == Compared_clade                 ~ "phylogenetically_concordant",
      TRUE                                    ~ "phylogenetically_discordant"
    ))
  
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

## Load fDM data
dsuite_files = list.files("../SYRI/Dsuite/Dinvestigate_50kb/useful_tests/", pattern = "_100_100.txt")
trios=unique(gsub("_localFstats_community[0-9]+.Dinvestigate_100_100.txt", "", dsuite_files))

dsuite_results = NULL
for (i in trios){
  files = dsuite_files[grepl(i, dsuite_files)]
  tmp=NULL
  for (x in files){
    df2 = read.delim(paste0("../SYRI/Dsuite/Dinvestigate_50kb/useful_tests/",x))
    tmp = rbind(tmp,df2)
  }
  dsuite_results[[i]] = tmp
}
dsuite_results = lapply(dsuite_results, function(x){ x$incretensis = paste0(x$chr,":", x$windowStart, "-", x$windowEnd); return(x)})

## quick supp plot
pdf("../Figures/f_dM_100SNPs_length_distribution.pdf", width = 5, height = 5)
bind_rows(dsuite_results) %>% mutate(length = windowEnd - windowStart) %>% ggplot(aes(length)) + geom_density() + theme_bw() + scale_x_log10()
dev.off()

pdf("../Figures/GLMM_fdm_vs_window_length.pdf", height = 5, width = 6)
bind_rows(dsuite_results) %>% mutate(length = windowEnd - windowStart) %>% ggplot(aes(length / 1000, f_dM)) +
  geom_point(alpha = 0.05, size = 0.5) +
  geom_hline(yintercept = 0, colour = "red") +
  scale_x_log10() + labs(x = "Dsuite window length (kb, log scale)", y = "fdM") + theme_bw()
dev.off()

## Match each genomes's coordinates to P. cretensis
all_disp = NULL
for (x in all_noncolinear_modified[all_noncolinear_modified$Focal_genome %in% c("rPodRaf1", "rPodFil1", "rPodTil1"),]$queries){
  chr=sapply(str_split(gsub(":", "#", x), "#"), .subset, 3)
  community = chr_map[chr_map$chromosome == chr,]$community
  cmd <- paste0("impg query -r ", x,
                " -p ", paste0("../pggb_allcommunities/community",community, ".s5000.paf"),
                "| grep rPodCre2.1")
  result <- system(cmd, intern = TRUE)
  if (length(result) == 0) {
    next
  } else if (length(result) == 1) {
    result <- paste0(sapply(str_split(result, "\t"), .subset, 2), "-", sapply(str_split(result, "\t"), .subset, 3))
    xm = data.frame(queries = x, incretensis= paste0("rPodCre2.1#1#",chr,":", result))
  } else {
    result <- paste0(sapply(str_split(result[1], "\t"), .subset, 2), "-",
                     sapply(str_split(result[max(length(result))], "\t"), .subset, 3))
    xm = data.frame(queries = x, incretensis= paste0("rPodCre2.1#1#",chr,":", result))}
  all_disp = rbind(all_disp,xm)
}
dsuite_sp_check = merge(all_noncolinear_modified[all_noncolinear_modified$Focal_genome %in% c("rPodRaf1", "rPodFil1", "rPodTil1"),], all_disp, by = "queries", all.x = TRUE)

## Special trios
til_p3 <- c("rPodErh1_rPodFil1_rPodTil1", "rPodErh1_rPodRaf1_rPodTil1",
            "rPodGai1_rPodFil1_rPodTil1", "rPodGai1_rPodRaf1_rPodTil1",
            "rPodMel1_rPodFil1_rPodTil1", "rPodMel1_rPodRaf1_rPodTil1")

## Merge fDM and pangenome discordance
dsuite_results_merged = lapply(names(dsuite_results), function(x){
  
  df = dsuite_results[[x]] %>% mutate(trio = x) %>%  
    mutate(P1 = str_split_fixed(trio, "_", 3)[, 1],
           P2 = str_split_fixed(trio, "_", 3)[, 2],
           P3 = str_split_fixed(trio, "_", 3)[, 3],
           Focal_genome    = if_else(trio %in% til_p3, P3, P2),
           Compared_genome = if_else(trio %in% til_p3, P2, P3))
  
  df2gr = all_disp %>% 
    separate(incretensis, into = c("seqnames", "q"), sep = ":") %>% 
    separate(q, into = c("start", "end"), sep = "-")
  df2gr = df2gr[grepl(unique(df$Focal_genome), df2gr$queries),]
  
  df2gr = makeGRangesFromDataFrame(df2gr, keep.extra.columns = T) 
  
  df = makeGRangesFromDataFrame(df, seqnames.field = "chr", start.field = "windowStart", end.field = "windowEnd", keep.extra.columns = T)
  
  hits = findOverlaps(df, df2gr)
  query_hits   <- df[queryHits(hits)]
  subject_hits <- df2gr[subjectHits(hits)]
  overlaps <- pintersect(query_hits, subject_hits)
  final = data.frame(data.frame(query_hits), data.frame(subject_hits)) 

  })
names(dsuite_results_merged) = names(dsuite_results)

dsuite_results_merged2 = lapply(dsuite_results_merged, function(x){
  df = dsuite_sp_check %>% dplyr::rename(Compared_genome_pg = Compared_genome) %>% filter(Focal_genome == unique(x$Focal_genome))
  df2 = merge(df, 
        x %>% dplyr::rename(Compared_genome_fdm = Compared_genome), 
        by = c("Focal_genome", "queries"), all = TRUE)
  return(df2)
})

saveRDS(dsuite_results_merged2, "../SYRI/Dsuite/Dinvestigate_50kb/fdm_combined_withPG.rds")

# TASK 1: Check for concordance between fDM from Dinvestigate and pangenome discordance
cutoff_q      <- 0.95      # f_dM percentile for "high f_dM" (per trio, positive tail)
window_bp     <- 50000
n_perm        <- 1000      # permutations and bootstrap replicates
min_shift     <- 50        # windows, circular shift 
block_windows <- 100       # bootstrap block = 100 windows = 5 Mb 
max_try       <- 100       # attempts to place one inversion (see TASK 2)
set.seed(42)

cut_lab  <- paste0(cutoff_q * 100, "th pct")
col_disc <- c(Concordant = "#9A9A9A", Discordant = "firebrick")

theme_fig <- theme_classic(base_size = 9, base_family = "Helvetica") +
  theme(axis.text = element_text(size = 7, colour = "black"),
        strip.background = element_blank(), strip.text = element_text(size = 8),
        plot.title = element_text(size = 9), plot.title.position = "plot",
        legend.title = element_blank(), legend.text = element_text(size = 7),
        legend.position = "top", legend.justification = "left",
        legend.key.size = unit(8, "pt"), legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(size = 10, face = "bold"))

x_all <- bind_rows(dsuite_results_merged2[!names(dsuite_results_merged2) %in% til_p3]) %>%
  filter(Compared_genome_pg == Most_closely_related | Compared_genome_pg == Compared_genome_fdm) %>%
  mutate(window_description = if_else(Compared_genome_pg == Most_closely_related | Compared_clade == clade,
                                      "Concordant", "Discordant"))

cuts <- x_all %>%
  filter(!is.na(f_dM)) %>%
  distinct(trio, incretensis.y, f_dM) %>%                      # each fdm window once
  group_by(trio) %>%
  summarise(cut = quantile(abs(f_dM[f_dM < 0]), cutoff_q))

w <- x_all %>%
  left_join(cuts, by = "trio") %>%
  group_by(Focal_genome, queries, Focal_hap, Focal_chr, win_start = Chromosome_Window_Start) %>%
  summarise(desc    = dplyr::first(window_description),
            n_desc  = n_distinct(window_description),
            has_fdm = any(!is.na(f_dM)),
            intro   = any(f_dM >= cut, na.rm = TRUE),          # high f_dM in any trio
            .groups = "drop") %>%
  mutate(disc    = desc == "Discordant",
         both    = intro & disc,
         chrom   = paste(Focal_hap, Focal_chr, sep = "_"),
         seq_key = sub("^r", "", paste(Focal_genome, Focal_hap, Focal_chr, sep = "#")),
         win_end = win_start + window_bp - 1) %>%
  arrange(Focal_genome, chrom, win_start)

## Pie charts
pie_dat <- w %>%
  filter(disc) %>%                                    # discordant windows only
  mutate(support = case_when(intro    ~ "SNP-supported (high f_dM)",
                             has_fdm  ~ "Not SNP-supported",
                             TRUE     ~ "No f_dM data")) %>%
  count(Focal_genome, support) %>%
  group_by(Focal_genome) %>%
  mutate(pct   = 100 * n / sum(n),
         total = sum(n),
         lab   = sprintf("%.0f%%\n(n = %d)", pct, n)) %>%
  ungroup() %>%
  mutate(support = factor(support, levels = c("SNP-supported (high f_dM)",
                                              "Not SNP-supported", "No f_dM data")),
         genome  = factor(sprintf("%s\n%d discordant windows", Focal_genome, total)))

pie_cols <- c("SNP-supported (high f_dM)" = "firebrick",
              "Not SNP-supported"         = "#C8C8C8",
              "No f_dM data"              = "white")

p_pie <- ggplot(pie_dat, aes(x = 1, y = pct, fill = support)) +
  geom_col(width = 1, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = lab), position = position_stack(vjust = 0.5),
            size = 6.5 / .pt, family = "Helvetica") +
  coord_polar(theta = "y") +
  facet_wrap(~ genome, nrow = 1) +
  scale_fill_manual(values = pie_cols, drop = TRUE) +
  labs(title = "Discordant windows supported by SNP-based introgression signal") +
  theme_void(base_size = 9, base_family = "Helvetica") +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 7), legend.key.size = unit(8, "pt"),
        strip.text = element_text(size = 8),
        plot.title = element_text(size = 9, hjust = 0))

p_pie

pie_dat2 <- w %>%
  filter(intro) %>%                                   # SNP-supported windows only
  mutate(support = if_else(disc, "Discordant (graph-supported)", "Concordant")) %>%
  count(Focal_genome, support) %>%
  group_by(Focal_genome) %>%
  mutate(pct   = 100 * n / sum(n),
         total = sum(n),
         lab   = sprintf("%.0f%%\n(n = %d)", pct, n)) %>%
  ungroup() %>%
  mutate(support = factor(support, levels = c("Discordant (graph-supported)", "Concordant")),
         genome  = factor(sprintf("%s\n%d high-f_dM windows", Focal_genome, total)))

pie_cols2 <- c("Discordant (graph-supported)" = "firebrick", "Concordant" = "#C8C8C8")

p_pie2 <- ggplot(pie_dat2, aes(x = 1, y = pct, fill = support)) +
  geom_col(width = 1, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = lab), position = position_stack(vjust = 0.5),
            size = 6.5 / .pt, family = "Helvetica") +
  coord_polar(theta = "y") +
  facet_wrap(~ genome, nrow = 1) +
  scale_fill_manual(values = pie_cols2) +
  labs(title = "SNP-supported windows that are phylogenetically discordant") +
  theme_void(base_size = 9, base_family = "Helvetica") +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 7), legend.key.size = unit(8, "pt"),
        strip.text = element_text(size = 8),
        plot.title = element_text(size = 9, hjust = 0))

p_pie2

p_pie/p_pie2

## Columns of all
p1 = w %>% mutate(support = case_when(intro ~ "SNP-supported (high f_dM)", has_fdm  ~ "Not SNP-supported", TRUE ~ "No f_dM data")) %>% filter(support != "No f_dM data") %>% group_by(desc, support, Focal_genome) %>% summarise(count = n_distinct(queries)) %>% ggplot(aes(count, desc, fill = support)) + geom_col(position = "fill", width = 0.75) + labs(x = "Windows discordant with species tree (%)", y = NULL, title = "SNP-supported windows are more often\nphylogenetically discordant") +   theme_fig + theme(legend.direction = "vertical") + scale_fill_manual(values = c( "grey30", "firebrick")) + facet_grid(~Focal_genome)
p2 = w %>% mutate(support = if_else(disc, "Discordant (graph-supported)", "Concordant")) %>% group_by(intro, support, Focal_genome) %>% summarise(count = n_distinct(queries)) %>% ggplot(aes(count, intro, fill = support)) + geom_col(position = "fill", width = 0.75) + labs(x = "Windows discordant with species tree (%)", y = NULL, title = "SNP-supported windows are more often\nphylogenetically discordant") +   theme_fig + theme(legend.direction = "vertical") + scale_fill_manual(values = c("grey30", "firebrick")) + facet_grid(~Focal_genome)


##Upset
species <- c("rPodRaf1", "rPodFil1", "rPodTil1")        # add the 4th species here
sets    <- c("discordant", "concordant", "fdm_high", "fdm_low")

# the four possible overlaps, focus first
combos <- tibble(
  topology = c("discordant", "discordant", "concordant", "concordant"),
  fdm      = c("fdm_high",   "fdm_low",    "fdm_high",   "fdm_low")) %>%
  mutate(x = row_number(), focus = x == 1)

# counts per species x overlap
counts <- w %>%
  filter(Focal_genome %in% species, !is.na(disc), !is.na(intro)) %>%
  distinct(Focal_genome, Focal_hap, queries, disc, intro) %>%
  mutate(topology = if_else(disc,  "discordant", "concordant"),
         fdm      = if_else(intro, "fdm_high",   "fdm_low")) %>%
  count(Focal_genome, Focal_hap, topology, fdm) %>%
  complete(nesting(Focal_genome, Focal_hap), topology = c("discordant", "concordant"),
           fdm = c("fdm_high", "fdm_low"), fill = list(n = 0)) %>%
  group_by(Focal_genome, Focal_hap) %>%
  mutate(prop = n / sum(n)) %>%                       # share of this haplotype's windows
  group_by(Focal_genome, topology, fdm) %>%
  summarise(prop = mean(prop),                        # average over haplotypes
            n_hap = n(),
            n_per_hap = round(mean(n)), .groups = "drop") %>%
  left_join(combos, by = c("topology", "fdm")) %>%
  mutate(Focal_genome = factor(Focal_genome, levels = species))

xlims     <- c(0.5, nrow(combos) + 0.5)
highlight <- annotate("rect", xmin = 0.5, xmax = 1.5, ymin = -Inf, ymax = Inf,
                      fill = "gold", alpha = 0.2)

# --- top: bars per species ---------------------------------------------------
top <- ggplot(counts, aes(x, 100 * prop, fill = Focal_genome)) +
  highlight +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = sprintf("%.1f%%", 100 * prop)), position = position_dodge(0.8),
            vjust = -0.3, size = 2.5) +
  scale_x_continuous(limits = xlims, expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_brewer(palette = "Set2", name = NULL) +
  labs(x = NULL, y = "Number of windows") +
  theme_classic() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(), legend.position = "top")

# --- bottom: shared dot matrix ------------------------------------------------
mat <- combos %>%
  crossing(set = sets) %>%
  mutate(y      = match(set, rev(sets)),
         in_set = set == topology | set == fdm,
         col    = case_when(in_set & focus ~ "focus", in_set ~ "in", TRUE ~ "out"))

seg <- mat %>% filter(in_set) %>%
  group_by(x, focus) %>% summarise(y1 = min(y), y2 = max(y), .groups = "drop")

bottom <- ggplot(mat, aes(x, y)) +
  highlight +
  geom_segment(data = seg, aes(x = x, xend = x, y = y1, yend = y2,
                               colour = if_else(focus, "focus", "in")),
               linewidth = 1.1, inherit.aes = FALSE) +
  geom_point(aes(colour = col), size = 4) +
  scale_colour_manual(values = c(focus = "firebrick", `in` = "grey20", out = "grey85"),
                      guide = "none") +
  scale_x_continuous(limits = xlims, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_along(sets), labels = rev(sets),
                     expand = expansion(add = 0.5)) +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(),
        axis.text.y = element_text(face = ifelse(rev(sets) %in% c("discordant", "fdm_high"),
                                                 "bold", "plain")))

p <- top / bottom + plot_layout(heights = c(3, 1))
p


#Helper functions
stopifnot(!any(duplicated(w$queries)), all(w$n_desc == 1))
print(w %>% group_by(Focal_genome) %>%
        summarise(windows = n(), pct_discordant = 100 * mean(disc),
                  pct_with_fdm = 100 * mean(has_fdm), pct_high_fdm = 100 * mean(intro)))

log_or <- function(a, b) {
  t <- table(factor(a, c(TRUE, FALSE)), factor(b, c(TRUE, FALSE))) + 0.5
  log(t[1, 1] * t[2, 2] / (t[1, 2] * t[2, 1]))
}

# rotate labels within each chromosome; runs stay intact
shift_vec <- function(v, chrom) {
  for (idx in split(seq_along(v), chrom)) {
    n <- length(idx)
    k <- if (n > 2 * min_shift) sample(min_shift:(n - min_shift), 1) else sample(0:(n - 1), 1)
    v[idx] <- v[idx][((seq_len(n) - 1 + k) %% n) + 1]
  }
  v
}

res_snp <- w %>% group_by(Focal_genome) %>% group_modify(~ {
  d    <- .x
  obs  <- log_or(d$intro, d$disc)
  null <- replicate(n_perm, log_or(shift_vec(d$intro, d$chrom), d$disc))
  # blocks on chromosome position: both haplotypes of a region resampled together
  blocks <- split(seq_len(nrow(d)),
                  paste(d$Focal_chr, (d$win_start - 1) %/% (block_windows * window_bp)))
  boot <- replicate(n_perm, {
    i <- unlist(sample(blocks, length(blocks), replace = TRUE))
    log_or(d$intro[i], d$disc[i])
  })
  tibble(windows = nrow(d),
         pct_disc_high = 100 * mean(d$disc[d$intro]), pct_disc_low = 100 * mean(d$disc[!d$intro]),
         OR_obs = exp(obs), OR_null_median = exp(median(null)), OR_null_95 = exp(quantile(null, 0.95)),
         p_perm = (sum(null >= obs) + 1) / (n_perm + 1),
         boot_CI_lo = exp(quantile(boot, 0.025)), boot_CI_hi = exp(quantile(boot, 0.975)))
}) %>% ungroup()
print(res_snp, width = Inf)

### FIGURE
genome_order <- res_snp$Focal_genome[order(res_snp$OR_obs)]       # largest OR on top

# a: f_dM by window type (rows of x_all; the Wilcoxon stars treat rows as independent)
p_fdm <- x_all %>% filter(!is.na(f_dM)) %>%
  ggplot(aes(window_description, f_dM, fill = window_description)) +
  geom_boxplot(outliers = FALSE, width = 0.6, linewidth = 0.3) +
  stat_summary(fun = mean, geom = "point", shape = 5, size = 2) +
  geom_signif(comparisons = list(c("Concordant", "Discordant")), map_signif_level = TRUE,
              y_position = 0.22, textsize = 2.5, tip_length = 0.01) +
  facet_grid(. ~ factor(Focal_genome, levels = c("rPodRaf1", "rPodFil1", "rPodTil1"))) +
  scale_fill_manual(values = col_disc, guide = "none") +
  labs(x = NULL, y = expression(f[dM]),
       title = expression(f[dM] ~ "is higher in \nphylogenetically discordant windows")) +
  theme_fig

# b: % discordant among windows with / without high f_dM
lev <- c("No SNP-based support", paste0("SNP-based support (fdM > ", cut_lab, ")"))
pct <- w %>% group_by(Focal_genome, intro) %>%
  summarise(n = n(), pct = 100 * mean(disc), .groups = "drop") %>%
  mutate(group = factor(lev[intro + 1], levels = lev),
         Focal_genome = factor(Focal_genome, genome_order),
         lab = if_else(n >= 1000, sprintf("%.0f%%  (n = %.1fk)", pct, n / 1000),
                       sprintf("%.0f%%  (n = %d)", pct, n)))

pa <- ggplot(pct, aes(pct, Focal_genome, fill = group)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  geom_text(aes(label = lab), position = position_dodge(0.8), hjust = -0.08, size = 7 / .pt) +
  scale_fill_manual(values = setNames(unname(col_disc), lev), breaks = rev(lev)) +
  scale_x_continuous(limits = c(0, max(pct$pct) * 1.6), expand = c(0, 0)) +
  labs(x = "Windows discordant with species tree (%)", y = NULL,
       title = "SNP-supported windows are more often\nphylogenetically discordant") +   # check vs results
  theme_fig + theme(legend.direction = "vertical")

# c: odds ratio vs chance
ob <- res_snp %>%
  mutate(Focal_genome = factor(Focal_genome, genome_order),
         p_lab = if_else(p_perm * (n_perm + 1) <= 1.0001,
                         paste0("p < ", signif(1 / n_perm, 1)), sprintf("p = %.2f", p_perm)))

pb <- ggplot(ob, aes(y = Focal_genome)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_segment(aes(x = OR_null_median, xend = OR_null_95, yend = Focal_genome,
                   colour = "Expected by chance (linked windows)"), linewidth = 4) +
  geom_segment(aes(x = boot_CI_lo, xend = boot_CI_hi, yend = Focal_genome,
                   colour = "Observed odds ratio, 95% CI"), linewidth = 0.6) +
  geom_point(aes(x = OR_obs, colour = "Observed odds ratio, 95% CI"), size = 2) +
  geom_text(aes(x = boot_CI_hi * 1.12, label = p_lab), hjust = 0, size = 7 / .pt) +
  annotate("text", x = 1.05, y = 0.45, label = "OR = 1: no agreement",
           hjust = 0, size = 7 / .pt, colour = "grey40") +
  scale_colour_manual(values = c("Expected by chance (linked windows)" = "#C8C8C8",
                                 "Observed odds ratio, 95% CI" = unname(col_disc["Discordant"]))) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8),
                limits = c(min(0.6, min(ob$boot_CI_lo) * 0.9), max(ob$boot_CI_hi) * 2.2)) +
  labs(x = "Odds ratio\n(SNP support \u00d7 phylogenetic discordance)", y = NULL,
       title = sprintf("Agreement exceeds chance\nin %d of %d genomes", sum(ob$p_perm < 0.05), nrow(ob))) +
  theme_fig + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                    legend.direction = "vertical")

fig1 <- (p_fdm | pa | pb) + plot_layout(heights = c(1, 1, 1)) + plot_annotation(tag_levels = "a")


#TASK 2: Is discordance and introgression higher within inversions than expected from genome wide signals
col_inv  <- c("Genome-wide" = "#9A9A9A", "Shared inversions" = "plum4", "Unique inversions" = "pink")
all_invs <- read.delim("../INVERSIONS/inversions.syri.impg.mapc.filtered.clustered.0.9.txt")

# shared = inversion cluster found in more than one species 
shared <- all_invs[all_invs$is_singleton == "FALSE", ] %>%
  dplyr::select("species", "chr", "max_start", "min_end", "mean_length") %>%
  separate(species, into = c("species", "haplotype", "chr"), sep = "#") %>%
  dplyr::select(1, 3, 4, 5, 6) %>%
  unique() %>%
  pivot_wider(names_from = species, values_from = mean_length) %>%
  replace(is.na(.), 0) %>%
  mutate(across(c(4:17), ~ if_else(. > 0, 1, 0))) %>%
  mutate(N = rowSums(.[4:17]))
shared_keys <- with(shared[shared$N > 1, ], paste0(max_start, "-", min_end))
all_invs$shared_between_species <- if_else(paste0(all_invs$max_start, "-", all_invs$min_end) %in% shared_keys,
                                           "Yes", "")

invs <- all_invs %>%
  transmute(seq_key   = sub("^r", "", species),
            inv_start = pmin(start_species_syri, end_species_syri),
            inv_end   = pmax(start_species_syri, end_species_syri),
            inv_id    = paste(species, clusters.membership, start_species_syri),
            cluster   = paste(chr, clusters.membership),          # homologous inversions
            inv_type  = if_else(shared_between_species %in% "Yes", "shared", "unique")) %>%
  filter(!is.na(inv_start), !is.na(inv_end))

w_inv <- filter(w, has_fdm)                                       # windows with f_dM

ov <- inner_join(w_inv %>% select(queries, seq_key, win_start, win_end), invs,
                 by = join_by(seq_key, overlaps(win_start, win_end, inv_start, inv_end)),
                 relationship = "many-to-many")

# blocks of windows that move together in the null: overlapping inversions on one
# haplotype, and the two copies of a homozygous inversion (same cluster, both haplotypes)
make_units <- function(d, type) {
  d$idx <- seq_len(nrow(d))
  r <- ov %>% filter(.env$type == "any" | inv_type == .env$type) %>%
    inner_join(select(d, queries, idx, chrom, Focal_chr), by = "queries") %>%
    group_by(inv_id, cluster, chrom, Focal_chr) %>%
    summarise(s = min(idx), e = max(idx), .groups = "drop")
  if (!nrow(r)) return(NULL)
  link <- outer(seq_len(nrow(r)), seq_len(nrow(r)), function(i, j)
    (r$chrom[i] == r$chrom[j] & r$s[i] <= r$e[j] & r$s[j] <= r$e[i]) |
      (r$cluster[i] == r$cluster[j] & r$Focal_chr[i] == r$Focal_chr[j] & r$chrom[i] != r$chrom[j]))
  unit <- seq_len(nrow(r))
  repeat { new <- apply(link, 1, function(l) min(unit[l])); if (all(new == unit)) break; unit <- new }
  r %>% mutate(unit = unit) %>% group_by(unit, chrom) %>%
    summarise(s = min(s), e = max(e), .groups = "drop") %>%
    left_join(d %>% group_by(chrom) %>% summarise(first = min(idx), n_chr = n()), by = "chrom")
}

# one random relative position per block, applied to all its spans
place_units <- function(units, n) {
  occ <- logical(n)
  for (m in sample(split(units, units$unit))) for (t in seq_len(max_try)) {
    st  <- m$first + floor(runif(1) * (m$n_chr - (m$e - m$s)))
    pos <- unlist(Map(seq, st, st + m$e - m$s))
    if (!any(occ[pos])) { occ[pos] <- TRUE; break }
    if (t == max_try) warning("an inversion could not be placed")
  }
  occ
}

signals <- c(high_fdm = "intro", discordant = "disc", both = "both")

enrich_one <- function(d, type) {
  u <- make_units(d, type); if (is.null(u)) return(NULL)
  inv <- logical(nrow(d)); for (k in seq_len(nrow(u))) inv[u$s[k]:u$e[k]] <- TRUE
  pct  <- function(mask) sapply(signals, function(s) mean(d[[s]][mask]))
  obs  <- pct(inv)
  null <- replicate(n_perm, pct(place_units(u, nrow(d))))
  m0   <- rowMeans(null)                     # expected % on the same chromosomes
  tibble(inv_type = type, signal = names(signals),
         n_in_inv = sum(inv), n_units = n_distinct(u$unit),
         n_signal_in_inv = sapply(signals, function(s) sum(d[[s]] & inv)),
         pct_in_inv = 100 * obs, pct_expected = 100 * m0, pct_genomewide = 100 * pct(TRUE),
         enrichment = obs / m0,
         exp_lo = apply(null, 1, quantile, 0.05, type = 1) / m0,
         exp_hi = apply(null, 1, quantile, 0.95, type = 1) / m0,
         p_enriched = (rowSums(null >= obs) + 1) / (n_perm + 1),
         p_depleted = (rowSums(null <= obs) + 1) / (n_perm + 1),
         n_distinct_null = apply(null, 1, function(v) n_distinct(round(v, 6))))
}

res_inv <- w_inv %>% group_by(Focal_genome) %>%
  group_modify(~ bind_rows(lapply(c("shared", "unique", "any"), enrich_one, d = .x))) %>%
  ungroup()
print(res_inv %>% mutate(across(where(is.double), ~ signif(.x, 3))) %>% data.frame())


### FIGURE
sig_lab <- c(high_fdm   = paste0('High~f[dM]~"(SNP-based, >', cut_lab, ')"'),
             discordant = '"Discordant (graph-based)"',
             both       = '"Both methods"')

pd <- res_inv %>% filter(inv_type != "any") %>%
  mutate(genome = factor(Focal_genome, levels = rev(c("rPodRaf1", "rPodFil1", "rPodTil1"))),
         signal = factor(signal, names(sig_lab), sig_lab),
         where  = if_else(inv_type == "shared", "Shared inversions", "Unique inversions"),
         p_lab  = case_when(p_enriched < 0.001 ~ "p < 0.001",
                            p_enriched < 0.05  ~ sprintf("p = %.3f", p_enriched),
                            p_depleted < 0.05  ~ sprintf("depleted, p = %.3f", p_depleted),
                            TRUE ~ "n.s."))

pc <- bind_rows(distinct(pd, genome, signal, pct = pct_genomewide, where = "Genome-wide"),
                transmute(pd, genome, signal, pct = pct_in_inv, where)) %>%
  mutate(where = factor(where, rev(names(col_inv)))) %>%
  ggplot(aes(pct, factor(genome, levels = rev(c("rPodRaf1", "rPodFil1", "rPodTil1"))), fill = where)) +
  geom_col(position = position_dodge(0.8), width = 0.75, colour = "grey30", linewidth = 0.15) +
  facet_wrap(~ signal, scales = "free_x", labeller = label_parsed) +
  scale_fill_manual(values = col_inv, breaks = names(col_inv)) +
  labs(x = "Windows with signal (%)", y = NULL,
       title = "Share of windows with signal, inside inversions vs genome-wide") +
  theme_fig

pe <- pd %>% mutate(y = as.numeric(genome) + if_else(inv_type == "shared", 0.18, -0.18)) %>%
  ggplot() +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_segment(aes(x = exp_lo, xend = exp_hi, y = y, yend = y), colour = "grey85", linewidth = 3) +
  geom_point(aes(enrichment, y, fill = where), shape = 21, size = 2.2, colour = "grey20",
             stroke = 0.3, show.legend = FALSE) +
  geom_text(aes(pmax(enrichment, exp_hi), y, label = p_lab), hjust = -0.15, size = 6.5 / .pt) +
  facet_wrap(~ signal, scales = "free_x", labeller = label_parsed) +
  scale_fill_manual(values = col_inv) +
  scale_y_continuous(breaks = seq_along(levels(pd$genome)), labels = levels(pd$genome)) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.05, 0.45))) +
  labs(x = "Enrichment (observed / expected %)", y = NULL,
       title = "Enrichment relative to the same chromosomes\nGrey bars: 5th-95th percentile if inversions were placed at random on their own chromosomes") +
  theme_fig

fig2 <- pc / pe + plot_annotation(tag_levels = "a")

#REVERSED COLOUR SCHEME
col_lab <- c(disc_pct = '"Discordant (%)"',
             fdm_pct  = 'High~f[dM]~"(%)"',
             disc_enr = '"Enrichment: discordant"',
             fdm_enr  = 'Enrichment:~high~f[dM]')

row_y <- setNames(3:1, where_levels)            # Genome-wide on top
bar_h <- 0.35                                   # half bar height

## bars (as rectangles, so they share the numeric y with the points)
bars <- bind_rows(
  vals %>% transmute(Focal_genome, where, col = "disc_pct", total = discordant, both),
  vals %>% transmute(Focal_genome, where, col = "fdm_pct",  total = high_fdm,   both)
) %>%
  mutate(y = row_y[as.character(where)])

rects <- bind_rows(
  bars %>% transmute(Focal_genome, col, y, xmin = 0,    xmax = both,  part = lab_both),
  bars %>% transmute(Focal_genome, col, y, xmin = both, xmax = total, part = lab_one)
)

## enrichment points
enr <- bind_rows(
  r2 %>% filter(signal %in% c("discordant", "both")) %>% mutate(col = "disc_enr"),
  r2 %>% filter(signal %in% c("high_fdm",   "both")) %>% mutate(col = "fdm_enr")
) %>%
  mutate(part  = if_else(signal == "both", lab_both, lab_one),
         y     = row_y[where] + if_else(signal == "both", -0.15, 0.15),
         p_lab = case_when(p_enriched < 0.001 ~ "p < 0.001",
                           p_enriched < 0.05  ~ sprintf("p = %.3f", p_enriched),
                           p_depleted < 0.05  ~ sprintf("depl., p = %.3f", p_depleted),
                           TRUE ~ "n.s."))

## dashed line at 1 and x = 0 only in the enrichment columns
ref <- tibble(col = c("disc_enr", "fdm_enr"))

fix <- function(d) d %>% mutate(Focal_genome = factor(Focal_genome, genome_levels),
                                col = factor(col, names(col_lab), col_lab))
rects <- fix(rects); bars <- fix(bars); enr <- fix(enr)
ref   <- ref %>% mutate(col = factor(col, names(col_lab), col_lab))

fig2 <- ggplot() +
  geom_vline(data = ref, aes(xintercept = 1), linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_blank(data = ref, aes(x = 0)) +
  # bars
  geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = y - bar_h, ymax = y + bar_h, fill = part),
            colour = "grey30", linewidth = 0.15) + xlim(0,40) +
  geom_text(data = bars, aes(x = total, y = y, label = sprintf("%.0f%% (%.0f%% both)", total, both)),
            hjust = -0.08, size = 5.5 / .pt) +
  # enrichment
  geom_segment(data = enr, aes(x = exp_lo, xend = exp_hi, y = y, yend = y), colour = "grey88", linewidth = 2.5) +
  geom_point(data = enr, aes(x = enrichment, y = y, fill = part), shape = 21, colour = "grey20",
             size = 2, stroke = 0.3) +
  geom_text(data = enr, aes(x = pmax(enrichment, exp_hi, na.rm = TRUE), y = y, label = p_lab),
            hjust = -0.15, size = 5 / .pt) +
  facet_grid(Focal_genome ~ col, scales = "free_x", switch = "y", labeller = label_parsed) +
  scale_fill_manual(values = col_sig, breaks = names(col_sig)) +
  scale_y_continuous(breaks = row_y, labels = names(row_y), limits = c(0.5, 3.5), expand = c(0, 0)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.7))) +
  labs(x = NULL, y = NULL,
       title = "Windows with introgression signal in inversions vs genome-wide") +
  theme_fig +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 8),
        axis.text.x = element_text(size = 7, colour = "black"),
        axis.ticks.x = element_line(colour = "black"),
        panel.spacing.x = unit(0.8, "lines"),
        legend.position = "bottom")

fig2

## TASK 3: Check which inversions are driving this pattern
d   <- if (exists("w_inv")) w_inv else w          # window table used in the inversion test
gen <- "rPodRaf1"

## windows of this genome, with the inversion(s) each one overlaps (shared only)
d_g    <- d %>% filter(Focal_genome == gen)
ov_sh  <- ov %>% filter(queries %in% d_g$queries, inv_type == "shared")

## background rate per chromosome: windows NOT in any shared inversion
bg <- d_g %>%
  filter(!queries %in% ov_sh$queries) %>%
  group_by(chrom) %>%
  summarise(bg_fdm  = mean(intro), bg_disc = mean(disc), bg_both = mean(both), .groups = "drop")

## one row per inversion: windows with each signal vs what its chromosome would give
per_inv <- ov_sh %>%
  distinct(inv_id, cluster, queries, inv_start, inv_end) %>%
  inner_join(d_g %>% select(queries, chrom, Focal_chr, intro, disc, both), by = "queries") %>%
  group_by(inv_id, cluster, Focal_chr, chrom) %>%
  summarise(start = min(inv_start), end = max(inv_end), length_Mb = (end - start) / 1e6,
            n_windows = n(), n_fdm = sum(intro), n_disc = sum(disc), n_both = sum(both),
            .groups = "drop") %>%
  left_join(bg, by = "chrom") %>%
  mutate(pct_fdm   = 100 * n_fdm  / n_windows,
         pct_disc  = 100 * n_disc / n_windows,
         pct_both  = 100 * n_both / n_windows,
         # excess = windows with signal beyond what the chromosome background predicts
         excess_fdm  = n_fdm  - n_windows * bg_fdm,
         excess_disc = n_disc - n_windows * bg_disc,
         excess_both = n_both - n_windows * bg_both) %>%
  arrange(desc(excess_both))

## share of the total excess each inversion accounts for
per_inv <- per_inv %>%
  mutate(across(c(excess_fdm, excess_disc, excess_both),
                ~ round(100 * .x / sum(.x), 1), .names = "share_{.col}"))

per_inv %>%
  select(cluster, Focal_chr, start, end, length_Mb, n_windows,
         n_fdm, pct_fdm, n_disc, pct_disc, n_both, pct_both,
         excess_both, share_excess_both, share_excess_fdm, share_excess_disc) %>%
  mutate(across(where(is.double), ~ round(.x, 2))) %>%
  data.frame()

inv_partners <- all_invs %>%
  mutate(cluster = paste(chr, clusters.membership),
         genome  = sub("#.*", "", species)) %>%
  group_by(cluster) %>%
  summarise(genomes_with_inversion = paste(sort(unique(genome)), collapse = ", "),
            n_genomes = n_distinct(genome), .groups = "drop")

per_inv %>% left_join(inv_partners, by = "cluster") %>%
  select(cluster, Focal_chr, length_Mb, n_windows, pct_both, genomes_with_inversion) %>%
  data.frame()

sig_partner <- x_all %>%
  filter(Focal_genome == gen) %>%
  left_join(cuts, by = "trio") %>%
  inner_join(ov %>% filter(inv_type == "shared") %>% distinct(inv_id, queries), by = "queries") %>%
  left_join(per_inv %>% select(inv_id, cluster), by = "inv_id")

# f_dM: in each inversion, how many windows are high-f_dM per P3 (trio)
fdm_partner <- sig_partner %>%
  filter(!is.na(f_dM)) %>%
  group_by(cluster, P3 = Compared_genome_fdm, queries) %>%
  summarise(high = any(f_dM >= cut), .groups = "drop") %>%
  group_by(cluster, P3) %>%
  summarise(n_windows = n(), n_high = sum(high), pct_high = round(100 * mean(high), 1), .groups = "drop")

# graph: in each inversion, which genome the discordant windows match best
pg_partner <- sig_partner %>%
  filter(window_description == "Discordant") %>%
  distinct(cluster, queries, Compared_genome_pg) %>%
  count(cluster, Compared_genome_pg, name = "n_discordant_windows") %>%
  group_by(cluster) %>% mutate(pct = round(100 * n_discordant_windows / sum(n_discordant_windows), 1))

fdm_partner %>% arrange(cluster, desc(pct_high)) %>% data.frame()
pg_partner  %>% arrange(cluster, desc(n_discordant_windows)) %>% data.frame()

# TASK 3: Discordance within inversions measured at a fine scale
files_dispnodes_within_inv=list.files("../INVERSIONS/", pattern = "paf.dispnodes.csv", recursive = T, full.names = T)
final = NULL
for (x in files_dispnodes_within_inv){
  species = paste0(sapply(str_split(sapply(str_split(x, "impg."), .subset, 2), "_"), .subset, 1), "#", sapply(str_split(sapply(str_split(x, "impg."), .subset, 2), "_"), .subset, 2))
  df = read.delim(x, sep = ",")
  if (nrow(df[grepl(species, df$Focal_Path),]) > 0){
    df = df[grepl(species, df$Focal_Path),] %>% mutate(Shared_pct = round(Shared_pct,0))
    df = df %>% 
      mutate(Compared_genome = sapply(str_split(Compared_Path, ":"), .subset, 1))  %>% 
      mutate(Compared_species = sapply(str_split(Compared_genome, "#"), .subset, 1)) %>%
      group_by(Focal_Path, Chromosome_Window_Start, Chromosome_Window_End, Compared_species) %>%
      summarise(Shared_pct_genome = max(Shared_pct, na.rm = TRUE), .groups = "drop")  %>%
      group_by(Focal_Path, Chromosome_Window_Start, Chromosome_Window_End) %>%
      mutate(
        rank_desc   = rank(-Shared_pct_genome, ties.method = "first"),
        top_val     = max(Shared_pct_genome, na.rm = TRUE),
        second_val  = sort(Shared_pct_genome, decreasing = TRUE)[2],
        rest_median = median(Shared_pct_genome[rank_desc != 1], na.rm = TRUE),
        rest_mad    = mad(Shared_pct_genome[rank_desc != 1], na.rm = TRUE),
        margin_abs  = top_val - second_val,
        robust_z    = (top_val - rest_median) / (rest_mad + 1e-3)
      ) %>%
      ungroup() %>% data.frame()
    df = df[df$Shared_pct_genome == df$top_val,]
    df$species = species
    final = rbind(final,df) 
  } else {
    print(x)
  }
}
final = final[which(final$robust_z >= 1 & final$margin_abs >=1 & final$Shared_pct_genome >= 20),]
final = final %>% 
  left_join(sample_data[,c(16,17)] %>% dplyr::rename(Compared_species = MyName)) %>% 
  mutate(inv_ids = str_replace(str_replace(Focal_Path, ":", "_"), "-", "_")) %>% dplyr::select(15,13,5,14)  %>% unique()

clade_order <- c("Iberian", "Muralis", "Siculus", "Sicilian-Maltese", "Western", "Balkan")

plot_data <- final %>%
  left_join(
    invs %>%
      mutate(inv_ids = paste0(species, "_", start_species_syri, "_", end_species_syri)),
    by = "inv_ids"
  ) %>%
  mutate(species.x = str_remove(str_remove(species.x, "#1"), "#2")) %>%
  mutate(clade = factor(clade, levels = clade_order))

plot_data = plot_data %>% 
  mutate(reduction = if_else(is.na(max_start),start_species_syri, max_start )) %>% 
  group_by(species.x, reduction, clusters.membership) %>% 
  slice_max(Shared_pct_genome, with_ties = FALSE)

inv_order <- plot_data %>%
  group_by(clade) %>%
  arrange(inv_ids, .by_group = TRUE) %>%
  pull(inv_ids) %>%
  unique()

plot_data <- plot_data %>%
  mutate(inv_ids = factor(inv_ids, levels = inv_order))

highlight_lookup <- tribble(
  ~species.x,   ~clade,                 ~highlight,
  "rPodFil1",   "Sicilian-Maltese",     "Phylogenetically concordant",
  "rPodFil1",   "Balkan",               "Confirmed admixture",
  
  "rPodRaf1",   "Sicilian-Maltese",     "Phylogenetically concordant",
  "rPodRaf1",   "Muralis",              "Confirmed admixture",
  "rPodRaf1",   "Siculus",              "Confirmed admixture",
  
  "rPodTil1",   "Western",              "Phylogenetically concordant",
  "rPodTil1",   "Sicilian-Maltese",     "Confirmed admixture",
  "rPodTil1",   "Iberian",              "Confirmed admixture"
) %>%
  mutate(clade = factor(clade, levels = clade_order))
plot_data <- plot_data %>%
  left_join(highlight_lookup, by = c("species.x", "clade"))

### FIGURE
p_inv <- ggplot(
  plot_data,
  aes(x = clade, y = inv_ids)
) +
  geom_tile(
    aes(fill = Shared_pct_genome),
    color = NA
  ) +
  geom_tile(
    aes(color = highlight),
    fill = NA,
    linewidth = 0.9,
    width = 0.95,
    height = 0.95
  ) +
  facet_grid2(
    cols = vars(species.x),
    scales = "free_y",
    independent = "y"
  ) +
  scale_fill_viridis_c(
    option = "viridis",
    name = "Shared (%)",
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    na.value = "grey90"
  ) +
  scale_color_manual(
    name = "Highlight",
    values = c(
      "Phylogenetically concordant" = "black",
      "Confirmed admixture" = "red"
    ),
    na.value = NA,
    breaks = c("Phylogenetically concordant", "Confirmed admixture")
  ) +
  guides(
    color = guide_legend(
      override.aes = list(fill = NA, linewidth = 1.2)
    )
  ) +
  labs(
    x = "Clade",
    y = "Inversions"
  ) +
  theme_bw(base_size = 14) +
  theme(
    text = element_text(size = 14, color = "black"),
    
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text.x = element_text(size = 12, face = "bold"),
    strip.text.y = element_text(size = 12, face = "bold", angle = 0),
    
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.height = unit(0.6, "cm"),
    legend.key.width = unit(0.4, "cm"),
    legend.position = "right",
    legend.box = "vertical",
    
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = unit(0.4, "lines"),
    panel.border = element_rect(color = "grey40", linewidth = 0.3),
    
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    
    plot.margin = margin(5, 5, 5, 5)
  )

pdf("../Figures/Inversions_dispnodesimilarity_Raffonei_Filfolensis_Tiliguerta.pdf", width = 12, height = 4)
p_inv
dev.off()

#TASK 4: Inverted alignments 
library(SVbyEye)
chr_map = read.delim("../chromosome_sets/community.chr.map")

pafs = chr_map[chr_map$chromosome %in% unique(sapply(str_split(sapply(str_split(filtered_inversions$inv_id, "_"), .subset, 1), "#"), .subset, 3)),]$community
pafs = list.files(paste0("/home/zajac/SYRI/community", pafs, "/"), pattern = "paf", recursive = T, full.names = T)
pafs_for_plotting = NULL
for (i in pafs){
  name = str_remove(str_remove(sapply(str_split(i, "/"), .subset, 8), ".rev.fasta.sorted.paf"),  ".fasta.sorted.paf")
  paf.table <- readPaf(
    paf.file = i,
    include.paf.tags = TRUE, restrict.paf.tags = "cg"
  )
  pafs_for_plotting[[name]] = paf.table
}

inversions_to_check_pafs = apply(filtered_inversions, 1, function(x){
  chr = sapply(str_split(sapply(str_split(x[["inv_id"]], "_"), .subset, 1), "#"), .subset, 3)
  start = as.numeric(sapply(str_split(x[["inv_id"]], "_"), .subset, 2))
  end = as.numeric(sapply(str_split(x[["inv_id"]], "_"), .subset, 3))
  newpafs = NULL
  for (i in names(pafs_for_plotting)[grepl(chr, names(pafs_for_plotting))]){
    out = pafs_for_plotting[[i]][pafs_for_plotting[[i]]$q.start > start & pafs_for_plotting[[i]]$q.end < end,]
    newpafs[[i]] = out
  }
  allnewpafs = bind_rows(newpafs)
  return(allnewpafs)
})


miroplots = NULL
for (seq in 1:length(inversions_to_check_pafs)){
  plots = NULL
  for (x in unique(inversions_to_check_pafs[[seq]]$q.name)){
    p = plotMiro(inversions_to_check_pafs[[seq]][inversions_to_check_pafs[[seq]]$q.name == x,], genomic.scale = "kbp")
    plots[[x]] = p
  }
  miroplots[[seq]] = plots
}
