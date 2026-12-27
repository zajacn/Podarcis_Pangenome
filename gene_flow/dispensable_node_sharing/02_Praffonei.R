## This script analyses colinear disp node sharing in Podarcis raffonei

library(dplyr)
library(tidyverse)
library(GenomicRanges)
library(ggplot2)
source("../scripts/functions.R")
chrs_to_flip <- c("1","4","7","8","11","12")
## Load community to map

chr_map = read.delim("/home/zajac/chromosome_sets/community.chr.map")

sample_data = read.delim("/groups/mpistaff/Zajac/genomes/sample_data.tsv")
smp = c(setNames(sample_data$clade,paste0(sample_data$MyName, "#1")), setNames(sample_data$clade,paste0(sample_data$MyName, "#2")))
sample_data$clade = factor(sample_data$clade, levels = c("Balkan", "Muralis", "Siculus", "Iberian", "Sicilian-Maltese", "Western"))

clade_colours = setNames(c("brown","green","yellow","magenta2","cyan4", "blue"), c("Balkan", "Muralis", "Siculus", "Iberian", "Sicilian-Maltese", "Western"))

##Load inversions
invs = read.delim("../INVERSIONS/inversions.syri.impg.mapc.filtered.clustered.0.9.txt")
shared = invs[invs$is_singleton == "FALSE",] %>% 
  dplyr::select("chr" , "species_list","max_start","min_end","mean_length") %>% 
  separate(species_list, into = c("species", "haplotype"), sep = "#") %>%
  dplyr::select(1,2,4,5,6) %>% 
  unique() %>% 
  pivot_wider(names_from = species, values_from = mean_length) %>% 
  replace(is.na(.),0) %>% mutate(across(c(4:17), ~ if_else(. > 0, 1,0))) %>%
  mutate(N = rowSums(.[4:17])) 

invs$shared_between_species = ""
invs[paste0(invs$max_start, "-", invs$min_end) %in% paste0(shared[shared$N >1,]$max_start,"-",shared[shared$N >1,]$min_end),]$shared_between_species = "Yes"

##Load bed files for all species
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

#Because the all_noncolinear and colinear dataframe is windows of 50kb while the inversions are less than that I will calculate the similarity of raffonei to other species within inversion separately (recompute for precision)
files_dispnodes_within_inv=list.files("../INVERSIONS/", pattern = "paf.dispnodes.csv", recursive = T, full.names = T)
final = NULL
for (x in files_dispnodes_within_inv){
  species = sapply(str_split(sapply(str_split(x, "impg."), .subset, 2), "_"), .subset, 1)
  df = read.delim(x, sep = ",")
  if (nrow(df[grepl(species, df$Focal_Path),]) > 0){
    df = df[grepl(species, df$Focal_Path),] %>% mutate(Shared_pct = round(Shared_pct,0))
    df = df %>% slice_max(Shared_pct, with_ties = T)
    df$species = species
    final = rbind(final,df) 
  } else {
    print(x)
  }
}
final = final %>% 
  separate(Compared_Path, into = c("Compared_Path", "coordinates"), sep = ":") %>%  
  separate(Compared_Path, into = c("MyName", "Compared_Hap", "Compared_CHr"), sep = "#") %>% 
  left_join(sample_data[,c(16,17)]) %>% 
  mutate(inv_ids = str_replace(str_replace(Focal_Path, ":", "_"), "-", "_")) %>% dplyr::select(14,8,13,12) 
final = final %>% separate(inv_ids, into = c("chr", "subject_start", "subject_end"), sep = "_")

##Load trees built from whole sequence alignments
snp_trees = read.delim("../INVERSIONS/snp.data.trees.summary.txt", header = F)
snp_trees$V1 = str_remove(sapply(str_split(str_remove(snp_trees$V1, ".vcf.vcf.gz.min4.phy.iqtree"), "/"), .subset, 2), "inv_") 
snp_trees = snp_trees %>% separate(V1, into = c("chr", "coord"), ":") %>% separate(coord, into = c("start", "end"), "-")
snp_trees = merge(snp_trees, invs[grepl("rPodRaf1", invs$species) & invs$width > 1000, c("chr","start","end", "species", "subject_start", "subject_end")], by = c("chr","start","end"))
colnames(snp_trees) = c("chr","start","end", "clade", "bootstrap", "species", "subject_start", "subject_end")

#Check how many snps have been used per tree
nb_snps = NULL
for (i in list.files("../INVERSIONS/", pattern = "vcf.gz$", recursive = T, full.names = T)[grepl("inv", list.files("../INVERSIONS/", pattern = "vcf.gz$", recursive = T, full.names = T))]){
  df = read.vcfR(i)
  df = length(df@fix)
  nb_snps = rbind(nb_snps, data.frame(i, df))
}
mean(nb_snps$df)

##Combine all of this information into a single plot
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)

all_invs_raffonei = invs[invs$species_list == "rPodRaf1#1",]
shared_raffonei = merge(shared[shared$rPodRaf1 == 1,-13] %>% 
                          pivot_longer(cols = c(4:16)) %>% 
                          filter(value > 0) %>% 
                          mutate(species_list = "rPodRaf1#1") %>% 
                          filter(name != "rPodRaf1"), 
                        sample_data[c(16,17)], by.x = "name", by.y = "MyName") %>% 
  dplyr::rename(presenceinotherclades = clade)
all_invs_raffonei = merge(all_invs_raffonei, shared_raffonei, by = c("species_list", "max_start", "min_end"), all.x = TRUE) %>% unique()
all_invs_raffonei = merge(all_invs_raffonei, final, by.x = c("species","start_species_syri","end_species_syri"), by.y = c("species","subject_start","subject_end"), all = TRUE) %>% unique()

all_invs_raffonei$inv_ids = paste0(all_invs_raffonei$species,"_", all_invs_raffonei$start_species_syri, "_", all_invs_raffonei$end_species_syri)
all_invs_raffonei = all_invs_raffonei %>% mutate(presenceinotherclades = if_else(is.na(presenceinotherclades), "unique", presenceinotherclades))

presence_df = all_invs_raffonei[,c("inv_ids", "presenceinotherclades", "N.y")] 
presence_df = presence_df[presence_df$presenceinotherclades != "unique",]
presence_df$present <- TRUE
colnames(presence_df) = c("inv_ids", "clade", "NumberofSpecies", "present")
presence_df = unique(presence_df)
seq_df = all_invs_raffonei[,c("inv_ids", "clade", "Shared_pct")] 
seq_df = seq_df[!is.na(seq_df$clade),]
seq_df$dispsimilarity = TRUE
colnames(seq_df) = c("inv_ids", "clade", "DispNodePerc", "dispsimilarity")
seq_df = unique(seq_df)
trees_df = snp_trees
trees_df$inv_ids = paste0(snp_trees$species,"_", snp_trees$subject_start, "_", snp_trees$subject_end)
trees_df$snp_tree = TRUE
trees_df = trees_df[,c("inv_ids","clade", "snp_tree", "bootstrap")]
trees_df = trees_df[!is.na(trees_df$clade),]
colnames(trees_df) = c("inv_ids","clade", "snp_tree", "bootstrap")
inversion_order <- all_invs_raffonei[,26, drop = FALSE] %>% mutate(chr = sapply(str_split(sapply(str_split(inv_ids, "#"), .subset ,3), "_"),.subset,1))   %>% arrange(as.numeric(chr)) %>% unique() %>% pull(inv_ids)
species_order <- c("Iberian", "Muralis", "Siculus", "Sicilian-Maltese", "Western", "Balkan")

hits_long = merge(merge(presence_df, seq_df, by = c("inv_ids", "clade"), all = TRUE), trees_df, by = c("inv_ids", "clade"), all = TRUE)
order = hits_long %>% mutate(Chr = sapply(str_split(str_replace(inv_ids, "_", "#"), "#"), .subset, 3)) %>% arrange(as.numeric(Chr)) %>% pull(inv_ids)
order = unique(order)
text = hits_long[,c(1,2,3,5,8)] %>% dplyr::rename(present = NumberofSpecies, dispsimilarity = DispNodePerc, snp_tree = bootstrap) %>% reshape2::melt(id.vars = c("inv_ids", "clade")) %>% dplyr::rename(category = variable) %>% mutate( n = if_else(is.na(value), 0, value), inv_ids = factor(inv_ids, levels = rev(order)), clade = factor(clade, levels = species_order),category = factor( category, levels = c("present", "dispsimilarity", "snp_tree") ))
hits_long = hits_long[,c(1,2,4,6,7)] %>% reshape2::melt(id.vars = c("inv_ids", "clade")) %>% dplyr::rename(category = variable) %>% mutate( n = if_else(is.na(value), 0, 1), inv_ids = factor(inv_ids, levels = rev(order)), clade = factor(clade, levels = species_order),category = factor( category, levels = c("present", "dispsimilarity", "snp_tree") )) 
hits_long = hits_long %>% mutate(category2 = if_else(inv_ids %in% setdiff(seq_df$inv_ids, presence_df$inv_ids), "Unique to Raffonei", "Shared with other species"))
text = text %>% mutate(category2 = if_else(inv_ids %in% setdiff(seq_df$inv_ids, presence_df$inv_ids), "Unique to Raffonei", "Shared with other species"))


p2 = ggplot( hits_long, aes(x = category, y = inv_ids)) +
  geom_tile(
    aes(fill = ifelse( n == 1, as.character(category), "empty")),
    color = "grey85",
    linewidth = 0.3
  ) + geom_text(data = text[text$n != 0,], aes(x = category, y = inv_ids, label = round(n,0))) +
  facet_grid(
    category2 ~ clade,
    scales = "free",
    space = "free"
  ) +
  scale_fill_manual(
    values = c(
      present = "#2C7FB8",
      dispsimilarity = "#F2B701",
      snp_tree = "purple",
      empty = "white"
    ),
    breaks = c("present", "dispsimilarity", "snp_tree"),
    labels = c("Matching breakpoints", "Dispensable nodes sharing", "SNP tree relatedness"),
    name = "Match type"
  ) +
  labs(
    x = NULL,
    y = "Inversion"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),
    strip.background = element_rect(fill = "grey90", color = "grey60"),
    strip.text.x = element_text(size = 8, face = "bold"),
    legend.position = "left",
    text = element_text(size = 16)
  ) 

p3 = hits_long[match(order, hits_long$inv_ids),c(1,6), drop = FALSE] %>% unique() %>% 
  mutate(ll = inv_ids) %>% 
  separate(ll, into = c("Seqname", "start", "end"), sep = "_") %>% 
  mutate(length = as.numeric(end)- as.numeric(start) ) %>% 
  ggplot(aes(length,inv_ids)) + 
  geom_col() + theme_bw() + 
  facet_grid(category2 ~ . ,space = "free", scales = "free") + 
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(), text = element_text(size = 14)) + 
  scale_x_log10()

pdf("../Figures/Raffonei_full_analysis.pdf", width = 15, height = 9)
p2 + p3 + plot_layout(widths = c(8,3))
dev.off()

## Plot karyotype
library(RIdeogram)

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
all_invs = read.delim("../INVERSIONS/inversions.syri.impg.mapc.filtered.clustered.0.9.txt")
shared = all_invs[all_invs$is_singleton == "FALSE",] %>% 
  dplyr::select("species","chr", "max_start" ,"min_end", "mean_length") %>% 
  separate(species, into = c("species", "haplotype", "chr"), sep = "#") %>%
  dplyr::select(1,3,4,5,6) %>% 
  unique() %>% 
  pivot_wider(names_from = species, values_from = mean_length) %>% 
  replace(is.na(.),0) %>% mutate(across(c(4:17), ~ if_else(. > 0, 1,0))) %>%
  mutate(N = rowSums(.[4:17])) 
all_invs$shared_between_species = ""
all_invs[paste0(all_invs$max_start, "-", all_invs$min_end) %in% paste0(shared[shared$N >1,]$max_start,"-",shared[shared$N >1,]$min_end),]$shared_between_species = "Yes"
all_invs <- all_invs %>% left_join(bed %>% dplyr::rename(chr = Chr), by = "chr")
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
# 3. Flip syri + impg coordinates
# ---------------------------------------------------------------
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

pdf("../Figures/Raffonei_introgressedregions_pgdsuite_comb.pdf", width = 10, height = 6)
ggplot(mosaic, aes(x = Start, y = Value, fill = Value)) + 
  geom_line()  + 
  geom_segment(data = all_invs[all_invs$species_list == "rPodRaf1#1",] %>% 
                 dplyr::rename(Chr = Focal_chr),
               aes(x = start_species_syri, xend = end_species_syri, y = 150, yend = 150, colour =shared_between_species ),linewidth = 3, inherit.aes = FALSE) + 
  geom_point(data = centrs[centrs$Species == "rPodRaf1#1",], 
             aes(x = centromere_start, y = -5), colour = "red", inherit.aes = FALSE, size = 1) + 
  geom_point(data = centrs[centrs$Species == "rPodRaf1#1",], aes(x = centromere_end, y = -5), colour = "red", inherit.aes = FALSE, size = 1) + 
  facet_grid(factor(Chr, levels = c(seq(1,18,1), "Z"))~.) + 
  theme_classic() + 
  scale_colour_manual(values = c("#5C415D", "#C89933"))
dev.off()

