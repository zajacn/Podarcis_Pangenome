library(tidyverse)


meta_raf <- read_tsv("../INVERSIONS/raffonei/rPodRaf1_inv_metadata_clean.tsv", na = character()) %>%
  dplyr::rename(chrom = V1, start = V2, end = V3, inv_id = V4) %>%
  mutate(shared_status = if_else(shared_between_species == "Yes", "Shared", "Unique")) %>%
  select(chrom, start, end, shared_status)
meta_fil1 = read_tsv("../INVERSIONS/filfolensis/rPodFil1_1_inv_metadata_clean.tsv", na = character()) %>%
  dplyr::rename(chrom = species, start = start_species_syri, end = end_species_syri) %>%
  mutate(shared_status = if_else(shared_between_species == "Yes", "Shared", "Unique")) %>%
  select(chrom, start, end, shared_status)
meta_fil2 = read_tsv("../INVERSIONS/filfolensis/rPodFil1_2_inv_metadata_clean.tsv", na = character()) %>%
  dplyr::rename(chrom = species, start = start_species_syri, end = end_species_syri) %>%
  mutate(shared_status = if_else(shared_between_species == "Yes", "Shared", "Unique")) %>%
  select(chrom, start, end, shared_status)
meta_til1 = read_tsv("../INVERSIONS/tiliguerta/rPodTil1_1_inv_metadata_clean.tsv", na = character()) %>%
  dplyr::rename(chrom = species, start = start_species_syri, end = end_species_syri) %>%
  mutate(shared_status = if_else(shared_between_species == "Yes", "Shared", "Unique")) %>%
  select(chrom, start, end, shared_status)
meta_til2 =  read_tsv("../INVERSIONS/tiliguerta/rPodTil1_2_inv_metadata_clean.tsv", na = character()) %>%
  dplyr::rename(chrom = species, start = start_species_syri, end = end_species_syri) %>%
  mutate(shared_status = if_else(shared_between_species == "Yes", "Shared", "Unique")) %>%
  select(chrom, start, end, shared_status)

meta = rbind(meta_raf, meta_fil1, meta_fil2, meta_til1, meta_til2)
meta %>% count(shared_status)

# Join
dist_raf <- read_tsv("../INVERSIONS/raffonei/distances/rPodRaf1_TE_kimura_distances_binned.tsv",
                 col_names = c("chrom","start","end","TE_name_class","kimura","strand",
                               "bp_chrom","bp_start","bp_end","bp_id","distance","bin")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right") 
dist_fil1 <- read_tsv("../INVERSIONS/filfolensis//distances/rPodFil1_1_TE_kimura_distances_binned.tsv",
         col_names = c("chrom","start","end","TE_name_class","kimura","strand",
                       "bp_chrom","bp_start","bp_end","bp_id","distance","bin")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right")
dist_fil2 <- read_tsv("../INVERSIONS/filfolensis//distances/rPodFil1_1_TE_kimura_distances_binned.tsv",
                      col_names = c("chrom","start","end","TE_name_class","kimura","strand",
                                    "bp_chrom","bp_start","bp_end","bp_id","distance","bin")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right")
dist_til1 <- read_tsv("../INVERSIONS/tiliguerta/distances/rPodTil1_1_TE_kimura_distances_binned.tsv",
                      col_names = c("chrom","start","end","TE_name_class","kimura","strand",
                                    "bp_chrom","bp_start","bp_end","bp_id","distance","bin")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right")
dist_til2 <- read_tsv("../INVERSIONS/tiliguerta/distances/rPodTil1_2_TE_kimura_distances_binned.tsv",
                      col_names = c("chrom","start","end","TE_name_class","kimura","strand",
                                    "bp_chrom","bp_start","bp_end","bp_id","distance","bin")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right")
dist = rbind(dist_raf, dist_fil1, dist_fil2, dist_til1, dist_til2)

dist <- dist %>% left_join(meta[,c(1,2,4)] %>% dplyr::rename(bp_end = start), by = c("chrom", "bp_end")) %>% left_join(meta[,c(1,3,4)] %>% dplyr::rename(bp_start = end), by = c("chrom", "bp_start"))
dist = dist %>% mutate(shared_status = case_when(shared_status.x == "Shared" ~ "Shared",shared_status.y == "Shared" ~ "Shared", .default = "Unique")) %>% data.frame() %>% dplyr::select(-"shared_status.x", -"shared_status.y")
dist$species = paste0(sapply(str_split(dist$chrom, "#"), .subset, 1))

dist %>% count(shared_status)

# Combine all three groups for plotting
bg_raf <- read_tsv("../INVERSIONS/raffonei/TE_bed/rPodRaf1_background_TE_kimura_clean.bed",
               col_names = c("chrom","start","end","TE_name_class","kimura","strand")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right") %>%
  mutate(shared_status = "Background")
bg_fil1 <- read_tsv("../INVERSIONS/filfolensis/TE_bed/rPodFil1_1_background_TE_kimura_clean.bed",
               col_names = c("chrom","start","end","TE_name_class","kimura","strand")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right") %>%
  mutate(shared_status = "Background")
bg_fil2 <- read_tsv("../INVERSIONS/filfolensis/TE_bed/rPodFil1_2_background_TE_kimura_clean.bed",
                    col_names = c("chrom","start","end","TE_name_class","kimura","strand")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right") %>%
  mutate(shared_status = "Background")
bg_til1 <- read_tsv("../INVERSIONS/tiliguerta/TE_bed/rPodTil1_1_background_TE_kimura_clean.bed",
                    col_names = c("chrom","start","end","TE_name_class","kimura","strand")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right") %>%
  mutate(shared_status = "Background")
bg_til2 <- read_tsv("../INVERSIONS/tiliguerta/TE_bed/rPodTil1_2_background_TE_kimura_clean.bed",
                    col_names = c("chrom","start","end","TE_name_class","kimura","strand")) %>%
  separate(TE_name_class, into = c("TE_name","TE_class"), sep = "#", fill = "right") %>%
  mutate(shared_status = "Background")

bg = rbind(bg_raf, bg_fil1, bg_fil2, bg_til1, bg_til2)
bg$species = paste0(sapply(str_split(bg$chrom, "#"), .subset, 1))

combined <- bind_rows(
  dist %>% select(TE_class, kimura, shared_status, species),
  bg   %>% select(TE_class, kimura, shared_status, species)
) %>%
  mutate(shared_status = factor(shared_status, levels = c("Shared","Unique","Background")))

combined %>% count(shared_status)

#define theme
theme_nature_grid <- function(base_size = 7, base_family = "sans") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line         = element_line(color = "black", linewidth = 0.3),
      axis.ticks        = element_line(color = "black", linewidth = 0.3),
      axis.ticks.length = unit(1.2, "pt"),
      axis.text         = element_text(color = "black", size = base_size),
      axis.title        = element_text(color = "black", size = base_size + 1),
      strip.background  = element_rect(fill = "grey90", color = NA),
      strip.text        = element_text(size = base_size, face = "bold",
                                       margin = margin(b = 2, t = 2)),
      legend.title      = element_blank(),
      legend.text       = element_text(size = base_size),
      legend.key.size   = unit(7, "pt"),
      legend.position   = "none",
      panel.spacing     = unit(0.3, "lines"),
      plot.title        = element_blank(),
      panel.grid.major  = element_line(color = "grey88", linewidth = 0.2),
      panel.grid.minor  = element_line(color = "grey93", linewidth = 0.1)
    )
}


#Stats
min_n <- 20

pairwise_stats_sp <- combined %>%
  group_by(species, TE_class) %>%
  filter(sum(shared_status == "Shared") >= min_n,
         sum(shared_status == "Unique") >= min_n,
         sum(shared_status == "Background") >= min_n) %>%
  summarize(
    p_shared_vs_bg = wilcox.test(kimura[shared_status=="Shared"],
                                 kimura[shared_status=="Background"],
                                 alternative = "less")$p.value,
    p_unique_vs_bg = wilcox.test(kimura[shared_status=="Unique"],
                                 kimura[shared_status=="Background"],
                                 alternative = "less")$p.value,
    median_shared = median(kimura[shared_status=="Shared"]),
    median_unique = median(kimura[shared_status=="Unique"]),
    median_bg     = median(kimura[shared_status=="Background"]),
    n_shared = sum(shared_status=="Shared"),
    n_unique = sum(shared_status=="Unique"),
    n_bg     = sum(shared_status=="Background"),
    .groups = "drop"
  ) %>%
  group_by(species) %>%
  mutate(
    padj_shared_vs_bg = p.adjust(p_shared_vs_bg, method = "BH"),
    padj_unique_vs_bg = p.adjust(p_unique_vs_bg, method = "BH")
  ) %>%
  ungroup() %>%
  mutate(
    effect_shared_vs_bg = median_shared - median_bg,   # negative = younger
    effect_unique_vs_bg = median_unique - median_bg,   # negative = younger
    max_effect = pmax(abs(effect_shared_vs_bg), abs(effect_unique_vs_bg))
  )

pairwise_stats_sp %>% arrange(padj_shared_vs_bg) %>% print(n = 30)

final_classes <- pairwise_stats_sp %>%
  filter(!TE_class %in% c("LINE", "DNA")) %>%
  filter(padj_shared_vs_bg < 0.05 | padj_unique_vs_bg < 0.05) %>%
  filter(effect_shared_vs_bg < 0 | effect_unique_vs_bg < 0) %>%
  distinct(TE_class) %>%
  pull(TE_class)

final_classes
length(final_classes)

sig_detail <- pairwise_stats_sp %>%
  filter(TE_class %in% final_classes) %>%
  mutate(
    sig_shared = padj_shared_vs_bg < 0.05,
    sig_unique = padj_unique_vs_bg < 0.05
  ) %>%
  select(species, TE_class, padj_shared_vs_bg, sig_shared,
         padj_unique_vs_bg, sig_unique,
         effect_shared_vs_bg, effect_unique_vs_bg)

sig_detail %>% arrange(TE_class, species) %>% print(n = Inf)

sig_wide <- sig_detail %>%
  mutate(status = case_when(
    sig_shared & sig_unique  ~ "Both",
    sig_shared & !sig_unique ~ "Shared only",
    !sig_shared & sig_unique ~ "Unique only",
    TRUE                     ~ "Neither"
  )) %>%
  select(species, TE_class, status) %>%
  pivot_wider(names_from = species, values_from = status)

sig_wide %>% print(n = Inf)


class_summary <- pairwise_stats_sp %>%
  filter(TE_class %in% final_classes) %>%
  mutate(sig_in_species = (padj_shared_vs_bg < 0.05 | padj_unique_vs_bg < 0.05)) %>%
  group_by(TE_class) %>%
  summarize(
    n_species_significant = sum(sig_in_species),
    n_species_tested = n(),
    fully_consistent = (n_species_significant == n_species_tested),
    max_effect_across_species = max(abs(pmin(effect_shared_vs_bg, effect_unique_vs_bg))),
    .groups = "drop"
  ) %>%
  arrange(desc(n_species_tested), desc(fully_consistent), desc(max_effect_across_species))

class_summary %>% print(n = Inf)

# Final class list: significant (younger) in ALL tested species
final_classes <- class_summary %>%
  filter(n_species_significant == 3) %>%
  arrange(desc(max_effect_across_species)) %>%
  pull(TE_class)

final_classes

stars <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}

sig_annot <- pairwise_stats_sp %>%
  filter(TE_class %in% final_classes) %>%
  mutate(
    label = paste0("S: ", stars(padj_shared_vs_bg), "  U: ", stars(padj_unique_vs_bg)),
    TE_class = factor(TE_class, levels = final_classes)
  ) %>%
  select(species, TE_class, label)

sig_annot

combined_sig <- combined %>%
  filter(TE_class %in% final_classes) %>%
  mutate(
    TE_class = factor(TE_class, levels = final_classes),
    shared_status = factor(shared_status, levels = c("Background","Unique","Shared"))
  )

combined_sig %>% count(species, TE_class)

row_plots <- map(final_classes, function(cls) {
  
  df_cls   <- combined_sig %>% filter(TE_class == cls)
  annot_cls <- sig_annot    %>% filter(TE_class == cls)
  
  ggplot(df_cls, aes(x = kimura, color = shared_status)) +
    geom_density(linewidth = 0.9, fill = NA) +
    facet_wrap(~species, nrow = 1, scales = "free_y") +
    geom_text(
      data = annot_cls,
      aes(x = Inf, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = 1.05, vjust = 1.3,
      size = 2.2, color = "grey30"
    ) +
    scale_colour_manual(values = c("Background"="black","Unique"="pink2","Shared"="plum4")) +
    scale_x_continuous(expand = expansion(mult = c(0,0.02))) +
    scale_y_continuous(expand = expansion(mult = c(0,0.12))) +
    labs(x = NULL, y = NULL, title = cls) +
    theme_nature_grid(base_size = 7) +
    theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title   = element_text(size = 7, face = "bold", hjust = 0.5,
                                  margin = margin(b = 3))
    )
})

for (i in 2:length(row_plots)) {
  row_plots[[i]] <- row_plots[[i]] +
    theme(strip.text = element_blank(), strip.background = element_blank())
}

for (i in 1:(length(row_plots) - 1)) {
  row_plots[[i]] <- row_plots[[i]] +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
}

row_plots[[length(row_plots)]] <- row_plots[[length(row_plots)]] +
  labs(x = "Kimura divergence (%, CpG-corrected)")

legend_plot <- ggplot(combined_sig, aes(x = kimura, color = shared_status)) +
  geom_density(linewidth = 0.9) +
  scale_colour_manual(values = c("Background"="black","Unique"="pink2","Shared"="plum4")) +
  theme_nature_grid(base_size = 7) +
  theme(legend.position = "top")

final_panel <- wrap_plots(row_plots, ncol = 1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

final_panel

pdf("../Figures/Kimura_near_breakpoints_Raffonei_Filfolensis_Tiliguerta.pdf", width = 20, height = 10)
final_panel
dev.off()
