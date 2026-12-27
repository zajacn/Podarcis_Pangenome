#Check overlap between SVs and TEs
library(vcfR)
library(utils)
library(dplyr)
library(tidyverse)
library(reshape2)
library(cowplot)
library(patchwork)
library(ezRun)
library(ggbeeswarm)
library(data.table)
library(DT)

# Metadata
sample_data = read.delim("/groups/mpistaff/Zajac/genomes/sample_data.tsv")
sample_data$clade=factor(sample_data$clade,levels=c("Balkan","Sicilian-Maltese","Western","Siculus","Muralis","Iberian"))


# Bed coordinates
bed = read.delim("/groups/mpistaff/Zajac/genomes/ncbi_dataset/data/ALL_corrected_unmasked/rPodCre2.1#1.all.fasta.fai", header = F)
bed$Start = 1
bed = bed[,c(1,6,2)]
colnames(bed) = c("Chr", "Start", "End")

# Repeats and TEs
repeats = fread("../Species_Specific_Masking/repeats.allhaplotypes.tsv", sep = "\t")

# SVs (INDELs)
all_comb = NULL
for (i in list.files("../SV_intersects/largeSVs/", pattern = "merged.DEFAULT")[!grepl("annot",list.files("../SV_intersects/largeSVs/", pattern = "merged.DEFAULT"))]){
    comb = read.vcfR(paste0("../SV_intersects/largeSVs/", i))
    comb = cbind(data.frame(comb@fix), data.frame(comb@gt))
    comb = comb %>% 
      mutate(countALT = nchar(ALT), countN = str_count(ALT, "N")) %>% 
      mutate(perc = countN/countALT) %>% filter(perc < 0.5) 
    comb = comb %>% dplyr::mutate(across(10:23, ~ str_remove(., ":.*"))) %>% 
        mutate(REFLEN = nchar(REF), ALTLEN = nchar(ALT)) %>% 
        mutate(SVTYPE = sub(".*SVTYPE=([^;]+).*", "\\1", INFO),
               TYPE=sub(".*;TYPE=([^;]+).*", "\\1", INFO),
               AVG_LEN = sub(".*AVG_LEN=([^;]+).*", "\\1", INFO), 
               AVG_START = sub(".*AVG_START=([^;]+).*", "\\1", INFO), 
               AVG_END = sub(".*AVG_END=([^;]+).*", "\\1", INFO)) %>% 
        mutate(SVTYPE = case_when(SVTYPE == "INS" ~ "INS", 
               SVTYPE == "DEL" ~ "DEL", 
               (!SVTYPE %in% c("INS", "DEL")) &  !is.na(TYPE) ~ TYPE, 
               (!SVTYPE %in% c("INS", "DEL")) &  is.na(TYPE) ~ "NA"))
    comb = comb[,c(1,2,3,10:23,27:33)]
    comb = comb %>% dplyr::mutate(across(colnames(comb)[4:17], ~ case_when(. == "0|0" ~ 0, . == "0" ~ 0, . == "1|1" ~ 1, . == "1" ~ 1,  . == "0|1" ~ 1, . == "1|0" ~ 1, . == ".|1" ~ 1, . == "0|."~ 0, . == ".|0" ~ 0, . == "1|." ~ 1 )))
    all_comb[[i]] = comb
}
all_comb = bind_rows(all_comb)
all_comb$LEN = abs(all_comb$ALTLEN - all_comb$REFLEN)

# Annotation of DELETIONs for TEs and Repeats 

cretensis_repeats = makeGRangesFromDataFrame(repeats[grepl("rPodCre2.1",repeats$query),c(1,2,3,6,7)],
                                             seqnames.field = "query", 
                                             start.field = "positioninquery_begin", 
                                             end.field = "positioninquery_end", 
                                             keep.extra.columns = TRUE)

deletion = makeGRangesFromDataFrame(all_comb %>% 
                                       filter(SVTYPE == "DEL") %>% 
                                       dplyr::select(1,2,25) %>% 
                                       mutate(END = as.numeric(POS)+as.numeric(LEN)), 
                                    seqnames.field = "CHROM", 
                                    start.field = "POS", 
                                    end.field = "END", 
                                    keep.extra.columns = T)

hits = findOverlaps(cretensis_repeats, deletion)
query_hits   <- cretensis_repeats[queryHits(hits)]
subject_hits <- deletion[subjectHits(hits)]
overlaps <- pintersect(query_hits, subject_hits)
result <- data.frame(
    query_seqname   = as.character(seqnames(query_hits)),
    query_start     = start(query_hits),
    query_end       = end(query_hits),
    repeats = query_hits$repeat_class,
    subrepeats = query_hits$repeat_subclass, 
    subject_seqname = as.character(seqnames(subject_hits)),
    subject_start   = start(subject_hits),
    subject_end     = end(subject_hits),
    overlap_start   = start(overlaps),
    overlap_end     = end(overlaps),
    overlap_length  = width(overlaps)
) %>% unique()
result$length_of_TE = result$query_end - result$query_start
result$len_deletion = result$subject_end - result$subject_start
result$perc_TE = result$overlap_length*100/result$length_of_TE
result$perc_deletion = result$overlap_length*100/result$len_deletion
result = result[result$perc_deletion > 25 | result$perc_TE > 25,]
deletions = merge(data.frame(deletion)[,c(1:4)], 
                 result, 
                 by.x = c("seqnames", "start", "end"), 
                 by.y = c("subject_seqname", "subject_start", "subject_end"), all.x = TRUE) %>% 
  mutate(overlap_length = if_else(is.na(overlap_length), 0, as.numeric(overlap_length)))
deletions = deletions %>% mutate(Category = 
                                 case_when(repeats %in% c("LTR","DNA","SINE","LINE", "PLE") ~ "Transposable Elements", 
                                           repeats %in% c("Satellite","Simple_repeat","Low_complexity","snRNA","tRNA","rRNA", "Unknown") ~ "Repeats", 
                                           is.na(repeats) ~ "Not TE or Repeat")) 
write_delim(deletions, "../Species_Specific_Masking/transposable_elements_fasta/temp.DEL.filt.txt", delim  = "\t")
# Annotation of INSERTIONs for TEs and Repeats - performed with blast
insertions = NULL
TESINS = list.files("/home/zajac/Species_Specific_Masking/transposable_elements_fasta", pattern = "INS.", full.names = TRUE)[c(-1,-5)]
for (i in TESINS){
  df = fread(i, header = F)
  setDT(df)
  df[, c("CHROM", "POS", "ID", "LEN") := tstrsplit(V1, "zzz", fixed = TRUE)]
  df[, c("seqid", "range") := tstrsplit(V2, ":", fixed = TRUE)]
  df[, c("TE_start", "TE_end") := tstrsplit(range, "-", fixed = TRUE)]
  df[, c("species", "haplotype", "chromosome") := tstrsplit(seqid, "#", fixed = TRUE)] 
  df[, c("reference", "ref_hap", "ref_chr") := tstrsplit(CHROM, "#", fixed = TRUE)]
  df = df[df$ref_chr == df$chromosome,]
  df$TE_LEN = as.numeric(df$TE_end) - as.numeric(df$TE_start)
  df$subject_len = abs(df$V10 - df$V9) 
  df$query_len = abs(df$V8 - df$V7) 
  df$perc_len_ins = (df$subject_len*100)/as.numeric(df$LEN)
  df$perc_len_te = (df$query_len*100)/as.numeric(df$TE_LEN)
  nrow(df)
  df = df[df$V3 > 80,]
  df = df[df$perc_len_ins > 25 | df$perc_len_te > 25,]
  nrow(df)
  species = unique(df$species)
  df = df[,c("V1","V2","LEN", "TE_LEN", "subject_len", "query_len", "perc_len_ins", "perc_len_te", "CHROM", "ref_chr", "POS", "seqid", "TE_start", "TE_end")] 
  
  coln = colnames(all_comb)[grepl(unique(species), colnames(all_comb))][1]
  df = merge(all_comb[all_comb[[coln]] == 1 & all_comb$SVTYPE == "INS",c(1,2,19)], 
             df,
             by.x = c("CHROM", "POS", "ALTLEN"), 
             by.y = c("CHROM", "POS", "LEN"),
             all.x = TRUE)
  sub_repeats = repeats[repeats$query %in% unique(df$seqid),]
  df = merge(df, sub_repeats[,c(1,2,3,6,7)], by.x = c("seqid", "TE_start", "TE_end"), by.y = c("query", "positioninquery_begin", "positioninquery_end"), all.x = TRUE)
  df$species = species
  insertions = rbind(insertions, df)
}
insertions$leninTE = as.numeric(insertions$subject_len)
insertions$lennotinTE = as.numeric(insertions$ALTLEN) - as.numeric(insertions$subject_len)
insertions = unique(insertions)
insertions = insertions %>% mutate(repeat_class = if_else(repeat_class == "SINE?", "SINE", repeat_class)) 
insertions = insertions %>% mutate(Category = 
                                     case_when(repeat_class %in% c("LTR","DNA","SINE","LINE", "PLE", "RC", "Retroposon") ~ "Transposable Elements", 
                                               repeat_class %in% c("Unknown","Satellite","Simple_repeat","Low_complexity","snRNA","tRNA","rRNA") ~ "Repeats", 
                                               is.na(repeat_class) ~ "Not TE or Repeat")) 
write_delim(insertions, "../Species_Specific_Masking/transposable_elements_fasta/temp.INS.filt.txt", delim  = "\t")
