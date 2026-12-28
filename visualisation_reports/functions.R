library(pafr)
library(dplyr)
library(tidyverse)

dotplot_name_df <- function(seq_map, genome_len) {
  data.frame(seq_name = names(seq_map),
             centre = seq_map + diff(c(seq_map, genome_len) / 2))
}

Mb_lab <- function(x) paste(x / 1e6, "Mb")

order_seqs <- function(ali, by, ordering = list()) {
  chrom_lens <- chrom_sizes(ali)
  qsum <- sum(chrom_lens[["qlens"]][, 2])
  tsum <- sum(chrom_lens[["tlens"]][, 2])
  if (by == "size") {
    q_idx <- order(chrom_lens[["qlens"]][, 2], decreasing = TRUE)
    t_idx <- order(chrom_lens[["tlens"]][, 2], decreasing = TRUE)
    qmap  <- structure(.Names = chrom_lens[["qlens"]][q_idx, 1],
                       c(0, head(cumsum(chrom_lens[["qlens"]][q_idx, 2]), -1)))
    tmap  <- structure(.Names = chrom_lens[["tlens"]][t_idx, 1],
                       c(0, head(cumsum(chrom_lens[["tlens"]][t_idx, 2]), -1)))
  } else if (by == "qstart") {
    #TODO
    #qidx/map id duplicated from above. DRY out depending on how we
    #implement other options
    q_idx <- order(chrom_lens[["qlens"]][, 2], decreasing = TRUE)
    qmap  <- structure(.Names = chrom_lens[["qlens"]][q_idx, 1],
                       c(0, head(cumsum(chrom_lens[["qlens"]][q_idx, 2]), -1)))
    longest_by_target <- slice_max(group_by(ali, .data[["tname"]]), .data[["alen"]])
    t_idx <- order(qmap[longest_by_target$qname] + longest_by_target$qstart)
    tmap <- sort(structure(.Names = longest_by_target$tname[t_idx],
                           c(0, head(cumsum(longest_by_target$tlen[t_idx]), -1))))        
  } else if (by == "provided") {
    if (length(ordering) != 2) {
      stop("To use 'provided' sequence ordering argument 'ordering' must by a list with two character vectors")
    }
    qord <- ordering[[1]]
    tord <- ordering[[2]]
    q_idx <- match(qord, chrom_lens[["qlens"]][["qname"]])
    if (any(is.na(q_idx))) {
      msg <- paste("Sequence(s) provided for ordering are not present in alignment:\n", qord[is.na(q_idx)], "\n")
      stop(msg)
    }
    t_idx <- match(tord, chrom_lens[["tlens"]][["tname"]])
    if (any(is.na(t_idx))) {
      msg <- paste("Sequence(s) provided for ordering are not present in alignment:\n", tord[is.na(t_idx)], "\n")
      stop(msg)
    }
    qmap <- structure(.Names = chrom_lens[["qlens"]][q_idx, 1],
                      c(0, head(cumsum(chrom_lens[["qlens"]][q_idx, 2]), -1)))
    tmap <- structure(.Names = chrom_lens[["tlens"]][t_idx, 1],
                      c(0, head(cumsum(chrom_lens[["tlens"]][t_idx, 2]), -1)))
  }
  list(qmap = qmap, qsum = qsum, tmap = tmap, tsum = tsum)
}

add_pos_in_concatentaed_genome <- function(ali, maps) {
  ali$concat_qstart <- ali$qstart + maps[["qmap"]][ali$qname]
  ali$concat_qend <- ali$qend + maps[["qmap"]][ali$qname]
  ali$concat_tstart <- ali$tstart + maps[["tmap"]][ali$tname]
  ali$concat_tend <- ali$tend + maps[["tmap"]][ali$tname]
  ali
}

## PCA related functions
find_NAs <- function(x){
  NAs_TF <- is.na(x)
  i_NA <- which(NAs_TF == TRUE)
  N_NA <- length(i_NA)
  
  cat("Results:",N_NA, "NAs present\n.")
  return(i_NA)
}


invar_omit <- function(x){
  cat("Dataframe of dim",dim(x), "processed...\n")
  sds <- apply(x, 2, sd, na.rm = TRUE)
  i_var0 <- which(sds == 0)
  
  
  cat(length(i_var0),"columns removed\n")
  
  if(length(i_var0) > 0){
    x <- x[, -i_var0]
  }
  
  ## add return()  with x in it
  return(x)                      
}

PCA_variation <- function(pca_summary, PCs = 2){
  var_explained <- pca_summary$importance[2,1:PCs]*100
  var_explained <- round(var_explained,1)
  return(var_explained)
}


reverse_chromosomes <- function(df, chrs_to_reverse,
                                species = "species", chrom_col = "chromosome",
                                start_col = "start", end_col = "end",
                                length_col = "End") {
  df <- as.data.frame(df)
  flip <- as.character(df[[chrom_col]]) %in% as.character(chrs_to_reverse)
  L <- df[[length_col]]
  if (any(flip & is.na(L))) warning(sum(flip & is.na(L)), " rows to flip have NA chromosome length")
  
  s <- df[[start_col]]; e <- df[[end_col]]
  df[[start_col]] <- ifelse(flip, L - e + 1, s)
  df[[end_col]]   <- ifelse(flip, L - s + 1, e)
  
  df <- df[order(df[[species]], df[[chrom_col]], df[[start_col]]), , drop = FALSE]
  rownames(df) <- NULL
  tibble::as_tibble(df)
}