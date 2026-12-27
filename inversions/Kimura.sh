#Get inversions breakpoint coordinates
mkdir -p breakpoints
awk 'BEGIN{OFS="\t"} {
  print $1, $2, $2+1, $4"_L";
  print $1, $3, $3+1, $4"_R"
}' rPodRaf1_inversions.bed | sort -k1,1 -k2,2n > breakpoints/rPodRaf1_bp.bed

#Create windows around each breakpoint
mkdir -p remask

bedtools slop \
-i breakpoints/rPodRaf1_bp.bed \
-g rPodRaf1.fasta.fai \
-b 270000 \
> remask/rPodRaf1_bp_windows_raw.bed
sort -k1,1 -k2,2n remask/rPodRaf1_bp_windows_raw.bed > remask/rPodRaf1_bp_windows_sorted.bed
bedtools merge -i remask/rPodRaf1_bp_windows_sorted.bed \
> remask/rPodRaf1_bp_windows_merged.bed

#Extract DNA sequences for those windows
bedtools getfasta \
-fi rPodRaf1.fasta \
-bed remask/rPodRaf1_bp_windows_merged.bed \
-fo remask/rPodRaf1_bp_windows.fa

#Run RepeatMasker
mkdir -p remask/rmasker_bp_out

singularity exec --bind /groups/mpistaff/Zajac/genomes/ncbi_dataset/data/ --cleanenv /home/zajac/scripts/Software/dfam-tetools-latest.sif RepeatMasker -pa 8 -a -no_is \
-lib RepeatModeler/rPodRaf1.fasta.db-families.fa \
-dir remask/rmasker_bp_out \
remask/rPodRaf1_bp_windows.fa

#Parse aling files
mkdir -p TE_bed

awk '
BEGIN { OFS="\t" }
/^[0-9]+ [0-9]+\.[0-9]+ [0-9]+\.[0-9]+ [0-9]+\.[0-9]+ / {
    n = split($0, f, " ")
    query_name = f[5]
    q_start = f[6]
    q_end = f[7]

    if (f[9] == "C") {
        strand = "-"
        repeat_full = f[10]
    } else {
        strand = "+"
        repeat_full = f[9]
    }
    have_header = 1
    next
}
/Kimura \(with divCpGMod\)/ {
    if (have_header) {
        kimura = $NF
        split(query_name, a, ":")
        chrom = a[1]
        split(a[2], b, "-")
        win_start = b[1]
        bed_start = win_start + q_start - 1
        bed_end   = win_start + q_end
        print chrom, bed_start, bed_end, repeat_full, kimura, strand
        have_header = 0
    }
}
' remask/rmasker_bp_out/rPodRaf1_bp_windows.fa.align > TE_bed/rPodRaf1_TE_kimura.bed
sort -k1,1 -k2,2n TE_bed/rPodRaf1_TE_kimura.bed > TE_bed/rPodRaf1_TE_kimura.sorted.bed

#Filter out non-TE classes and clean up Unknown
awk -F'\t' '$4 !~ /Simple_repeat|Low_complexity|Satellite|rRNA|tRNA|snRNA|srpRNA|scRNA/' \
TE_bed/rPodRaf1_TE_kimura.sorted.bed > TE_bed/rPodRaf1_TE_kimura_filtered.bed
awk -F'\t' 'BEGIN{OFS="\t"}
{
  split($4, a, "#")
  te_name = a[1]
  te_class = a[2]
  sub(/^Unknown\/.*/, "Unknown", te_class)
  print $1,$2,$3, te_name"#"te_class, $5,$6
}' TE_bed/rPodRaf1_TE_kimura_filtered.bed > TE_bed/rPodRaf1_TE_kimura_clean.bed
  
  
#Calculate distance from each TE to nearest breakpoint
mkdir -p distances
  
sort -k1,1 -k2,2n TE_bed/rPodRaf1_TE_kimura_clean.bed > TE_bed/rPodRaf1_TE_kimura_clean.sorted.bed
sort -k1,1 -k2,2n breakpoints/rPodRaf1_bp.bed > breakpoints/rPodRaf1_bp.sorted.bed
  
bedtools closest \
-a TE_bed/rPodRaf1_TE_kimura_clean.sorted.bed \
-b breakpoints/rPodRaf1_bp.sorted.bed \
-d \
> distances/rPodRaf1_TE_kimura_distances.tsv
awk 'BEGIN{OFS="\t"}
{
  d = $11
  if (d <= 1000) bin="0-1kb"
  else if (d <= 5000) bin="1-5kb"
  else if (d <= 10000) bin="5-10kb"
  else if (d <= 25000) bin="10-25kb"
  else if (d <= 50000) bin="25-50kb"
  else if (d <= 100000) bin="50-100kb"
  else bin="100-270kb"
  print $0, bin
}' distances/rPodRaf1_TE_kimura_distances.tsv > distances/rPodRaf1_TE_kimura_distances_binned.tsv


#Now build control windows, extract from fasta
bedtools slop \
-i breakpoints/rPodRaf1_bp.bed \
-g rPodRaf1.fasta.fai \
-b 1000000 \
| sort -k1,1 -k2,2n \
| bedtools merge -i - \
> remask/rPodRaf1_exclusion_1Mb.bed

bedtools shuffle \
-i remask/rPodRaf1_bp_windows_merged.bed \
-g rPodRaf1.fasta.fai \
-excl remask/rPodRaf1_exclusion_1Mb.bed \
-noOverlapping -chrom \
-seed 42 \
| sort -k1,1 -k2,2n \
| bedtools merge -i - \
> remask/rPodRaf1_background_windows_merged.bed

bedtools getfasta \
-fi rPodRaf1.fasta \
-bed remask/rPodRaf1_background_windows_merged.bed \
-fo remask/rPodRaf1_background_windows.fa

#Run RepeatMasker
mkdir -p remask/rmasker_background_out

singularity exec --bind /groups/mpistaff/Zajac/genomes/ncbi_dataset/data/ --cleanenv /home/zajac/scripts/Software/dfam-tetools-latest.sif RepeatMasker -pa 8 -a -no_is \
-lib RepeatModeler/rPodRaf1.fasta.db-families.fa \
-dir remask/rmasker_background_out \
remask/rPodRaf1_background_windows.fa

#Parse .aling files
awk '
BEGIN { OFS="\t" }
/^[0-9]+ [0-9]+\.[0-9]+ [0-9]+\.[0-9]+ [0-9]+\.[0-9]+ / {
    n = split($0, f, " ")
    query_name = f[5]
    q_start = f[6]
    q_end = f[7]

    if (f[9] == "C") {
        strand = "-"
        repeat_full = f[10]
    } else {
        strand = "+"
        repeat_full = f[9]
    }
    have_header = 1
    next
}
/Kimura \(with divCpGMod\)/ {
    if (have_header) {
        kimura = $NF
        split(query_name, a, ":")
        chrom = a[1]
        split(a[2], b, "-")
        win_start = b[1]
        bed_start = win_start + q_start - 1
        bed_end   = win_start + q_end
        print chrom, bed_start, bed_end, repeat_full, kimura, strand
        have_header = 0
    }
}
' remask/rmasker_background_out/rPodRaf1_background_windows.fa.align > TE_bed/rPodRaf1_background_TE_kimura.bed

#Filter
awk -F'\t' '$4 !~ /Simple_repeat|Low_complexity|Satellite|rRNA|tRNA|snRNA|srpRNA|scRNA/' \
TE_bed/rPodRaf1_background_TE_kimura.bed > TE_bed/rPodRaf1_background_TE_kimura_filtered.bed
awk -F'\t' 'BEGIN{OFS="\t"}
{
  split($4, a, "#")
  te_name = a[1]
  te_class = a[2]
  sub(/^Unknown\/.*/, "Unknown", te_class)
  print $1,$2,$3, te_name"#"te_class, $5,$6
}' TE_bed/rPodRaf1_background_TE_kimura_filtered.bed > TE_bed/rPodRaf1_background_TE_kimura_clean.bed
  
#Combine both above datasets
awk 'BEGIN{OFS="\t"} {print $0, "Breakpoint"}' TE_bed/rPodRaf1_TE_kimura_clean.bed > TE_bed/rPodRaf1_bp_tagged.bed
awk 'BEGIN{OFS="\t"} {print $0, "Background"}' TE_bed/rPodRaf1_background_TE_kimura_clean.bed > TE_bed/rPodRaf1_background_tagged.bed

cat TE_bed/rPodRaf1_bp_tagged.bed TE_bed/rPodRaf1_background_tagged.bed > TE_bed/rPodRaf1_combined_kimura.bed

