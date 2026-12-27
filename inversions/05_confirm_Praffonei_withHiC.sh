#!/bin/bash
#SBATCH --job-name=hic
#SBATCH --ntasks=16
#SBATCH --time=3-00:00:00
#SBATCH --mem=100G
#SBATCH --array=3,9,13
#SBATCH --error=/home/zajac/hic.%J.err
#SBATCH --output=/home/zajac/hic.%J.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=zajac@evolbio.mpg.de
#SBATCH --partition=highmemnew

k=$SLURM_ARRAY_TASK_ID 
cd /home/zajac/Pwaglerianus
hic_r1=/home/zajac/INVERSIONS/raffonei/HiC/SRR22924196_1.fastq.gz
hic_r2=/home/zajac/INVERSIONS/raffonei/HiC/SRR22924196_2.fastq.gz
ref=/groups/mpistaff/Zajac/genomes/ncbi_dataset/data/ALL_corrected_unmasked/rPodCre2.1#1.all.fasta
sam=/home/zajac/INVERSIONS/raffonei/HiC/Pcretensis.PraffoneiHiC.output.sam
out=/home/zajac/INVERSIONS/raffonei/HiC/Pcretensis.PraffoneiHiC
THREADS=16

#Software
bwamem2="/home/zajac/scripts/Software/bwa-mem2-2.2.1_x64-linux/bwa-mem2"
samtools=/data/biosoftware/samtools/samtools-1.23/samtools

#Map and Sort
$bwamem2 index $ref
$bwamem2 mem -5SP $ref $hic_r1 $hic_r2 > $sam

$samtools fixmate -@ $THREADS -mpu $sam - \
   | $samtools view -@ $THREADS -F 0x904 -u - \
   | $samtools sort -@ $THREADS -m4G -T ${out}_sorttmp --write-index -l1 -O bam -o ${out}.sorted.bam -

$samtools markdup -@ $THREADS -T ${out}_mdtmp -f ${out}.markdup.metrics \
  --write-index -O bam ${out}.sorted.bam ${out}.markdup.bam

#Convert to Pretext and create a map
source /data/modules/python/python-miniconda3-2025-02/etc/profile.d/conda.sh
conda activate pretext
$samtools view -h ${out}.markdup.bam | PretextMap -o /home/zajac/INVERSIONS/raffonei/HiC/Pcretensis.PraffoneiHiC.pretext --sortby length --sortorder descend --mapq 10

#Extract candidates
conda activate cooler
chr="rPodCre2.1#1#9"; tag=chr${k}
$samtools view -u -q 30 -F 0xD0C "${out}.markdup.bam" "$chr" \
  | samtools collate -O -u - /home/zajac/INVERSIONS/raffonei/HiC/${tag}_collate_tmp \
  | samtools view - \
  | awk -v OFS='\t' '
      $1==name {                       # second read of the pair
        s1=and(f,16)?"-":"+"; s2=and($2,16)?"-":"+"
        if (c==$3) {                  # keep intra-chromosomal pairs only
          if (p<=$4) print name,c,p,$3,$4,s1,s2
          else       print name,$3,$4,c,p,s2,s1
        }
        name=""; next }
     { name=$1; f=$2; c=$3; p=$4 }    # first read of the pair
   ' \
 | gzip > /home/zajac/INVERSIONS/raffonei/HiC/${tag}.pairs.gz

cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 /home/zajac/INVERSIONS/raffonei/HiC/chrom.sizes:10000 /home/zajac/INVERSIONS/raffonei/HiC/${tag}.pairs.gz /home/zajac/INVERSIONS/raffonei/HiC/${tag}.10kb.cool

cooler zoomify --balance -r 10000,20000,50000,100000  /home/zajac/INVERSIONS/raffonei/HiC/${tag}.10kb.cool -o  /home/zajac/INVERSIONS/raffonei/HiC/${tag}.mcool




