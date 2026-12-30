#!/usr/bin/env bash
# Per-run BAM metrics, GSE186288. Usage: bam_metrics.sh <star_run_dir> [...]
# Writes <dir>/bam_metrics.tsv with (all counts in read pairs = unique read names):
#  unique_pp_pairs    unique (MAPQ 255), properly paired (0x2), primary alignments
#  genebody_pairs     of these, pairs with >= 1 mate overlapping a GENCODE v47 gene record (any gene type)
#  spliced_pairs      of unique_pp_pairs, pairs with >= 1 mate having N in CIGAR
#  spliced_mates      unique properly paired primary alignment records with N in CIGAR
#  unique_pp_mates    unique properly paired primary alignment records
set -uo pipefail
BASE="${GSE186288_DIR:-path/to/realign/GSE186288}"   # work folder (meta/, fastq/, star/, qc/)
BED="$BASE/qc/annot/gencode47_gene_body.bed"
for d in "$@"; do
  bam="$d/Aligned.sortedByCoord.out.bam"
  [ -s "$bam" ] || { echo "no BAM in $d" >&2; continue; }
  F="-q 255 -f 0x2 -F 0x904"
  upp_m=$(samtools view -@ 4 -c $F "$bam")
  upp=$(samtools view -@ 4 $F "$bam" | cut -f1 | sort -u -S 4G --parallel=4 | wc -l)
  gb=$(samtools view -@ 4 $F -L "$BED" "$bam" | cut -f1 | sort -u -S 4G --parallel=4 | wc -l)
  samtools view -@ 4 $F "$bam" | awk -F'\t' '$6~/N/{print $1}' > "$d/.spliced_names"
  sp_m=$(wc -l < "$d/.spliced_names")
  sp=$(sort -u -S 2G "$d/.spliced_names" | wc -l)
  rm -f "$d/.spliced_names"
  printf "unique_pp_pairs\tgenebody_pairs\tspliced_pairs\tspliced_mates\tunique_pp_mates\n%s\t%s\t%s\t%s\t%s\n" "$upp" "$gb" "$sp" "$sp_m" "$upp_m" > "$d/bam_metrics.tsv"
  echo "$(basename "$d") $(tail -1 "$d/bam_metrics.tsv")"
done
