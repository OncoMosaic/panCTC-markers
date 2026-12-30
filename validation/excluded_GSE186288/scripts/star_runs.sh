#!/usr/bin/env bash
# STAR per run (pilot settings, GeneCounts); STAR_SUB=subfolder of star/ (default pilot), GSE186288. Usage: star_pilot.sh SRR [SRR ...]
set -uo pipefail
BASE="${GSE186288_DIR:-path/to/realign/GSE186288}"   # work folder (meta/, fastq/, star/, qc/)
GENOME="${STAR_INDEX:-path/to/GRCh38_GencodeV47}"     # STAR index, GRCh38 primary assembly + GENCODE v47 basic
NP=$(nproc); THREADS=$(( NP/2 < 16 ? NP/2 : 16 ))
for r in "$@"; do
  out="$BASE/star/${STAR_SUB:-pilot}/$r"; mkdir -p "$out"
  log="$out/$r.pilot.log"
  if [ -s "$out/Log.final.out" ] && [ -s "$out/Aligned.sortedByCoord.out.bam.bai" ]; then echo "$r done, skipped"; continue; fi
  {
    echo "== $r start $(date -Is) threads=$THREADS STAR $(STAR --version)"
    t0=$(date +%s)
    STAR --runThreadN "$THREADS" --genomeDir "$GENOME" --genomeLoad NoSharedMemory \
      --readFilesIn "$BASE/fastq/${r}_1.fastq.gz" "$BASE/fastq/${r}_2.fastq.gz" \
      --readFilesCommand zcat \
      --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts \
      --outSAMstrandField intronMotif --outFilterType BySJout \
      --outSAMattributes NH HI AS nM \
      --outFileNamePrefix "$out/" || { echo "ERROR: STAR failed"; exit 1; }
    t1=$(date +%s)
    samtools index -@ 4 "$out/Aligned.sortedByCoord.out.bam"
    samtools idxstats "$out/Aligned.sortedByCoord.out.bam" > "$out/idxstats.txt"
    # unique primary alignments per chromosome (MAPQ 255 = unique in STAR)
    samtools view -@ 4 -F 0x904 -q 255 "$out/Aligned.sortedByCoord.out.bam" | cut -f3 | sort | uniq -c > "$out/unique_primary_per_chr.txt"
    rm -rf "$out/_STARtmp"
    echo "== $r done $(date -Is) star_s=$((t1-t0)) total_s=$(( $(date +%s)-t0 ))"
  } >"$log" 2>&1
  tail -1 "$log"
done
