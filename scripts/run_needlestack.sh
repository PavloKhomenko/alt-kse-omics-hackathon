#!/usr/bin/env bash
# Needlestack v2.0.0 per cohort on the panel homopolymers -> results/needlestack/{tumor,blood}.vcf.gz
#
# Usage: bash scripts/run_needlestack.sh            (needs Docker and work/bam/*.bam from align_samples.py)
#
# Build once (native image from the tagged source; its own tests run during the build):
#   git clone --depth 1 --branch v2.0.0 https://github.com/IARCbioinfo/needlestack.git /tmp/needlestack
#   docker build -f /tmp/needlestack/docker/native.Dockerfile -t needlestack:v2.0.0 /tmp/needlestack
#
# -B -Q 0: no BAQ and no base-quality floor. Ion Torrent gives low base qualities to inserted homopolymer bases;
# with the Illumina-tuned defaults the 52% PTEN insertion in VP_4251 is not counted at all.
# Each cohort is one model (never pooled); --shard splits the sites, not the samples, so the fits are unchanged.
set -euo pipefail
cd "$(dirname "$0")/.."
IMAGE=${IMAGE:-needlestack:v2.0.0}
TMP=$(mktemp -d work/needlestack.XXXX)
OUT=results/needlestack
mkdir -p "$OUT"
awk -F'\t' 'NR>1{print $1"\t"$2-2"\t"$3+2}' results/hp_site_qc.tsv > "$TMP/hp.bed"
for g in tumor blood; do
  awk -F'\t' -v g=$g 'NR>1 && $2==g {print "/data/work/bam/"$1".bam"}' results/alignment_qc.tsv | sort > "$TMP/$g.txt"
done
run() {  # cohort shard n
  docker run --rm -v "$PWD":/data:ro -v "$PWD/$TMP":/out "$IMAGE" needlestack call \
    -f /data/BioHackathon_ALT_2026/hg19.fasta -L /out/hp.bed -b /out/$1.txt --use-file-name \
    -B -Q 0 -t 1 --shard $2/$3 --quiet -o /out/$1_$2.vcf.gz
}
for i in 1 2 3 4 5 6; do run tumor $i 6 & done
for i in 1 2 3; do run blood $i 3 & done
wait
for g in tumor blood; do
  n=$([ $g = tumor ] && echo 6 || echo 3)
  files=$(for i in $(seq 1 $n); do echo /out/${g}_$i.vcf.gz; done)
  docker run --rm -v "$PWD/$TMP":/out -v "$PWD/$OUT":/res "$IMAGE" bcftools concat -Oz -o /res/$g.vcf.gz $files
done
rm -rf "$TMP"
