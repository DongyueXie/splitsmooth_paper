#!/bin/bash
# Download ENCODE alignments (md5-verified against portal metadata) and fixed annotation.
set -e
cd "$(dirname "$0")"
mkdir -p raw annot meta
declare -A MD5=( [ENCFF172KOJ]=3e06664bba8e7476535ce4b14c061d18 [ENCFF265ZSP]=f0b9a02cf5689afa609232f03af4473b
                 [ENCFF652TXG]=580a63d1f6a14211f9c13d601799a7af [ENCFF508LLH]=a908bc7a94e4f6fe4d3dbb0c02578d94 )
for a in "${!MD5[@]}"; do
  f=raw/$a.bam
  if [ ! -f $f ] || [ "$(md5sum $f | cut -d' ' -f1)" != "${MD5[$a]}" ]; then
    curl -sSL --retry 5 -o $f "https://www.encodeproject.org/files/$a/@@download/$a.bam"
  fi
  [ "$(md5sum $f | cut -d' ' -f1)" == "${MD5[$a]}" ] && echo "$a md5 OK" || { echo "$a md5 MISMATCH"; exit 1; }
done
curl -sSL --retry 5 -o annot/ENCFF356LFX.bed.gz "https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz"
curl -sSL --retry 5 -o annot/hg38_gap.txt.gz "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz"
md5sum annot/* raw/*.bam > meta/download_md5.txt
echo done
