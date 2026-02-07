#!/usr/bin/env bash
set -euo pipefail

VCF="chr1_merged.vcf.sorted.vcf.gz"
EP="GT25-02327-EP-rep1"
PUREPLEX="A332023"

INFO_TAG="INFO_SCORE"
INFO_MIN=0.8
OUT="${EP}_vs_${PUREPLEX}_INFO${INFO_MIN}"

# Step 1: subset the two samples
bcftools view -s ${EP},${PUREPLEX} -Oz -o ${OUT}.pair.vcf.gz ${VCF}
bcftools index ${OUT}.pair.vcf.gz

# Step 2: extract INFO_SCORE + GTs
bcftools query -f "%CHROM\t%POS\t%REF\t%ALT\t%INFO/${INFO_TAG}[\t%GT]\n" \
  ${OUT}.pair.vcf.gz > ${OUT}.info.gt.tsv

# Step 3: INFO-aware comparison
awk -v min_info=${INFO_MIN} '
BEGIN { shared=0; concordant=0; ep_uniq=0; pureplex_uniq=0 }
{
  info=$5
  ep=$6
  pp=$7

  # Treat low-info as missing
  if (info=="." || info < min_info) { ep="./."; pp="./." }

  ep_var = (ep!="0/0" && ep!="./.")
  pp_var = (pp!="0/0" && pp!="./.")

  if (ep_var && pp_var) {
    shared++
    if (ep==pp) concordant++
  }
  else if (ep_var && !pp_var) ep_uniq++
  else if (pp_var && !ep_var) pureplex_uniq++
}
END {
  print "metric,count"
  print "shared," shared
  print "concordance_in_shared," concordant
  print "ep_uniq," ep_uniq
  print "pureplex_uniq," pureplex_uniq
}' ${OUT}.info.gt.tsv > ${OUT}_venn.csv

echo "✅ INFO-filtered concordance report written to ${OUT}_venn.csv"
