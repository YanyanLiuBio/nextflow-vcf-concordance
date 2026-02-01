ls *.vcf.gz | parallel '
  bcftools sort {} -Oz -o {.}.sorted.vcf.gz &&
  bcftools index {.}.sorted.vcf.gz
'