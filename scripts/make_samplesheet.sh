aws s3 ls s3://seqwell/jax/data/202509/quilt_vcfs/0.5_sorted/ \
| awk '$4 ~ /\.vcf\.sorted\.vcf\.gz$/ {
    chr = $4
    sub(/_merged.*/, "", chr)
    vcf = "s3://seqwell/jax/data/202509/quilt_vcfs/0.5_sorted/" $4
    idx = vcf ".csi"
    print chr "," vcf "," idx
}' > sample_sheet.csv
