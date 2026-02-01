process GTCHECK_PUREPLEX_EP {
    tag "${chr}"
   
    publishDir "s3://seqwell-projects/jax-20260201-ep-pureplex-concordance/${params.cov}/", pattern: "*concordance.*.txt", mode: "copy"
    
    input:
    tuple val(chr), path(vcf), path(vcf_index)
    path pureplex_samples
    path ep_samples
    path sample_map
    
    output:
    tuple val(chr),
          path("purePlex.${chr}.vcf.gz"),
          path("purePlex.${chr}.vcf.gz.csi"),
          path("EP.${chr}.vcf.gz"),
          path("EP.${chr}.vcf.gz.csi"),
          path("${params.cov}.concordance.${chr}.rep1.txt"),
          path("${params.cov}.concordance.${chr}.rep2.txt"),
          path("${params.cov}.concordance.${chr}.noRep.txt"),
          path("${params.cov}.concordance.${chr}.summary.txt")
    
    script:
    def chr_num = chr.replaceAll('chr', '')
    """
    # Extract purePlex group
    bcftools view -r ${chr_num} -S ${pureplex_samples} ${vcf} \
        -Oz -o purePlex.${chr}.vcf.gz
    bcftools index purePlex.${chr}.vcf.gz
    
    # Extract EP group
    bcftools view -r ${chr_num} -S ${ep_samples} ${vcf} \
        -Oz -o EP.${chr}.vcf.gz
    bcftools index EP.${chr}.vcf.gz
    
    # Create separate mappings for rep1, rep2, and no-rep samples
    grep "rep1" ${sample_map} | awk '{print \$1"\\t"\$2}' > rename_map_rep1.txt
    grep "rep2" ${sample_map} | awk '{print \$1"\\t"\$2}' > rename_map_rep2.txt
    grep -v "rep[12]" ${sample_map} | awk '{print \$1"\\t"\$2}' > rename_map_noRep.txt
    
    # Get sample lists for each group
    grep "rep1" ${sample_map} | awk '{print \$1}' > ep_rep1_samples.txt
    grep "rep2" ${sample_map} | awk '{print \$1}' > ep_rep2_samples.txt
    grep -v "rep[12]" ${sample_map} | awk '{print \$1}' > ep_noRep_samples.txt
    
    # Process rep1 samples
    if [ -s ep_rep1_samples.txt ]; then
        bcftools view -S ep_rep1_samples.txt EP.${chr}.vcf.gz -Oz -o EP.${chr}.rep1.vcf.gz
        bcftools index EP.${chr}.rep1.vcf.gz
        bcftools reheader -s rename_map_rep1.txt EP.${chr}.rep1.vcf.gz -o EP.${chr}.rep1.renamed.vcf.gz
        bcftools index EP.${chr}.rep1.renamed.vcf.gz
        
        echo "=== Concordance: EP rep1 vs PurePlex (${chr}) ===" > ${params.cov}.concordance.${chr}.rep1.txt
        bcftools gtcheck -g purePlex.${chr}.vcf.gz EP.${chr}.rep1.renamed.vcf.gz >> ${params.cov}.concordance.${chr}.rep1.txt 2>&1 || true
        
        rm EP.${chr}.rep1.vcf.gz* EP.${chr}.rep1.renamed.vcf.gz*
    else
        echo "No rep1 samples" > ${params.cov}.concordance.${chr}.rep1.txt
    fi
    
    # Process rep2 samples
    if [ -s ep_rep2_samples.txt ]; then
        bcftools view -S ep_rep2_samples.txt EP.${chr}.vcf.gz -Oz -o EP.${chr}.rep2.vcf.gz
        bcftools index EP.${chr}.rep2.vcf.gz
        bcftools reheader -s rename_map_rep2.txt EP.${chr}.rep2.vcf.gz -o EP.${chr}.rep2.renamed.vcf.gz
        bcftools index EP.${chr}.rep2.renamed.vcf.gz
        
        echo "=== Concordance: EP rep2 vs PurePlex (${chr}) ===" > ${params.cov}.concordance.${chr}.rep2.txt
        bcftools gtcheck -g purePlex.${chr}.vcf.gz EP.${chr}.rep2.renamed.vcf.gz >> ${params.cov}.concordance.${chr}.rep2.txt 2>&1 || true
        
        rm EP.${chr}.rep2.vcf.gz* EP.${chr}.rep2.renamed.vcf.gz*
    else
        echo "No rep2 samples" > ${params.cov}.concordance.${chr}.rep2.txt
    fi
    
    # Process non-replicate samples
    if [ -s ep_noRep_samples.txt ]; then
        bcftools view -S ep_noRep_samples.txt EP.${chr}.vcf.gz -Oz -o EP.${chr}.noRep.vcf.gz
        bcftools index EP.${chr}.noRep.vcf.gz
        bcftools reheader -s rename_map_noRep.txt EP.${chr}.noRep.vcf.gz -o EP.${chr}.noRep.renamed.vcf.gz
        bcftools index EP.${chr}.noRep.renamed.vcf.gz
        
        echo "=== Concordance: EP (no rep) vs PurePlex (${chr}) ===" > ${params.cov}.concordance.${chr}.noRep.txt
        bcftools gtcheck -g purePlex.${chr}.vcf.gz EP.${chr}.noRep.renamed.vcf.gz >> ${params.cov}.concordance.${chr}.noRep.txt 2>&1 || true
        
        rm EP.${chr}.noRep.vcf.gz* EP.${chr}.noRep.renamed.vcf.gz*
    else
        echo "No non-replicate samples" > ${params.cov}.concordance.${chr}.noRep.txt
    fi
    
    # Generate combined summary
    echo "=== Combined Concordance Summary for ${chr} ===" > ${params.cov}.concordance.${chr}.summary.txt
    echo "" >> ${params.cov}.concordance.${chr}.summary.txt
    
    echo "--- Rep1 Results ---" >> ${params.cov}.concordance.${chr}.summary.txt
    if grep -q "^DC" ${params.cov}.concordance.${chr}.rep1.txt; then
        grep "^DC" ${params.cov}.concordance.${chr}.rep1.txt >> ${params.cov}.concordance.${chr}.summary.txt
        awk '/^DC/ {sum+=\$4; count++} END {
            if (count>0) printf "Rep1 Avg Concordance: %.2f%% (n=%d)\\n", 100-sum/count, count
        }' ${params.cov}.concordance.${chr}.rep1.txt >> ${params.cov}.concordance.${chr}.summary.txt
    else
        echo "No rep1 concordance data" >> ${params.cov}.concordance.${chr}.summary.txt
    fi
    echo "" >> ${params.cov}.concordance.${chr}.summary.txt
    
    echo "--- Rep2 Results ---" >> ${params.cov}.concordance.${chr}.summary.txt
    if grep -q "^DC" ${params.cov}.concordance.${chr}.rep2.txt; then
        grep "^DC" ${params.cov}.concordance.${chr}.rep2.txt >> ${params.cov}.concordance.${chr}.summary.txt
        awk '/^DC/ {sum+=\$4; count++} END {
            if (count>0) printf "Rep2 Avg Concordance: %.2f%% (n=%d)\\n", 100-sum/count, count
        }' ${params.cov}.concordance.${chr}.rep2.txt >> ${params.cov}.concordance.${chr}.summary.txt
    else
        echo "No rep2 concordance data" >> ${params.cov}.concordance.${chr}.summary.txt
    fi
    echo "" >> ${params.cov}.concordance.${chr}.summary.txt
    
    echo "--- Non-Replicate Results ---" >> ${params.cov}.concordance.${chr}.summary.txt
    if grep -q "^DC" ${params.cov}.concordance.${chr}.noRep.txt; then
        grep "^DC" ${params.cov}.concordance.${chr}.noRep.txt >> ${params.cov}.concordance.${chr}.summary.txt
        awk '/^DC/ {sum+=\$4; count++} END {
            if (count>0) printf "Non-rep Avg Concordance: %.2f%% (n=%d)\\n", 100-sum/count, count
        }' ${params.cov}.concordance.${chr}.noRep.txt >> ${params.cov}.concordance.${chr}.summary.txt
    else
        echo "No non-replicate concordance data" >> ${params.cov}.concordance.${chr}.summary.txt
    fi
    echo "" >> ${params.cov}.concordance.${chr}.summary.txt
    
    # Overall statistics
    echo "--- Overall Statistics ---" >> ${params.cov}.concordance.${chr}.summary.txt
    cat ${params.cov}.concordance.${chr}.rep1.txt ${params.cov}.concordance.${chr}.rep2.txt ${params.cov}.concordance.${chr}.noRep.txt | \
        awk '/^DC/ {sum+=\$4; count++} END {
            if (count>0) {
                printf "Overall Concordance: %.2f%%\\n", 100-sum/count;
                printf "Total sample pairs: %d\\n", count;
            }
        }' >> ${params.cov}.concordance.${chr}.summary.txt
    
    # Cleanup
    rm -f rename_map_*.txt ep_*_samples.txt
    """
}