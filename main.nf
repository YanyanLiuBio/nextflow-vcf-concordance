nextflow.enable.dsl = 2

include { GTCHECK_PUREPLEX_EP } from './modules/gtcheck_pureplex_ep.nf'

Channel
    .fromPath(params.samplesheet)
    .splitCsv(header: true)
    .map { row ->
        tuple(
            row.chr,
            file(row.vcf),
            file(row.vcf_index)
        )
    }
    .set { chr_vcf_ch }



workflow {

    GTCHECK_PUREPLEX_EP(
        chr_vcf_ch,
        file(params.pureplex_samples),
        file(params.ep_samples),
        file(params.mapping)
    )
}
