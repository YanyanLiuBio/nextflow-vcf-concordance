#!/usr/bin/env python3

import sys
import os
import gzip

def parse_vcf_for_samples(vcf_file, samples, info_score_threshold=0.95):
    """
    Parse VCF file and extract SNP-only positions where each sample has a variant
    with INFO_SCORE > threshold.
    Returns a dictionary with sample names as keys and sets of positions as values.
    """

    sample_positions = {sample: set() for sample in samples}
    sample_indices = {}

    # Statistics tracking
    total_variants = 0
    filtered_by_info_score = 0
    passed_variants = 0
    filtered_non_snp = 0

    # Open file (gzipped or plain)
    if vcf_file.endswith('.gz'):
        f = gzip.open(vcf_file, 'rt')
    else:
        f = open(vcf_file, 'r')

    try:
        for line in f:
            if line.startswith('##'):
                continue

            if line.startswith('#CHROM'):
                fields = line.strip().split('\t')
                for sample in samples:
                    if sample in fields:
                        sample_indices[sample] = fields.index(sample)
                    else:
                        print(f"Error: Sample {sample} not found in VCF header!")
                        sys.exit(1)
                continue

            fields = line.strip().split('\t')

            chrom = fields[0]
            pos = fields[1]
            ref = fields[3]
            alt = fields[4]
            info_field = fields[7]

            total_variants += 1

            # --- SNP-only filter (biallelic) ---
            if len(ref) != 1:
                filtered_non_snp += 1
                continue

            if ',' in alt or len(alt) != 1:
                filtered_non_snp += 1
                continue

            # --- Extract INFO_SCORE ---
            info_score = None
            for part in info_field.split(';'):
                if part.startswith('INFO_SCORE='):
                    try:
                        info_score = float(part.split('=')[1])
                    except ValueError:
                        pass
                    break

            if info_score is None or info_score <= info_score_threshold:
                filtered_by_info_score += 1
                continue

            passed_variants += 1

            # --- Check each sample genotype ---
            for sample in samples:
                sample_idx = sample_indices[sample]
                genotype_info = fields[sample_idx]
                gt = genotype_info.split(':')[0]

                if gt not in ['0/0', './.', '0|0', '.|.', '.']:
                    position_key = f"{chrom}:{pos}"
                    sample_positions[sample].add(position_key)

    finally:
        f.close()

    # --- Print statistics ---
    print("\n=== Filtering Statistics ===")
    print(f"Total variants in VCF: {total_variants}")
    print(f"Filtered non-SNP or multiallelic sites: {filtered_non_snp}")
    print(f"Filtered by INFO_SCORE <= {info_score_threshold}: {filtered_by_info_score}")
    print(f"Passed SNP + INFO_SCORE filter: {passed_variants}")

    return sample_positions


def create_venn_diagram(sample_positions, output_file, info_score_threshold):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib_venn import venn3_unweighted
    except ImportError:
        print("Error: matplotlib and matplotlib-venn are required")
        sys.exit(1)

    samples = list(sample_positions.keys())
    if len(samples) != 3:
        print("Error: Exactly 3 samples are required")
        sys.exit(1)

    set1, set2, set3 = (sample_positions[s] for s in samples)

    plt.figure(figsize=(12, 8))
    venn3_unweighted([set1, set2, set3],
                     set_labels=(samples[0], samples[1], samples[2]))

    plt.title(
        f'Variant Position Overlap (SNPs only, INFO_SCORE > {info_score_threshold})\n(Unweighted Venn Diagram)',
        fontsize=16,
        fontweight='bold'
    )

    plt.savefig(output_file, dpi=300, bbox_inches='tight')
    plt.close()

    print("\n=== Variant Position Statistics ===")
    for sample, positions in sample_positions.items():
        print(f"{sample}: {len(positions)} SNP positions")

    print(f"\nShared by all three: {len(set1 & set2 & set3)}")

    # Save detailed outputs
    for sample, positions in sample_positions.items():
        fname = f"{sample}_positions_info{info_score_threshold}.txt"
        with open(fname, 'w') as f:
            for pos in sorted(positions):
                f.write(f"{pos}\n")

    with open(f"shared_all_three_info{info_score_threshold}.txt", 'w') as f:
        for pos in sorted(set1 & set2 & set3):
            f.write(f"{pos}\n")


def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <vcf.gz> [INFO_SCORE]")
        sys.exit(1)

    vcf_file = sys.argv[1]
    info_score_threshold = float(sys.argv[2]) if len(sys.argv) > 2 else 0.95

    samples = [
        'GT25-02327-EP-rep1',
        'GT25-02327-EP-rep2',
        'A332023'
    ]

    print(f"VCF: {vcf_file}")
    print(f"Samples: {samples}")
    print(f"INFO_SCORE > {info_score_threshold}")

    sample_positions = parse_vcf_for_samples(
        vcf_file,
        samples,
        info_score_threshold
    )

    create_venn_diagram(
        sample_positions,
        f'variant_venn_diagram_unweighted_info{info_score_threshold}.png',
        info_score_threshold
    )

    print("\nDone.")


if __name__ == '__main__':
    main()
