#!/bin/bash



for f in */*vcf; do sed -e '1!b' -e '/##fileformat=VCFv4.2/!d' -i ${f}; done
bcftools concat -Oz */Chr*_4478_ref.vcf -o ref_4478/merge_Counts_4478_ref.vcf.gz
bcftools concat -Oz */Chr*_2500_ref.vcf -o ref_2500/merge_Counts_2500_ref.vcf.gz
bcftools concat -Oz */Chr*_1000_ref.vcf -o ref_1000/merge_Counts_1000_ref.vcf.gz
bcftools concat -Oz */Chr*_500_ref.vcf -o ref_500/merge_Counts_500_ref.vcf.gz

# when no pedegree information
java -jar /path/to/Beagle_5.1/beagle.18May20.d20.jar gt=inputs/100X_min100/Merged_GT_matrix_100X_min100_target_allelecor.vcf.gz ref=outputs/merge_Counts_2500_ref_full.vcf.gz out=outputs/Imputed_merged_GT_matrix_100X_min100_target_allelecor_2500_ref
java -jar /path/to/Beagle_5.1/beagle.18May20.d20.jar gt=inputs/100X_min100/Merged_GT_matrix_100X_min100_target_allelecor.vcf.gz ref=outputs/merge_Counts_1000_ref_full.vcf.gz out=outputs/Imputed_merged_GT_matrix_100X_min100_target_allelecor_1000_ref
java -jar /path/to/Beagle_5.1/beagle.18May20.d20.jar gt=inputs/100X_min100/Merged_GT_matrix_100X_min100_target_allelecor.vcf.gz ref=outputs/merge_Counts_500_ref_full.vcf.gz out=outputs/Imputed_merged_GT_matrix_100X_min100_target_allelecor_500_ref
java -jar /path/to/Beagle_5.1/beagle.18May20.d20.jar gt=inputs/100X_min100/Merged_GT_matrix_100X_min100_target_allelecor.vcf.gz ref=outputs/merge_Counts_4478_ref_full.vcf.gz out=outputs/Imputed_merged_GT_matrix_100X_min100_target_allelecor_4478_ref
