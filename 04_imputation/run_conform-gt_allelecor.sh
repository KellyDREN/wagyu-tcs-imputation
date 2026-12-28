#!/bin/bash

#for f in inputs/*vcf; do sed -e '1!b' -e '/##fileformat=VCFv4.2/!d' -i ${f}; done

#bcftools view -R inputs/Target_ref_common_snps.bed inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min5.vcf.gz -Oz -o inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min5_filter.vcf.gz
#bcftools view -R inputs/Target_ref_common_snps.bed inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min10.vcf.gz -Oz -o inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min10_filter.vcf.gz
#bcftools view -R inputs/Target_ref_common_snps.bed inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min20.vcf.gz -Oz -o inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min20_filter.vcf.gz
#bcftools view -R inputs/Target_ref_common_snps.bed inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min30.vcf.gz -Oz -o inputs/Merged_VCF_100X_probeCP_BCFtools_homo_UOA_min30_filter.vcf.gz


for i in {1..29}; do java -jar conform-gt/conform-gt.24May16.cee.jar gt=inputs/100X_min10/Chr${i}_GT_matrix_100X_min10_target.vcf ref=outputs/merge_Counts_4478_ref_full.vcf.gz out=inputs/100X_min10/Chr${i}_GT_matrix_100X_min10_target_allelecor chrom=${i}; done
for i in {X,Y}; do java -jar conform-gt/conform-gt.24May16.cee.jar gt=inputs/100X_min10/Chr${i}_GT_matrix_100X_min10_target.vcf ref=outputs/merge_Counts_4478_ref_full.vcf.gz out=inputs/100X_min10/Chr${i}_GT_matrix_100X_min10_target_allelecor chrom=${i}; done

for i in {1..29}; do java -jar conform-gt/conform-gt.24May16.cee.jar gt=inputs/100X_min50/Chr${i}_GT_matrix_100X_min50_target.vcf ref=outputs/merge_Counts_4478_ref_full.vcf.gz out=inputs/100X_min50/Chr${i}_GT_matrix_100X_min50_target_allelecor chrom=${i}; done
for i in {X,Y}; do java -jar conform-gt/conform-gt.24May16.cee.jar gt=inputs/100X_min50/Chr${i}_GT_matrix_100X_min50_target.vcf ref=outputs/merge_Counts_4478_ref_full.vcf.gz out=inputs/100X_min50/Chr${i}_GT_matrix_100X_min50_target_allelecor chrom=${i}; done

for i in {1..29}; do java -jar conform-gt/conform-gt.24May16.cee.jar gt=inputs/100X_original/Chr${i}_GT_matrix_100X_original_target.vcf ref=outputs/merge_Counts_4478_ref_full.vcf.gz out=inputs/100X_original/Chr${i}_GT_matrix_100X_original_target_allelecor chrom=${i}; done
for i in {X,Y}; do java -jar conform-gt/conform-gt.24May16.cee.jar gt=inputs/100X_original/Chr${i}_GT_matrix_100X_original_target.vcf ref=outputs/merge_Counts_4478_ref_full.vcf.gz out=inputs/100X_original/Chr${i}_GT_matrix_100X_original_target_allelecor chrom=${i}; done


for i in {1..29}; do bcftools index inputs/100X_min20/Chr${i}_GT_matrix_100X_min20_target_allelecor.vcf.gz ; done
for i in {X,Y}; do bcftools index inputs/100X_min20/Chr${i}_GT_matrix_100X_min20_target_allelecor.vcf.gz ; done


bcftools concat -Oz inputs/100X_min20/*GT_matrix_100X_min20_target_allelecor.vcf.gz -o inputs/100X_min20/Merged_GT_matrix_100X_min20_target_allelecor.vcf.gz
