#!/bin/bash
#SBATCH -p a100cpu
#SBATCH -N 1 # number of nodes 
#SBATCH -n 1 # number of cores
#SBATCH -t 0-02:00 # time (D-HH:MM)
#SBATCH --mem=20GB
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com

##################### Modules ####################

##################################################

module load BCFtools/1.17-GCC-11.2.0
module load plink/1.90beta-4.4-21-May


bcftools view -R Filtered_64496_mSNP.bed Merged_VCF_100X_probeCP_BCFtools_homo_mSNP.vcf.gz -Oz -o Merged_VCF_100X_probeCP_BCFtools_homo_mSNP_64496_filtered.vcf.gz

# update the ID column in VCF
awk 'BEGIN {OFS="\t"} /^#/ {print; next} { $3 = $1 "_" $2; print }' Merged_VCF_100X_probeCP_BCFtools_homo_mSNP_64496_filtered.vcf > Merged_VCF_100X_probeCP_BCFtools_homo_mSNP_64496_filtered_updated.vcf
zcat Merged_VCF_100X_probeCP_BCFtools_homo_mSNP_64496_filtered.vcf.gz | awk 'BEGIN {OFS="\t"} /^#/ {print; next} { $3 = $1 "_" $2; print }' > Merged_VCF_100X_probeCP_BCFtools_homo_mSNP_64496_filtered_updated.vcf

# Calculate the haplotype blocks
plink --vcf 100X_probe_capture-vs-UOA_Wagyu_1_64496_filtered_wtarget_updated.vcf --blocks no-pheno-req --const-fid --cow --allow-extra-chr
