# wagyu-tcs-imputation

Scripts for: Ren Y, Low WY, McEwin RA, Chen T, Pitchford W, Khatkar MS. **Leveraging Imputation and Low-Coverage Target Capture Sequencing for Cost-Efficient Genotyping in Cattle.** *Scientific Report*, 2026. DOI: https://doi.org/10.21203/rs.3.rs-11045331/v1

Workflow: depth masking, allele harmonisation (conform-gt) and Beagle 5.1 imputation of low-coverage target capture sequencing (TCS) data, using an array-genotyped reference panel. Imputed genotypes are evaluated against Versa50K array genotypes and low-pass sequencing data, and multiple-SNP loci (mSNPs) are identified.

## Data
- TCS and low-pass reads: NCBI SRA, BioProject [PRJNA1570213] (sample names Wagyu_1–56 are anonymised)
- Versa50K reference panel: owned by 3D Genetics; available on reasonable request
- Reference genome: UOA_Wagyu_1 (GCA_040286185.1) + ARS-UCD2.0 Y chromosome

## Software
Trim Galore 0.4.2, BWA 0.7.17, samtools, BCFtools 1.9, CrossMap 0.7.0, conform-gt, Beagle 5.1, PLINK 1.9, DeepVariant 1.6.1, R 4.5.3

## Scripts (run in order)
| Folder | Contents |
|---|---|
| `01_reference` | Lift target positions to UOA_Wagyu_1 |
| `02_tcs_processing` | Trim, align, down-sample, call genotypes, depth masking |
| `03_reference_panel` | Build panels (500–4,478 animals) and phase with Beagle (available on reasonable request)|
| `04_imputation` | conform-gt and Beagle imputation |
| `05_evaluation` | Concordance and R² (by sample, SNP, MAF, chromosome, sex) |
| `06_relatedness` | F_ROH and genomic relationships |
| `07_lowpass_validation` | Low-pass calling and comparison |
| `08_msnp` | mSNP discovery, haplotypes and LD |

The scripts were run on a Linux high-performance computing (HPC) cluster. Before running them on another system, set the data paths

## Citation and licence
Please cite the paper above. Released under the MIT License.
