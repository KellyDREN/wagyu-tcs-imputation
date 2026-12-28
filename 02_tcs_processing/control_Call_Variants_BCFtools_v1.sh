#!/bin/bash
#SBATCH -p batch                                       # partition (this is the queue your job will be added to)
#SBATCH -N 1                                             # number of nodes
#SBATCH -n 8                                            # number of cores ##### Set it #####
#SBATCH --time=24:00:00                                  # time allocation ##### Set it #####
#SBATCH --mem=100GB 									    # memory ##### Set it #####
#SBATCH --array=1-8 ##### Set it #####
#SBATCH --ntasks-per-core=1
#SBATCH --gres=tmpfs:50G
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com ##### Set it #####

echo "#############################"
date
TZ=UTC0 printf '%(%H:%M:%S)T\n\n' $SECONDS

echo -e "\ncontrol_Call_Variants_BCFtool.sh"
echo -e "Slurm array task ID: ${SLURM_ARRAY_TASK_ID}\n"

# Modules
echo "#############################"
module use /apps/modules/all
MODULES=( BCFtools/1.9-foss-2016b SAMtools/1.10-foss-2016b )
for MODULE in ${MODULES[@]}; do
	module load $MODULE
	RESULT=$?
	if [ ${RESULT} -ne 0 ]; then
		echo -e "Could not load $MODULE\n" 
		echo ${RESULT}
		exit ${RESULT}
	else
		echo -e "Loading module $MODULE"
	fi
done

echo -e "\n"

## Variables ##
MEMORY=$(grep MemAvailable /proc/meminfo | awk -F ' ' '{print $2}') ##### auto detect available memory and set it into 
THREADS=${SLURM_NPROCS}

REF='/path/to/UOA_Wagyu_1.withY/UOA_Wagyu_1.withY.fa'
#REF='/path/to/bosTau6_w_wagyuY/bosTau6_w_wagyuY.fa'
#REF='/path/to/Bos_taurus_UMD_3.1.1_withY/Bos_taurus_UMD_3.1.1_withY.fa' ##### Ref #####
#REF='/path/to/Bos_taurus_UMD_3.1.1/Bos_taurus_UMD_3.1.1.fa' ##### Ref #####
REF_NAME=(`basename $REF`)
REF_NAME=${REF_NAME%.fa*}

SAMPLES=(`cat SAMPLES_list_v1.txt`)
NR_SAMPLES=${#SAMPLES[@]}

BED='./Merged_all_target_regions_Bovine_75505_snps_07102024_with_Y_UOA.bed'
## Job ID ##
## below for loop is to match i with SLURM_ARRAY_TASK_ID
## when matched, use the i to get the right sample in array
FOUND=0
for (( i=0; i<${NR_SAMPLES}; i++ )); do
 	if [ $((i + 1)) -eq ${SLURM_ARRAY_TASK_ID} ]; then
		FOUND=1
		break
	fi
done

if [ $FOUND -eq 1 ]; then
  
  SAMPLE=${SAMPLES[$i]}
  echo ${i}
  echo ${SAMPLE}

  RGPL='COMPLETE'
  FILE_PREFIX=${SAMPLE}'-vs-'${REF_NAME}

  DIR_IN=$PWD'/Aligned'/${REF_NAME}/${FILE_PREFIX}
  DIR_OUT=$PWD'/Call_variants_BCF1.9'/${REF_NAME}/${SAMPLE}
  BAM_IN=${FILE_PREFIX}'.bam'
  VCF_OUT=${SAMPLE}'_flt.vcf.gz'

  ## DIR_OUT ##
  mkdir -p ${DIR_OUT}
  RESULT=$?
  if [ $RESULT -ne 0 ]; then
    echo -e "Could not create/access output dir ${DIR_OUT}\n"
    echo $RESULT
    exit $RESULT
  fi
  
  ## Execute ##
  echo -e "Call variants for ${BAM_IN}"
  date
  TZ=UTC0 printf '%(%H:%M:%S)T\n\n' $SECONDS
  
  echo -e "samtools mpileup -uf ${REF} -l ${BED} ${BAM_IN} bcftools call -m -Ov --threads ${THREADS} --output-type z -o bcftools filter --threads ${THREADS} --output-type z -s LowQual -e '%QUAL<20 || DP>100' > ${DIR_OUT}/${VCF_OUT}"

  #bcftools mpileup --threads ${THREADS} --output-type z --min-MQ 10 --min-BQ 10 -f ${REF} ${DIR_IN}/${BAM_IN} | \
  #bcftools call --threads ${THREADS} --output-type z -mv | \
  #bcftools filter --threads ${THREADS} --output-type z -s LowQual -e '%QUAL<20 || DP<100' > ${DIR_OUT}/${VCF_OUT}

  samtools mpileup -uf ${REF} -l ${BED} ${DIR_IN}/${BAM_IN} | \
  bcftools call -m --threads ${THREADS} --output-type z | \
  bcftools filter --threads ${THREADS} --output-type z -s LowQual -e '%QUAL<20 || DP<100' > ${DIR_OUT}/${VCF_OUT}

  RESULT=$?
  if [ $RESULT -ne 0 ]; then
    echo -e "\nCannot run bcftools call for ${BAM_IN}\n"
    echo $RESULT
    exit $RESULT
  fi    
  
  echo -e "\nCompleted\n"
  
  date
  TZ=UTC0 printf '%(%H:%M:%S)T\n\n' $SECONDS
  
  exit 0
  
else

  echo -e "No entry for index ${SLURM_ARRAY_TASK_ID}\n"
  exit 1
  
fi
