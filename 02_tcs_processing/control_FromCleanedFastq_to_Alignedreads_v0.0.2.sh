#!/bin/bash
#SBATCH -p batch						# partition (this is the queue your job will be added to)
#SBATCH -N 1						        # number of nodes
#SBATCH -n 8							# number of cores ##### Set it #####
#SBATCH --time=72:00:00						# time allocation ##### Set it #####
#SBATCH --mem=100GB						# memory ##### Set it #####
#SBATCH --array=1-8                                               ##### Set it #####
#SBATCH --ntasks-per-core=1
#SBATCH --gres=tmpfs:50G
#SBATCH -o ./Slurm/%x_%A_%a.out ##### Set it #####
#SBATCH -e ./Slurm/%x_%A_%a.err ##### Set it #####
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@example.com

set -euo pipefail
# Option	Short Description
# -e	Exit immediately if a command exits with a non-zero status.
# -o pipefail	Set return code to the status of the last process in a pipe.
# -u	Bail if an undefined variable gets accessed.

## Bash script to align reads against a reference genome ##
SECONDS=0

echo "#############################"
date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

echo -e "\nFromRawFastq_to_Alignedreads_step1_Slurm_Array.sh"
echo -e "Slurm array task ID: ${SLURM_ARRAY_TASK_ID}\n"

## Modules ##
echo "#############################"
module use /apps/modules/all
MODULES=( BWA/0.7.17-foss-2016b SAMtools/1.10-foss-2016b Java/13.0.2 picard/2.22.3-Java-1.8.0_121 )

for MODULE in ${MODULES[@]}; do
	module load ${MODULE}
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
OPENBLAS_NUM_THREADS=${SLURM_NPROCS} # which program calls this? #
#MEMORY=$(grep MemAvailable /proc/meminfo | awk -F ' ' '{print $2}') ##### auto detect available memory and set it into MEMORY
MEMORY=100
THREADS=${SLURM_NPROCS}
#OPTICAL_DUPLICATE_PIXEL_DISTANCE=100 # non-arrayed flowcells GAIIx, HiSeq1500/2000/2500
#OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500 # arrayed flowcells  HiSeqX, HiSeq3000/4000, NovaSeq
OPTICAL_DUPLICATE_PIXEL_DISTANCE=100 # arrayed flowcells  BGI-SEQ500
# EBROOTPICARD='/apps/software/picard/2.22.3-Java-1.8.0_121'
TEMP_DIR=$PWD

## Reference genome ##
echo "#############################"

REF='/path/to/REFERENCES/Wagyu/UOA_Wagyu_1.withY.fa'
# REF='/path/to/reference/bosTau6_w_wagyuY/bosTau6_w_wagyuY.fa'
# REF='/path/to/Bos_taurus_UMD_3.1.1_withY/Bos_taurus_UMD_3.1.1_withY.fa' ##### Ref #####
REF_NAME=(`basename $REF`)
REF_NAME=${REF_NAME%.fa*}

echo -e "Reference name is $REF_NAME"

## Samples to be processed ##
echo "#############################"

DIR_IN=$PWD/fastqc_trim ##### Set it ##### #test with 1x sample for a quicker testing cycle #the real one has no subsample_1x

SAMPLES=(`cat SAMPLES_list_male.txt`)

NR_SAMPLES=${#SAMPLES[@]}

echo -e "Number of samples is $NR_SAMPLES"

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

# Execute
if [ ${FOUND} -eq 1 ]; then

  SAMPLE=${SAMPLES[$i]}
  echo ${i}
  echo ${SAMPLE}

  RGPL='COMPLETE'

  READS_1=($(ls ${DIR_IN}'/'${SAMPLE} | grep "val_1.fq.gz")) ##### Set it #####
  READS_2=($(ls ${DIR_IN}'/'${SAMPLE} | grep "val_2.fq.gz")) ##### Set it #####
  echo ${READS_1[@]}
  echo ${READS_2[@]}

  FILE_PREFIX=${SAMPLE}'-vs-'${REF_NAME}
  DIR_OUT=$PWD'/Aligned'/${REF_NAME}/${FILE_PREFIX} ##### Set it #####

  BAM_TEMP=${FILE_PREFIX}'-temp.bam'
  BAM_TEMP_MARKED=${FILE_PREFIX}'-marked_temp.bam'
  BAM=${FILE_PREFIX}'.bam'

  DUP_METRICS=${FILE_PREFIX}'-Dup_Metrics.txt'
  INDEX_STATS=${FILE_PREFIX}'-Index_Stats.txt'
  SUM_METRICS=${FILE_PREFIX}'-Summary_Metrics.txt'
  VAL_SUM=${FILE_PREFIX}'-Validate_Summary.txt'

  # Echo variables
  echo "MEMORY: "${MEMORY}
  echo "THREADS: "${THREADS}
  echo ""
  echo -e "SAMPLE: "${SAMPLE}
  # echo -e "READ_SUFFIX: "${READ_SUFFIX} ## does nothing ?##
  echo -e "READ_1: "${READS_1[@]}
  echo -e "READ_2: "${READS_2[@]}
  echo ""
  echo -e "REF: "${REF}
  echo -e "REF_NAME: "${REF_NAME}
  echo ""
  echo -e "DIR_IN: "${DIR_IN}
  echo -e "DIR_OUT: "${DIR_OUT}
  echo -e "\nTEMP_DIR: "${TEMP_DIR}
  echo ""
  echo -e "FILE_PREFIX: "${FILE_PREFIX}
  echo -e "RGPL: "${RGPL}
  echo ""
  echo -e "BAM_TEMP: "${BAM_TEMP}
  echo -e "BAM: "${BAM}
  echo ""
  echo -e "\nDUP_METRICS: "${DUP_METRICS}
  echo -e "INDEX_STATS: "${INDEX_STATS}
  echo -e "SUM_METRICS: "${SUM_METRICS}
  echo -e "VAL_SUM: "${VAL_SUM}
  echo ""

  ## DIR_OUT ##
  mkdir -p ${DIR_OUT}
  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
    echo -e "Could not create/access output dir ${DIR_OUT}\n"
    echo ${RESULT}
    exit ${RESULT}
  fi

  ## Sequence Dictionary ##
	## is the seq dict generated multiple times per sample? If yes, this can be improved to save time ##
  if [ ! -f ${REF}'.bwt' ]; then
    echo "#############################"
    echo -e "Generating bwa index for to ${REF}"
    date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

    echo -e "bwa index -a bwtsw \\
    ${REF}
    "

    bwa index -a bwtsw ${REF}

    RESULT=$?
    if [ ${RESULT} -ne 0 ]; then
      echo -e "\nCould not create bwa index for  ${REF}\n"
      echo ${RESULT}
      exit ${RESULT}
    fi
  fi

  ## Align ##
  echo "#############################"
  echo -e "Aligning ${SAMPLE} to ${REF_NAME}"
  date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

  cd ${DIR_IN}'/'${SAMPLE}
  # touch ${BAM_TEMP} # seems unnecessary

  echo -e "\nbwa mem \\
    -M \\
    -t ${THREADS} \\
    -R @RG\\tID:${SAMPLE}\\tPL:${RGPL}\\tLB:${SAMPLE}\\tSM:${SAMPLE} \\
    ${REF} \\
    <(cat ${READS_1[@]}) \\
    <(cat ${READS_2[@]}) \\
    | samtools sort \\
      --threads ${THREADS} \\
      -o ${DIR_OUT}/${BAM_TEMP}
  "

  bwa mem \
      -M \
      -t ${THREADS} \
      -R @RG\\tID:${SAMPLE}\\tPL:${RGPL}\\tLB:${SAMPLE}\\tSM:${SAMPLE} \
      ${REF} \
      <(cat ${READS_1[@]}) \
      <(cat ${READS_2[@]}) \
  | samtools sort \
    --threads ${THREADS} \
    -o ${DIR_OUT}/${BAM_TEMP}

  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
  	echo -e "Could not align ${SAMPLE} to ${REF_NAME}\n"
  	echo ${RESULT}
  	exit ${RESULT}
  fi

  BAM_TEMP_NR_LINES=$(samtools view -c ${DIR_OUT}'/'${BAM_TEMP})

  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
  	echo -e "Could not count the number of lines in file ${BAM_TEMP}\n"
  	echo ${RESULT}
  	exit ${RESULT}
  fi

  echo "${BAM_TEMP_NR_LINES} mappings in file ${BAM_TEMP}"

  echo -e "\n"

  ## Index ##
  echo "#############################"
  echo -e "Indexing ${BAM_TEMP}\n"
  date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

  echo -e "samtools index \\
    --threads $((THREADS - 1)) \\
    ${DIR_OUT}/${BAM_TEMP}\n"

  samtools index \
    -@ $((THREADS - 1)) \
    ${DIR_OUT}/${BAM_TEMP}

  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
    echo -e "Could not index ${BAM_TEMP}\n"
    echo ${RESULT}
    exit ${RESULT}
  fi

  echo -e "\n"

  ## Duplicates ##
  echo "#############################"
  echo -e "Marking duplicates in ${BAM_TEMP}"
  date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

  #JAVAMEM='-Xmx'${MEMORY}
   JAVAMEM='-Xmx'${MEMORY}'g'

  echo -e "java -jar ${JAVAMEM} $EBROOTPICARD/picard.jar MarkDuplicates \\
    I=${DIR_OUT}/${BAM_TEMP} \\
    O=${DIR_OUT}/${BAM_TEMP_MARKED} \\
    M=${DIR_OUT}/${DUP_METRICS} \\
    TMP_DIR=${TEMP_DIR} \\
    OPTICAL_DUPLICATE_PIXEL_DISTANCE=${OPTICAL_DUPLICATE_PIXEL_DISTANCE} \\
    CREATE_INDEX=false \\
    VALIDATION_STRINGENCY=LENIENT\n"

  java -jar ${JAVAMEM} $EBROOTPICARD/picard.jar MarkDuplicates \
    I=${DIR_OUT}/${BAM_TEMP} \
    O=${DIR_OUT}/${BAM_TEMP_MARKED} \
    M=${DIR_OUT}/${DUP_METRICS} \
    TMP_DIR=${TEMP_DIR} \
    OPTICAL_DUPLICATE_PIXEL_DISTANCE=${OPTICAL_DUPLICATE_PIXEL_DISTANCE} \
    CREATE_INDEX=false \
    VALIDATION_STRINGENCY=LENIENT

  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
    echo -e "Could not mark duplicates in ${BAM_TEMP}\n"
    echo ${RESULT}
    exit ${RESULT}
  fi

  BAM_TEMP_MARKED_NR_LINES=$(samtools view -c ${DIR_OUT}'/'${BAM_TEMP_MARKED})
  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
  	echo -e "Could not count the number of lines in file ${BAM_TEMP_MARKED}\n"
  	echo ${RESULT}
  	exit ${RESULT}
  fi

  echo "${BAM_TEMP_MARKED_NR_LINES} mappings in file ${BAM_TEMP_MARKED}"

  if [ "${BAM_TEMP_NR_LINES}" != "${BAM_TEMP_MARKED_NR_LINES}" ]; then

  	echo -e "Number of mappings in ${BAM_TEMP} and ${BAM_TEMP_MARKED} are not the same\n"
  	exit 1

  else

  	echo -e "Removing ${BAM_TEMP} and ${BAM_TEMP}.bai \n"

    rm ${DIR_OUT}'/'${BAM_TEMP}

    RESULT=$?
    if [ ${RESULT} -ne 0 ]; then
  	  echo -e "Could not remove file ${BAM_TEMP}\n"
  	  echo ${RESULT}
  	  #exit ${RESULT}
    fi

    rm ${DIR_OUT}'/'${BAM_TEMP}'.bai'

    RESULT=$?
    if [ ${RESULT} -ne 0 ]; then
      echo -e "\nCould not remove temp bam index for ${BAM_TEMP}.bai"
      echo ${RESULT}
    fi

  fi

  echo -e "\nRenaming ${BAM_TEMP_MARKED} as ${BAM}"
  mv ${DIR_OUT}/${BAM_TEMP_MARKED} ${DIR_OUT}/${BAM}
  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
    echo -e "Could not rename ${BAM_TEMP_MARKED} as ${BAM}\n"
    echo ${RESULT}
    exit ${RESULT}
  fi

  echo -e "\n"

  ## Index ##
  echo "#############################"
  echo -e "Indexing ${BAM}\n"
  date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

  echo -e "samtools index \\
    --threads $((THREADS - 1)) \\
    ${DIR_OUT}/${BAM}\n"

  samtools index \
    -@ $((THREADS - 1)) \
    ${DIR_OUT}/${BAM}

  RESULT=$?
  if [ ${RESULT} -ne 0 ]; then
    echo -e "Could not index ${BAM}\n"
    echo ${RESULT}
    exit ${RESULT}
  fi

  echo -e "\nCompleted\n"
  date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

  exit 0

else

  echo -e "No entry for index ${SLURM_ARRAY_TASK_ID}\n"
  date; TZ=UTC0 printf '%(%H:%M:%S)T\n\n' ${SECONDS}

  exit 9994

fi
