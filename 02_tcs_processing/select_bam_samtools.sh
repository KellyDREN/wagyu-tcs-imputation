#!/bin/sh

if [[ $# -lt 1 ]] ; then
        echo "USAGE: select_bam_samtools.sh probe_coverage"
        exit 1
fi

target_cov=10 # set the target coverage

# Read the array values with space
while IFS=$'\t' read -r f1 f2 f3
   do
   pro_value=`printf %.4f\\\n "$((10**4 * ${target_cov}/${f2}))e-4"`
   #pro_value=`echo $pro_value | awk '{print int($1+0.5)}'`
   #pro_value=`printf %.2f\\\n "$((10**3 * $pro_value/100))e-3"`

   mkdir ${f1}_48Plex_TwistEF_${target_cov}Xsub
   samtools view -s ${pro_value} -b /path/to/100X_probe_capture_data/Aligned/UOA_Wagyu_1.withY/${f1}_48Plex_TwistEF-vs-UOA_Wagyu_1.withY/${f1}_48Plex_TwistEF-vs-UOA_Wagyu_1.withY.bam > ${f1}_48Plex_TwistEF_${target_cov}Xsub/${f1}_48Plex_TwistEF-vs-UOA_Wagyu_1.withY_${target_cov}X.bam
   samtools index ${f1}_48Plex_TwistEF_${target_cov}Xsub/${f1}_48Plex_TwistEF-vs-UOA_Wagyu_1.withY_${target_cov}X.bam
done < "$1"

