#!/bin/bash
#
#SBATCH --job-name=index-construction
#SBATCH -p hi_end
#SBATCH -w lisa
#SBATCH -c 16
#SBATCH -o index-construction.out.%j
#SBATCH -e index-construction.err.%j

date

vg construct -r human_v38.chr22.fa \
    -v hprc-v1.0-pggb.grch38.1-22+X.chr22.vcf.gz \
    -m 64 -N -S > hprc.chr22.vg.m64.vg

vg convert -f hprc.chr22.vg.m64.vg > hprc.chr22.vg.m64.gfa

vg gbwt --num-jobs 16 \
    --gbz-format \
    -g hprc.chr22.vg.m64.gbz \
    -G hprc.chr22.vg.m64.gfa

vg convert -Hx hprc.chr22.vg.m64.gbz > hprc.chr22.vg.m64.xg

vg index -j hprc.chr22.vg.m64.dist hprc.chr22.vg.m64.xg

vg minimizer -t 16 -k 29 -w 11 \
    -d hprc.chr22.vg.m64.dist \
    -o hprc.chr22.vg.m64.withzip.min \
    -z hprc.chr22.vg.m64.zipcodes hprc.chr22.vg.m64.gbz

date