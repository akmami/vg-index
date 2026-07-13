#!/bin/bash
#
#SBATCH --job-name=index-construction
#SBATCH -p hi_end
#SBATCH -w lisa
#SBATCH -c 16
#SBATCH -o index-construction.out.%j
#SBATCH -e index-construction.err.%j

date

vg construct -r data/human_v38.chr22.fa \
    -v data/hprc-v1.0-pggb.grch38.1-22+X.chr22.vcf.gz \
    -m 64 -N -S > data/hprc.chr22.vg.m64.vg

vg convert -f data/hprc.chr22.vg.m64.vg > data/hprc.chr22.vg.m64.gfa

vg gbwt --num-jobs 16 \
    --gbz-format \
    -g data/hprc.chr22.vg.m64.gbz \
    -G data/hprc.chr22.vg.m64.gfa

vg convert -Hx data/hprc.chr22.vg.m64.gbz > data/hprc.chr22.vg.m64.xg

vg index -j data/hprc.chr22.vg.m64.dist data/hprc.chr22.vg.m64.xg

vg minimizer -t 16 -k 29 -w 11 \
    -d data/hprc.chr22.vg.m64.dist \
    -o data/hprc.chr22.vg.m64.withzip.min \
    -z data/hprc.chr22.vg.m64.zipcodes hprc.chr22.vg.m64.gbz

date
