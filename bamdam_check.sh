#!/usr/bin/env bash

BAM=$1
BASE=${BAM%.md.bam}

BAMDAM=/projects/lundbeck/people/nsv901/software/bamdam-extras/
COMPUTE=/projects/lundbeck/people/nsv901/software/bamdam-extras/compute-nolca.py
PLOTDAMAGE=/projects/lundbeck/people/nsv901/software/bamdam-extras/plotdamage-nolca.py


$COMPUTE --in_bam $BAM --out_tsv ${BASE}_tsv.tsv --out_subs ${BASE}_subs.tsv --stranded ss --mode 2 --show_progress
$PLOTDAMAGE --in_subs ${BASE}_subs.tsv --outplot plots/${BASE}.damage_plot.png
