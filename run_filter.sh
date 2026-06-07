#!/usr/bin/env bash

BAM=$1
BASE=${BAM%.bam}
N=$2

python filter_damage_reads.py --in_bam $BAM --out_bam ${BASE}.${N}_in_deam.bam --n $N --stranded ss --show_progress
