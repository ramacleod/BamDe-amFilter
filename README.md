Code (and working) for filtering aligned reads (in a bam file) based on sequences which contain C to T substitutions (cytosine deamination) at the first/last position or within n positions from the start/end. Heavily based on Bianca De Sanctis' [bamdam-extras](https://github.com/bdesanctis/bamdam-extras/tree/main). Coded with the assistance of Claude Sonnet 4.6.

This draws on the approach for strictly filtering contaminated ancient DNA sequences from [Meyer et al. 2016 _Nature_](https://www.nature.com/articles/nature17405).

Usage:
 ```
python filter_damage_reads.py 
        --in_bam input.bam --out_bam out.bam 
        --n {integer} --stranded {ds|ss} 
        [ --tax {taxid} --per_contig_mode ]  #optional
  ```
    
