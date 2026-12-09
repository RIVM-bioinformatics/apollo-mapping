### SRR3883464.coverage_counts.csv
- Is generated from the output of rule deeptools_bamcoverage in workflow/rules/map_clean_reads.smk
- ucsc/bigWigToWig coverage/species/SRR3883464.genome.bw stdout | cut -f 4  | grep -v "^#" | sort -g | uniq -c | awk '{ print $2","$1 }' 