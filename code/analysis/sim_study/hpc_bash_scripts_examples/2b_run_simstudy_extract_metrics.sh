#!/bin/bash
#SBATCH --partition=choose_partition
job_id=job_id_to_summarize # specify job id you want to extract metrics for
num_sims=500 # specify number of sims in the job
output_path="/path/to/sim/results"
output_file="${output_path}/${job_id}_job_summary.txt"
echo "JobID NodeList Elapsed State" > $output_file  # Add header

for i in $(seq 1 $num_sims); do {1..500};}
    sacct -j ${job_id}_$i --format=JobID,NodeList,Elapsed,State --noheader | head -n 1 >> $output_file
done

echo "Job summary saved to $output_file"

