$HOSTNAME = ""
params.outdir = 'results'  

//* autofill
if ($HOSTNAME == "default"){
	$DOCKER_IMAGE = "quay.io/viascientific/initialrun-docker:2.0"
	$SINGULARITY_IMAGE = "quay.io/viascientific/initialrun-docker:2.0"
}
//* platform
//* platform
//* autofill

if (!params.geo_files){params.geo_files = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)

g_1_0_g_8 = params.geo_files && file(params.geo_files, type: 'any').exists() ? file(params.geo_files, type: 'any') : ch_empty_file_1


process fastq_dump_collection_parser {

input:
 path any

output:
 path "file_info.csv"  ,emit:g_8_csvout00_g_6 

"""
#! /usr/bin/env python3

import csv
import os
import re

# .files_used contains file names separated by a comma per "file" entry and
# quoted by single quotes on dmeta. The second degree of separation is. at the
# lane level for seq files which uses pipe (|) to separate lanes. And finally,
# each file of a pair (if paired list) are again separated by commas.
files_used = "${params.files_used}"
# parse the files_used text to create a list in the format:
# [[[sample_1.lane1.R1, sample_1.lane1.R2],
#   [sample_1.lane2.R1, sample_1.lane2.R2]],
#  [[sample_2.lane1.R1, sample_2.lane1.R2],
#   [sample_2.lane2.R1, sample_2.lane2.R2]]

file_list = []
# first split is per sample
for sample in next(csv.reader([files_used], quotechar="'")):
    # second split is for lane and third for files
    file_list.append(
        [[f.strip() for f in lane.strip().split(",")]
            for lane in sample.strip().split("|")])

# process sample names (under .file_name param), file dirs etc and create
# lists for each. These are all comma separated and one per "file"/sample
file_names_list = []
collection_type_list = []
s3_dirs_list = []
archive_dirs_list = []
for para, para_list in zip(
    ["${params.file_name}", "${params.collection_type}",
     "${params.s3_archive_dir}", "${params.archive_dir}"],
    [file_names_list, collection_type_list, s3_dirs_list, archive_dirs_list]):
    para_list.extend(
    [sample.strip() for sample in next(csv.reader([para], quotechar="'"))])

# combine each piece of information so that we have a single entry per actual
# file [name, path, remote_dir, s3 bucket]

combined = [["Name", "GeoId", "RemoteDir", "CollectionType"]]
for i in range(len(file_list)):
    sample_files = file_list[i]
    for lanes in sample_files:
        for f in lanes:
            combined.append([file_names_list[i]]
                              + [f]
                              + [s3_dirs_list[i]]
                              + [collection_type_list[i]])

# create a csv file with the per file, combined info
with open("file_info.csv", "w", newline="") as outfile:
	file_info = []
	infowriter = csv.writer(outfile, quotechar="'", quoting=csv.QUOTE_MINIMAL)
	for row in combined:
		infowriter.writerow(row)
			
	
	
"""
}


process fastq_dump {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*$/) "geo_files/$filename"}
input:
 tuple val(file_name),val(srr_id),val(remote_dir),val(collection_type)

output:
 path "*"  ,emit:g_6_reads00 

errorStrategy 'retry'
maxRetries 3

script:
"""
#! /usr/bin/env python3

import os
import time
import subprocess
import shutil

def fastq_dump(srr_id, file_name, collection_type):
    run_command("mkdir -p reads")
    gzip = "--gzip"
    success = False
    out_dir = "."
    publish_dir = "."
    split_mode = "${params.split_mode}"
    skip_technical = "--skip-technical"
    if "${params.skip_technical}" == "No":
        skip_technical = ""
    for c in range(1, 4):
        # Command to run fastq-dump with the required options
        command = f"rm -f {out_dir}/sra/sra/{srr_id}.sra.cache {out_dir}/sra/sra/{srr_id}.sra " \\
                  f"{out_dir}/{file_name}.R1.fastq {out_dir}/{file_name}.R2.fastq {out_dir}/{file_name}.fastq " \\
                  f"{out_dir}/{srr_id}_1.fastq {out_dir}/{srr_id}_2.fastq {out_dir}/{srr_id}.fastq && " \\
                  f"mkdir -p \$HOME/.ncbi && mkdir -p {out_dir}/sra && " \\
                  f"echo '/repository/user/main/public/root = \\"{out_dir}/sra\\"' > \$HOME/.ncbi/user-settings.mkfg && " \\
                  f"yes | vdb-config --interactive; " \\
                  f"fastq-dump -O {out_dir} {split_mode} {skip_technical} {gzip} {srr_id}"
        
        success = run_command_silent(command)
        if success:
            print("fastq-dump download successfully completed.")
            break
        else:
            time.sleep(60)
            print(f"fastq-dump download failed for {srr_id}.")
    
    if not success:
        raise RuntimeError(f"fastq-dump download failed 3 times for file: {file_name} - SRRID: {srr_id}")
    
    if srr_id != file_name and os.path.exists(f"{out_dir}/{srr_id}.fastq.gz"):
        run_command(f"mv {out_dir}/{srr_id}.fastq.gz {publish_dir}/{file_name}.fastq.gz")
    if os.path.exists(f"{out_dir}/{srr_id}_1.fastq.gz"):
        run_command(f"mv {out_dir}/{srr_id}_1.fastq.gz {publish_dir}/{file_name}_R1.fastq.gz")
    if os.path.exists(f"{out_dir}/{srr_id}_2.fastq.gz"):
        run_command(f"mv {out_dir}/{srr_id}_2.fastq.gz {publish_dir}/{file_name}_R2.fastq.gz")
    if os.path.exists(f"{out_dir}/{srr_id}_3.fastq.gz"):
        run_command(f"mv {out_dir}/{srr_id}_3.fastq.gz {publish_dir}/{file_name}_R3.fastq.gz")
    if os.path.exists(f"{out_dir}/{srr_id}_4.fastq.gz"):
        run_command(f"mv {out_dir}/{srr_id}_4.fastq.gz {publish_dir}/{file_name}_R4.fastq.gz")
    
    run_command(f"find {out_dir}/sra -type f -exec rm -f {{}} +")
    run_command(f"rm -rf {out_dir}/sra")

def run_command_silent(command):
    try:
        subprocess.check_call(command, shell=True)
        print(f"Command successful: {command}")
        return True
    except subprocess.CalledProcessError as e:
        print(f"Command failed: {e} {command}")
        return False

def run_command(command):
    try:
        subprocess.check_call(command, shell=True)
        print(f"Command successful: {command}")
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"Command failed: {command}")

fastq_dump("${srr_id}", "${file_name}", "${collection_type}")
"""
}


workflow {



fastq_dump_collection_parser(g_1_0_g_8)
g_8_csvout00_g_6 = fastq_dump_collection_parser.out.g_8_csvout00_g_6


fastq_dump(g_8_csvout00_g_6.splitCsv(quote:"'", header:true))
g_6_reads00 = fastq_dump.out.g_6_reads00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
