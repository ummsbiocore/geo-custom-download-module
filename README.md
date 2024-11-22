1. Create a collection using GEO/NCBI tab.
2. If you prefer to get all reads including techinal reads, select skip_technical=no and split_mode=--split-files


Background information:
In the Sequence Read Archive (SRA), "technical reads" refer to the sequencing reads that are not directly related to the biological sample being studied, but rather arise from technical aspects of the sequencing process, like adapter sequences, primer sequences, or barcodes, essentially considered as "noise" that needs to be filtered out before analyzing the biological data; in contrast, "biological reads" are the actual reads from the sample of interest.

In certain situations, such as when biological reads are mistakenly classified as technical reads, or when barcode information (technical reads) is required for processing, it becomes necessary to download both technical and biological reads. For these cases, select the mode "all_technical_and_biological_reads." In all other cases, choose the "Default" mode.