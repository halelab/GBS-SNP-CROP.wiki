## Table of contents
[Step 1: Parse the raw reads](#step-1-parse-the-raw-reads)  
[Step 2: Trim based on quality and adaptors](#step-2-trim-based-on-quality-and-adaptors)  
[Step 3: Demultiplex](#step-3-demultiplex)  
[Step 4: Cluster reads and assemble the Mock Reference](#step-4-cluster-reads-and-assemble-the-mock-reference)  
[Step 5: Align with BWA-mem and process with SAMtools](#step-5-align-with-bwa-mem-and-process-with-samtools)  
[Step 6: Parse mpileup outputs and produce the variant discovery matrix](#step-6-parse-mpileup-outputs-and-produce-the-variant-discovery-matrix)  
[Step 7: Filter variants and call genotypes](#step-7-filter-variants-and-call-genotypes)

[Create input files for downstream analyses](#script-8-create-input-files-for-downstream-analyses)  
[Provide descriptors for all called variants](#script-9-provide-descriptors-for-all-called-variants)  

[Directory structure created by GBS-SNP-CROP](#DIRECTORY-STRUCTURE-CREATED-BY-GBS-SNP-CROP)  
***
## Step 1: Parse the raw reads
**Help: perl GBS-SNP-CROP-1.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-d**|Data type. Ex: ***PE*** (**P**aired-**E**nd) or ***SE*** (**S**ingle-**E**nd)|String|--|
|**-b**|BarcodeID file. [See Appendix A][9]|File|--|
|**-fq**|FASTQ file name seed. Ex: ***FileNameSeed***_R1_001.fastq.gz|String|--|
|**-s**|Start number of FASTQ files. Ex: FileNameSeed_R1_00***1***.fastq.gz|Numeric|--|
|**-e**|End number of FASTQ files. Ex: FileNameSeed_R1_0***34***.fastq.gz|Numeric|--|
|**-enz1**| Enzyme 1 restriction site residue sequence. Ex: ***TGCA*** (PstI)|String|--|
|**-enz2**| Enzyme 2 restriction site residue sequence. Ex: ***CGG*** (MspI)|String|--|
|**-t**| Number of independent threads used by Parallel::ForkManager|Numeric|10|

**UNIX command examples:**  
```bash
# Parsing Paired-End (PE) reads:
perl /path_to_GBS-SNP-CROP/GBS-SNP-CROP-1.pl -d PE -b BarcodeID.txt -fq FileNameSeed -s 1 -e 20 -enz1 TGCA -enz2 CGG -t 10 
# Parsing Single-End (SE) reads:
perl /path_to_GBS-SNP-CROP/GBS-SNP-CROP-1.pl -d SE -b BarcodeID.txt -fq FileNameSeed -s 1 -e 20 -enz1 TGCA -enz2 CGG -t 10
```

**FASTQ file naming convention:**

|For **P**aired-**E**nd (PE) reads:| |
|---|---|
|***FileNameSeed***_R1_001.fastq.gz|***FileNameSeed***_R2_001.fastq.gz|
|***FileNameSeed***_R1_002.fastq.gz|***FileNameSeed***_R2_002.fastq.gz|
|***FileNameSeed***_R1_003.fastq.gz|***FileNameSeed***_R2_003.fastq.gz|
|etc.|etc.|

|For **S**ingle-**E**nd (SE) reads:|
|---|
|***FileNameSeed***_R1_001.fastq.gz|
|***FileNameSeed***_R1_002.fastq.gz|
|***FileNameSeed***_R1_003.fastq.gz|
|etc.|

**Inputs:**
* CASAVA-generated paired-end (R1, R2) or single-end (R1) compressed files (.fastq.tar.gz)  
* BarcodeID file (.txt)

**Outputs:**  

Output files are placed in the following four (PE) or three (SE) directories:  
* *./parsed*: Parsed paired-end or single-end compressed fastq files, with barcode-annotated headers  
* *./singles*: Parsed, unpaired R1 reads, with barcode-annotated headers (PE data only)  
* *./summaries*: Text files containing parsing summary information  
* *./distribs*: Text files containing read length distribution information  

For **S**ingle-**E**nd (SE) reads, there are only three output directories (*./parsed* ; *./summaries* and *./distribs*).

**Requirements:**  
* cpan modules Getopt::Long, IO::Zlib, Parallel::ForkManager

**Details:**

The code associated with Step 1 is compatible with Illumina1.8+ sequencing data, where the input files are assumed to be CASAVA-processed, compressed (*.gz) FASTQ files, either paired-end (R1 and R2) or single-end (R1). As per the protocol developed by Poland et al. (2012), these FASTQ files are assumed to contain multiplexed reads from a barcoded library of genotypes. To execute this stage of the pipeline, an auxiliary text file is required that associates each barcode with its corresponding genotype ID (see example "Barcode-ID" file in [Appendix A][9]). The script for Step 1 processes the raw reads in a relatively standard manner, beginning by searching the R1 read for a high-confidence barcode sequence (i.e. no more than one mismatch, relative to the provided list of barcodes) immediately preceding the expected cut site remnant of the less frequent cutter. If both barcode and cut site are found, they are trimmed from the read, the barcode is appended to the R1 read headers (and the R2 read headers, for PE data), and the annotated read(s) are retained for further processing. This first parsing script then searches for the 3'-ends of the GBS fragments, indicated by the in-line presence of the Illumina common adapter, coupled with the appropriate cut site residue. If found, the reads are truncated appropriately. Finally, all reads consisting of a majority of uncalled bases (i.e. N’s) are discarded.
***
## Step 2: Trim based on quality and adaptors
**Help: perl GBS-SNP-CROP-2.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-tm**|Path to Trimmomatic jar file|String|/usr/local/bin/trimmomatic-0.39.jar|
|**-d**|Data type. Ex: ***PE*** (**P**aired-**E**nd) or ***SE*** (**S**ingle-**E**nd)|String|--|
|**-fq**|FASTQ file name seed. Ex: ***FileNameSeed***_001.R1parsed.fq.gz|String|--|
|**-t**|Number of threads used by Trimmomatic|Numeric|10|
|**-ph**|Trimmomatic Phred scale: ***33*** or ***64***|Numeric|33|
|**-ad**|Trimmomatic ILLUMINACLIP adaptor and parameterization. Ex: ***TruSeq3-SE.fa:2:30:10***|String|TruSeq3-PE.fa:2:30:10|
|**-l**|Trimmomatic LEADING parameter value|Numeric|30|
|**-sl**|Trimmomatic SLIDINGWINDOW parameter values|Colon-separated numeric)|4:30| 
|**-tr**|Trimmomatic TRAILING parameter value|Numeric|30|
|**-m**|Trimmomatic MINLEN parameter value|Numeric|32|

**UNIX command examples:**
```bash
# Trimming Paired-End (PE) reads:
perl GBS-SNP-CROP-2.pl -tm /usr/local/bin/trimmomatic-0.39.jar -d PE -fq FileNameSeed -t 10 -ph 33 -ad TruSeq3-PE.fa:2:30:10 -l 30 -sl 4:30 -tr 30 -m 32
# Trimming Single-End (SE) reads:
perl GBS-SNP-CROP-2.pl -tm /usr/local/bin/trimmomatic-0.39.jar -d SE -fq FileNameSeed -t 10 -ph 33 -ad TruSeq3-SE.fa:2:30:10 -l 30 -sl 4:30 -tr 30 -m 32
```
If the Illumina adaptors were successfully removed by Script 1, you may disable Trimmomatic's "ILLUMINACLIP" option by simply setting **```-ad```** to 0:  
```bash
perl GBS-SNP-CROP-2.pl -tm /usr/local/bin/trimmomatic-0.39.jar -d PE -fq FileNameSeed -t 10 -ph 33 -ad 0 -l 30 -sl 4:30 -tr 30 -m 32
```

**Inputs:**  
* Parsed PE or SE reads files (.fq.gz), created in Step 1.

**Outputs:**  
* One pair of files (R1, R2) for PE reads or a single file (R1) for SE reads containing all high quality, parsed reads (parsed.merged.fq.gz)
* One pair of files (R1, R2) for PE reads or a single file (R1) for SE reads containing all high quality, parsed, and trimmed reads (parsed.merged.trimmed.fq.gz)  
* For **P**aired-**E**nd (PE) reads only: one pair of files containing all parsed and trimmed R1 and R2 singletons (SE) (parsed.merged.trimmed.fq.gz)  

**Output filename example:**

|For **P**aired-**E**nd (PE) reads:| |
|---|---|
|***FileNameSeed***.R1parsed.merged.fq.gz|***FileNameSeed***.R2parsed.merged.fq.gz|
|***FileNameSeed***.PE.R1parsed.merged.trimmed.fq.gz|***FileNameSeed***.PE.R2parsed.merged.trimmed.fq.gz|
|***FileNameSeed***.SE.R1parsed.merged.trimmed.fq.gz|***FileNameSeed***.SE.R2parsed.merged.trimmed.fq.gz|

|For **S**ingle-**E**nd (SE) reads:|
|---|
|***FileNameSeed***.R1parsed.merged.fq.gz|
|***FileNameSeed***.SE.R1parsed.merged.trimmed.fq.gz|

**Requirements:**  
* [Java 7][2] or higher - script tested with version 8 (update 221)
* [Trimmomatic][3] (Bolger et al., 2014) - script tested with v0.39
* cpan module Getopt::Long

**Details:**

Step 2 does nothing more than to call upon Trimmomatic to further clean the reads. Trimmomatic performs a variety of useful trimming tasks for Illumina data, of which only a subset are called upon by GBS-SNP-CROP. What follows is a description of the parameters provided to Trimmomatic via the command line:  
*ILLUMINACLIP*: Cut adapter and other illumina-specific sequences from the read.  
*LEADING*: Trim bases from the beginning of a read, if below the specified quality threshold.  
*SLIDINGWINDOW*: Scan the read with a sliding window and truncate once the average quality within the window falls below the specified threshold.  
*TRAILING*: Trim bases from the end of a read, if below the specified quality threshold.  
*MINLEN*: Cull a trimmed read entirely if its length is below a specified minimum.  
More information about Trimmomatic, including detailed descriptions of parameters, can be found at [http://www.usadellab.org/cms/?page=trimmomatic][3].

Please note that you may opt to use read-cleaning bioinformatics tools other than those specified in Steps 1 and 2 above. In such a situation, we encourage you to concatenate all surviving R1 reads into a single FASTQ file per library/lane, and the same for the corresponding R2 reads (for PE data), because Step 3 (Demultiplex) requires this arrangement.
***
## Step 3: Demultiplex
**Help: perl GBS-SNP-CROP-3.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-d**|Data type. Ex: ***PE*** (**P**aired-**E**nd) or ***SE*** (**S**ingle-**E**nd)|String|--|
|**-b**|BarcodeID file name. [See Appendix A][9]|File|--|
|**-fq**|FASTQ file name seed. Ex: ***FileNameSeed***.PE.R1parsed.merged.trimmed.fq.gz|String|--|

**UNIX command examples:**
```bash
# Demultiplexing Paired-End (PE) reads:
perl GBS-SNP-CROP-3.pl -d PE -b BarcodeID.txt -fq FileNameSeed
# Demultiplexing Single-End (SE) reads:
perl GBS-SNP-CROP-3.pl -d SE -b BarcodeID.txt -fq FileNameSeed
```

**Inputs:**  
* One pair (R1, R2) for PE reads or a single R1 for SE reads of high-quality files (.parsed.merged.trimmed.fq.gz) per library, created in Step 2;  
* BarcodeID file (.txt)

**Outputs:**  
* One pair (R1, R2) for PE reads or a single R1 for SE reads of high-quality files (.fq.gz) per genotype, with all reads associated with that genotype placed inside a sub-directory named *./demultiplexed*.  

Output filename example:

|**P**aired-**E**nd (PE) reads:| |  
|---|---|  
|***TaxaName1***.R1.fq.gz| ***TaxaName1***.R2.fq.gz|  
|***TaxaName2***.R1.fq.gz| ***TaxaName2***.R2.fq.gz|  
|***TaxaName3***.R1.fq.gz| ***TaxaName3***.R2.fq.gz|  
|etc...|etc...|

|**S**ingle-**E**nd (PE) reads:|   
|---|
|***TaxaName1***.R1.fq.gz|  
|***TaxaName2***.R1.fq.gz|  
|***TaxaName3***.R1.fq.gz|  
|etc...|

**Requirements:**  
* cpan module Getopt::Long 

**Details:**

For PE data, this script creates a pair of FASTQ files (R1 and R2) containing high-quality reads for each genotype. For SE data, it creates one such file (R1 only) for each genotype. Specifically, the script processes each entry of the high quality output files from Step 2, searches for the barcode appended to each header, and writes the reads for each index to its own genotype-specific FASTQ file. The final output from this step is a separate FASTQ file (or pair of files, for PE data) for each genotype, containing all reads associated with that genotype, and featuring the genotype's ID in the filename.
***
## Step 4: Cluster reads and assemble the Mock Reference
**Help: perl GBS-SNP-CROP-4.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-pr**|Path to PEAR executable file, only for PE analysis|String|/usr/local/bin/pear|
|**-vs**|Path to VSEARCH executable file|String|/usr/local/bin/vsearch|
|**-d**|Data type. Ex: ***PE*** (**P**aired-End) or ***SE*** (**S**ingle-End)|String|--|
|**-b**|BarcodeID file [See Appendix A][9]|File|--|
|**-rl**|Raw GBS read lengths, in bp (ex. ***100*** bp, ***150*** bp)|Numeric|150|
|**-p**|PEAR p-value|Numeric|0.01|
|**-pl**|PEAR parameter: Minimum length required after merging to retain read|Numeric|32| 
|**-t**|Number of threads dedicated to VSEARCH clustering|Numeric)|10|
|**-cl**|VSEARCH clustering algorithm. Ex: ***consout*** or ***centroids***|String|consout|
|**-id**|Nucleotide identity value required for VSEARCH read clustering|Numeric|0.93
|**-db**|Number of blocks for VSEARCH deduplication process|Numeric|Number of genotypes|
|**-min**|Minimum acceptable length (bp) of a Mock Reference cluster|Numeric|32|
|**-MR**|Mock Reference file name|String|GSC.MR|

**UNIX command examples:**
```bash
# Paired-End (PE) reads:
perl GBS-SNP-CROP-4.pl -pr /usr/local/bin/pear -vs /usr/local/bin/vsearch -d PE -b BarcodeID.txt -rl 150 -p 0.01 -pl 32 -t 10 -cl consout -id 0.93 -db 1 -min 32 -MR GSC.MR
# Single-End (SE) reads:
perl GBS-SNP-CROP-4.pl -vs /usr/local/bin/vsearch -d SE -b BarcodeID.txt -rl 150 -t 10 -cl consout -id 0.93 -db 1 -min 32 -MR GSC.MR
```

**Inputs:**  
* Genotype-specific high quality PE or SE files (.fq.gz), created in Step 3;  
* BarcodeID file (.txt).

**Outputs:**  
* Two different Mock Reference FASTA files:  
*GSC.MR.Genome.fa (used for alignment)   
*GSC.MR.Clusters.fa (used for optional downstream analyses; see Script 9)  
* A "*Pear.log*" file detailing the output from PEAR software (Zhang et al., 2014) - **For PE analysis only**;  
* A "*PosToMask.txt*" file containing the coordinates of all adenine-based (poly A) "stitches" between unmerged PE reads and "boundaries" separating adjacent clusters within the mock reference.  
A small number of false variants can be called due to the mis-alignment of the end of a GBS read across the boundary between two stitched reads or two adjacent clusters in the Mock Reference. To minimize such errors, adjacent clusters are separated from one another by a string of 20 high-quality A’s; similarly, manually-stitched PE reads that PEAR failed to merge are also separated from one another by a string of 20 high-quality A’s. The coordinates of these bases (found in PosToMask.txt) should be used to mask the final list of putative variants in order to avoid calling false variants within these artificial boundaries. A simple way to do this (i.e. to compare the PosToMask.txt file with the final genotyping matrix) is:
```bash
# Print the positions of all putative variants called (output from Step 7)
awk {'print $2'} GSC.GenoMatrix.txt > VarPos.txt
# Inspect the two lists for any duplicated values (i.e. positions), which should be removed from the genotyping matrix
sort PosToMask.txt VarPos.txt | uniq -d > MaskedPos.txt
```

For **P**aired-**E**nd (PE) reads only:  
* A sub-directory named ./FastaForRef which contains the PEAR-assembled and manually-stitched FASTA files used for building the Mock Reference;  

**Requirements:**  
* [PEAR][4] (Zhang et al., 2014), only for PE data - script tested with v0.9.11 
* [VSEARCH][5] (Rognes et al., 2016)] - script tested with v2.13.7
* cpan modules Getopt::Long, List::Util, List::MoreUtils

**Details:**

If a suitable reference genome is available for the target population, one may move directly to Stage 3 of the pipeline, skipping Stage 2 entirely; although it may be worth conducting a Mock Reference analysis in any case, to complement the results of reference-based approaches. If a reference is unavailable, however, Stage 2 is necessary. In it, the parsed and quality-filtered reads from Stage 1 are used to build a GBS-specific, reduced-representation reference (Mock Reference) to enable GBS read mapping and facilitate SNP discovery.  
For paired-end (PE) reads, the pipeline first calls upon the PEAR software package to merge the processed PE reads into single reads spanning the full GBS fragment lengths, wherever sequence overlap is sufficient (e.g. ≥ 10 bp) between the paired reads to justify merging. For each genotype designated in the Barcode-ID file to contribute to the Mock Reference assembly ([see Appendix A][9]), this step generates four different FASTQ files: An “assembled” file, containing successfully merged reads; two “unassembled” files (R1 and R2), comprised of sequentially paired R1 and R2 reads which could not be merged; and a “discarded” file, containing assembled reads that failed to pass PEAR's user-specified minimum sequence length requirement. Next, the pipeline stitches together all unmerged reads by joining pairs of sufficiently long "unassembled" R1 and R2 sequences together with an intermediate run of 20 high-quality A's, thus producing a FASTQ file of "stitched" R1+R2 reads:

@header with barcode R1 seq + AAAAAAAAAAAAAAAAAAAA + R2 seq<br>
+<br>
R1 quality + IIIIIIIIIIIIIIIIIIII + R2 quality

Representing the reduced genomic space targeted by the GBS restriction protocol, these PEAR-assembled and manually-stitched reads are then concatenated into a single FASTQ file per genotype. At this point, a deduplication process to remove redundant reads (common in GBS) is done using the `-derep_fulllength` command in VSEARCH. This process, completed prior to VSEARCH clusterization, is first done individually for each genotype sampled for MR assembly. If more than one genotype is selected for MR assembly, a second round of deduplication is carried out across samples. To reduce RAM memory requirements, this process can be done in blocks, activated through a new command line option `-db`; and the suggested value for this flag is simply the number of samples (genotypes). Using the deduplicated FASTQ file as input, the script calls upon VSEARCH to cluster (using either **consout** or **centroids** clusterization algorithm) the "assembled" and "stitched" reads based on a user-specified similarity threshold, thereby producing a reduced list of non-redundant consensus sequences (centroids or clusters) that span the GBS fragment space with an acceptable minimum length controlled by the flag `-min` (default 32 bp). After clustering, the resultant list of non-redundant centroids are linked together via poly-A boundaries to constitute the Mock Reference. For single-end reads, no pairing or merging is required.  Instead, the single-end FASTQ files are fed directly into VSEARCH for clustering, as described above.  For information about the difference between the two clustering algorithms, please see:
- centroids: https://drive5.com/usearch/manual/uclust_algo.html
- consout: https://www.drive5.com/usearch/manual/consensus.html
***
## Step 5: Align with BWA-mem and process with SAMtools
**Help: perl GBS-SNP-CROP-5.pl**

**Arguments:**

|Flag|Explanation|Type|Default
|---|---|---|---|
|**-bw**|Path to BWA executable file|String|/usr/local/bin/bwa|
|**-st**|Path to SAMtools executable file|String|/usr/local/bin/samtools
|**-d**|Data type. Ex: ***PE*** (**P**aired-End) or ***SE*** (**S**ingle-End)|String|--|
|**-b**|BarcodeID file [See Appendix A][9]|File|--|
|**-ref**|Reference FASTA file|File|--|
|**-Q**|Minimum acceptable phred score base call quality|Numeric|30|
|**-q**|Minimum acceptable alignment quality|Numeric|30|
|**-F**|SAMtools flags controlled by capital F|Numeric|2308|
|**-f**|SAMtools flags controlled by small f|Numeric|2|
|**-t**|Number of threads dedicated to BWA-mem and used by Parallel::ForkManager during SAMtools parsing|Numeric|10|
|**-opt**|If desired, any additional options for SAMtools view|String within “quotes”|0|

**UNIX command examples:**
```bash
# Paired-End (PE) reads:
perl GBS-SNP-CROP-5.pl -bw /usr/local/bin/bwa -st /usr/local/bin/samtools -d PE -b BarcodeID.txt -ref GSC.MR.Genome.fa -Q 30 -q 0 -F 2308 -f 2 -t 10 -opt "-m1 -s156"
# Single-End (SE) reads:
perl GBS-SNP-CROP-5.pl -bw /usr/local/bin/bwa -st /usr/local/bin/samtools -d SE -b BarcodeID.txt -ref GSC.MR.Genome.fa -Q 30 -q 0 -F 2308 -f 0 -t 10 -opt "-m1 -s156"
```

If you do not wish to use some of the above parameters, simply set them to zero. For example, using only the **```-Q```**, **```-f```** and **```-t```** parameters:
```bash
perl GBS-SNP-CROP-5.pl -bw /usr/local/bin/bwa -st /usr/local/bin/samtools -d PE -b BarcodeID.txt -ref GSC.MR.Genome.fa -Q 30 -q 0 -F 0 -f 2 -t 10 -opt 0
```

**Inputs:**  
* Genotype-specific high-quality PE or SE files (.fq.gz), created in Stage 1;  
* BarcodeID file (.txt);  
* Reference genome or Mock Reference [genome], created in Stage 2.

**Outputs:**  
* A set of six files created by BWA, necessary for its alignment (.fa.amb, .fa.ann, .fa.bwt, .fa.fai, .fa.pac, .fa.sa)
* One alignment file (BAM) for each genotype (.bam)
* One sorted BAM file for each genotype (.sorted.bam)
* One indexed BAM file for each genotype (.sorted.bam.bai)
* One base call alignment summary file for each genotype (.mpileup)
* One human-readable "count" file for each genotype (.count.txt)

**Requirements:**  
* [BWA aligner][6] (Li & Durbin 2009) - script tested with v0.7.12
* [SAMtools][7] (Li et al., 2009) - script tested with v1.7
* cpan modules Getopt::Long, Parallel::ForkManager

**Details:**

In this step, the BWA-mem algorithm (Li & Durbin, 2009) is called upon to align the Stage 1 processed reads, genotype-by-genotype, to the reference/Mock Reference.  
SAMtools (Li et al., 2009) is then called upon to accomplish the following steps: 1) Filter the mapped reads via user-specified SAMtools flags (e.g. retaining only those which map appropriately as pairs without potentially confounding secondary or supplementary alignments to the reference); 2) Convert the filtered SAM files to BAM files; 3) Index and sort the BAM files; and 4) Index the FASTA reference sequence. These steps (BWA-mem alignment and the four SAMtools procedures) are carried out individually for each genotype.
After alignment, we encourage users to advance only those reads for further analysis that map in proper pairs (**```-f```** 2) with no supplementary alignments (**```-F```** 2308), criteria applied via SAMtools view flags. For more detailed explanation about SAMtools flags, please refer to [https://broadinstitute.github.io/picard/explain-flags.html][8]. Please note that requiring paired reads to map in proper orientation (**```-f```** 2) makes sense only for PE reads; so do not use this flag for SE reads or your .SAM file will be empty.  
Finally, the SAMtools mpileup algorithm is used to make a liberal identification of all potential SNPs based on the individual alignments of each genotype considered separately, producing a base call alignment summary (i.e. an mpileup file) for each genotype. In addition, this script calls upon SAMtools mpileup flags –B and –C50 to reduce false SNP calling caused by misalignment and to delete reads with excessive mismatches, respectively.
***
## Step 6: Parse mpileup outputs and produce the variant discovery matrix
**Help: perl GBS-SNP-CROP-6.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-b**|BarcodeID file [See Appendix A][9]|File|--|
|**-out**|Filename for the discovery master matrix|File|GSC.MasterMatrix.txt|
|**-indel**|A flag to turn on indel parsing|String|Off (SNPs only)|
|**-t**|Number of threads dedicated to Parallel::ForkManager|Numeric|10|

**UNIX command example:**
```bash
# Identifying SNPs only:
perl GBS-SNP-CROP-6.pl -b BarcodeID.txt -out GSC.MasterMatrix.txt -t 10 
# Identifying both SNPs and indels:
perl GBS-SNP-CROP-6.pl -b BarcodeID.txt -out GSC.MasterMatrix.txt -indel -t 10
```

**Inputs:**  
* One base call alignment summary file (.mpileup) per genotype, created in Step 5;  
* BarcodeID file (.txt)

**Outputs:**  
* One base call alignment summary count file (.count.txt) per genotype
* The variants (SNPs only or SNPs + indels) discovery master matrix (filename declared via -out flag)

**Requirements:**  
* cpan modules Getopt::Long, List::Util, Parallel::ForkManager

**Details:**

The script for Step 6 scans the genotype-specific mpileup files produced in Step 5 and extracts the necessary information to create distilled "count" files, human-readable text files containing four tab-delimited columns: (1) Reference genome/chromosome identifier; (2) Variant (SNP or indel) position; (3) Reference sequence at that position; and (4) A comma-delimited string containing alignment information (depth) at that position. 
For SNPs only, the fourth column reports the depths of A, C, G and T reads, such that the the count file looks like: 

|chr/MR|SNP pos|Ref|Count (A,C,G,T)|
|:---:|:---:|:---:|:---:|
|chr01|71019|A|15,0,2,0|  
|chr01|135677|C|0,89,0,0|  
|chr01|135714|T|20,0,0,115|

When both SNPs and indels are called (**`-indel`**), this fourth column will be comprised of eight comma-separated fields that report information for both SNPs and indels.  The first four fields are as above (i.e. depths of A, C, G, and T reads).  Field 5 reports the most common indel, followed by its depth (Field 6).  Field 7 reports the second most common indel, followed by its depth (Field 8).  A sample output file:

|chr/MR|SNP/indel pos|Ref|Count (A,C,G,T,indel1,depth1,indel2,depth2)|
|:---:|:---:|:---:|:---:|
|chr01|1612|A|78,53,0,0,\_,\_,\_,_|  
|chr01|2245|C|0,73,0,0,-1C,20,\_,\_|  
|chr01|35378|T|0,0,0,115,-2AT,89,\_,\_|
|chr01|37941|+3TGA|0,0,0,0,+3TGA,151,-2AT,87|

During mpileup parsing, all putative bi-allelic SNPs are rigorously detected and stored, along with putative indels (if desired), in a Perl hash along with their associated read counts. Each genotype-specific count file is then parsed, such that only those rows containing reads polymorphic to the reference sequence are retained. Once this is completed for each genotype separately, Step 6 proceeds by mining the full set of reduced genotype-specific count files to generate a single, non-redundant master list of all potential variant positions throughout the target population. Comprehensive alignment information for all potential variants is then extracted from the original count files of all genotypes in the population and organized into a "master matrix" for downstream processing.
***
## Step 7: Filter variants and call genotypes
**Help: perl GBS-SNP-CROP-7.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-in**|Discovery master matrix input file. The output from Step 6|File|GSC.MasterMatrix.txt
|**-out**|Filename for final genotyping matrix output|File|GSC.GenoMatrix.txt|
|**-indel**|Turn on indel parsing|Flag|Off (SNPs only)|
|**-mnHoDepth0**|Minimum depth required for calling a homozygote when the alternative allele depth = 0|Numeric|5|
|**-mnHoDepth1**|Minimum depth required for calling a homozygote when the alternative allele depth = 1|Numeric|20|
|**-mnHetDepth**|Minimum depth required for each allele when calling a heterozygote|Numeric|3|
|**-altStrength**|Across the population for a given putative bi-allelic variant, this alternate allele strength parameter is the minimum proportion of non-primary allele reads that are the secondary allele|Numeric|0.8|
|**-mnAlleleRatio**|Minimum required ratio of less frequent allele depth to more frequent allele depth|Numeric|0.25|
|**-mnCall**|Minimum acceptable proportion of genotyped individuals to retain a variant|Numeric|0.75|
|**-mnAvgDepth**|Minimum average depth of an acceptable variant|Numeric|3|
|**-mxAvgDepth**|Maximum average depth of an acceptable variant|Numeric|200|

**UNIX command example:**  
```bash
# Calling SNPs only:
perl GBS-SNP-CROP-7.pl -in GSC.MasterMatrix.txt -out GSC.GenoMatrix.txt -mnHoDepth0 5 -mnHoDepth1 20 -mnHetDepth 3 -altStrength 0.8 -mnAlleleRatio 0.25 -mnCall 0.75 -mnAvgDepth 3 -mxAvgDepth 200
# Calling SNPs and indels:
perl GBS-SNP-CROP-7.pl -in GSC.MasterMatrix.txt -out GSC.GenotMatrix.txt -indel -mnHoDepth0 5 -mnHoDepth1 20 -mnHetDepth 3 -altStrength 0.8 -mnAlleleRatio 0.25 -mnCall 0.75 -mnAvgDepth 3 -mxAvgDepth 200
```

**Inputs:**  
* Variant discovery master matrix, created in Step 6.

**Outputs:**  
* Final genotyping matrix (filename declared via -out flag).

**Requirements:**  
* cpan modules Getopt::Long, List::Util, Parallel::ForkManager

**Details:**

In this step, the master matrix created in Step 6 is systematically pared down, based on a series of variant culling filters, to arrive at a final "Genotyping matrix" that contains only high-confidence variants (SNPs only or SNPs + Indels) for all genotypes. First, the master list of potential variants is parsed based upon a flat criterion of independence, namely that a variant is retained for further consideration if and only if there exist independent reads of the putative secondary allele at a specified minimum depth (**`-mnHetDepth`**) across at least three genotypes. This simple requirement for independent instances of the secondary allele is an essential strategy for minimizing false declarations due to random sequencing and PCR errors, including strand bias errors.  
GBS-SNP-CROP considers only potential bi-allelic markers (i.e. it excludes multi-allelic variants) by imposing a population-level allele frequency filter via a user-defined Alternative Allele Strength parameter (**`-altStrength`**). For each potential variant position, this parameter considers the total read depth, across the whole population, of all detected alleles (four bases, plus primary and secondary indels, if present). A potential variant is retained for further downstream analysis if and only if it is strongly bi-allelic, that is if:
 
((2° 𝐴𝑙𝑙𝑒𝑙𝑒 𝐷𝑒𝑝𝑡h / (Total Depth - 1° 𝐷𝑒𝑝𝑡h)) > 𝑎𝑙𝑡𝑆𝑡𝑟𝑒𝑛𝑔𝑡h   

For diploid species, we suggest a minimum value of 0.80 for this parameter, though higher values may be imposed in the interest of stricter error control ([see Appendix B][10]).  
For calling heterozygotes, a given genotype must have a user-specified minimum read depth for each allele (**`-mnHetDepth`**); and the depth ratio of the lower-depth to the higher-depth allele must exceed a specified ploidy-appropriate threshold (**`-mnAlleleRatio`**; [see Appendix B][10]). The GBS-SNP-CROP genotyping criterion for homozygotes is more stringent, requiring a relatively high, user-specified minimum depth when the secondary allele count is zero (**```-mnHoDepth0```**) and an even higher depth when the secondary allele count is one (**`-mnHoDepth1`**) in an effort to reduce the rate of erroneous calls (i.e. true heterozygotes called as homozygous due to sampling bias [see Appendix B][10]). 
Finally, users are able to retain only those variants with an average depth (D) within a specified range, as a means of deleting all markers with low coverage as well as those that are over-represented. In our example analysis, we accept only those SNPs such that 4 < D < 200. The lower bound of this range is in agreement with our **```-mnHetDepth```** of 3, a bare minimum depth for genotyping with any confidence. The upper bound is a value commensurate with what "over-representation" means in our particular dataset, namely that roughly 5% of the detected variants had an average read depth > 200.

**Filter homolog variants:**

Starting with v.4.0, GBS-SNP-CROP integrates a novel metric for filtering artifactual polymorphisms among homologs. Whether the result of gene duplication (intragenomic homology) or polyploidization (homology across subgenomes), the existence of multiple copies of highly-related but non-allelic sequences hampers reliable short-read genotyping due to the challenge of separating such sequences into their respective loci. This problem is further exacerbated by the absence of a reference genome, the very situation for which GBS-SNP-CROP was intended. To address this fundamental issue and help users distinguish real allelic variation from apparent polymorphism due to homology (i.e. homolog variants), GBS-SNP-CROP now calculates for each called variant the mean allele depth ratio observed across all heterozygous individuals. Following the strategy described by McKinney et al. (2017), the deviation of this ratio from its expected value (1:1) is expressed as a Z-score, based on a binomial distribution with p = 0.5. For each locus i, the standard deviation is calculated as: `σi = sqrt(np*(1-p))`,
where n is the total number of reads summed over all heterozygous individuals.  The Z-score for each locus then follows as: `Zi = ((n/2)-nA)/σi`, where nA is the total number of reads for one of the two alleles, summed over all heterozygous individuals. Using these Z-scores, reported in a new column in the pipeline's final genotyping matrix, users can now identify and filter likely homolog variants (i.e. false/artifactual polymorphisms). While McKinney et al. suggest a threshold of |Zi| < 7 for declaring diploid loci, we suggest a more conservative threshold of |Zi| < 5. To further support filtering of likely homolog variants, an additional column reporting the minor allele frequency (MAF) for each called variant is also reported in the final genotyping matrix. By integrating metrics to enable the identification of likely homolog variants, GBS-SNP-CROP is better suited for reliable variant calling in polyploid species, thereby filling an important gap among bioinformatic tools for plant scientists.

**The final genotyping matrix:**

To facilitate the characterization of those high-confidence variants that satisfy the above filters and criteria, the final genotyping matrix contains both summary statistics as well as complete genotype-specific alignment data for each retained locus.  The first twelve columns of the matrix feature the following information: 1) Genome/chromosome identifier; 2) Variant position; 3) Variant Type; 4) Reference allele/primary allele (i.e. the most frequent allele at that position, based on read depth across the population); 5) Alternative allele/secondary allele (i.e. the less frequent allele at that position); 6) Average read depth at that variant position across the population; 7) Percentage of individuals genotyped at that position; 8) Total number of homozygotes for the primary allele; 9) Total number of heterozygotes; 10) Total number of homozygotes for the secondary allele; 11) The mean minor allele frequency (MAF); and 12) The allele depth ratio Z-score for identifying likely homolog variants.  Columns 13 and higher contain the complete alignment data for each individual genotype for all retained variants.  The genotype order in this final matrix matches the order in the original barcode-ID file (i.e. the genotype in Column 13 is the genotype in row one of the barcode-ID file, and so forth). The structure of the final genotyping matrix is shown in the figure below:
![](https://github.com/halelab/GBS-SNP-CROP/blob/master/images/GenoMatrix.jpg)

***
## DOWNSTREAM TOOLS

## Script 8: Create input files for downstream analyses
**Help: perl GBS-SNP-CROP-8.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-in**|Final genotyping matrix input file|File|GSC.GenoMatrix.txt|
|**-out**|Output label name without extension|String|GSC|
|**-b**|BarcodeID file name [See Appendix A][9]|File|--|
|**-formats**|The desired formats (R, Tassel, Plink, vcf, H) into which the GBS-SNP-CROP final genotyping matrix should be converted. If more than one format is desired, the names should be separated by commas without any space, as in the examples shown below|String|R,T,P,V,H|

**UNIX command example:**
```bash
# Converting the genotyping matrix into R, Tassel GUI, PLINK, VCF, and Heterozygous loci depth ratio formats
perl GBS-SNP-CROP-8.pl -in GSC.GenoMatrix.txt -out GSC -b BarcodeID.txt -formats R,T,P,V,H
# COnverting the genotyping matrix into an input file appropriate for Tassel GUI only
perl GBS-SNP-CROP-8.pl -in GSC.GenoMatrix.txt -out GSC -b BarcodeID.txt -formats Tassel
```

**Inputs:**  
* Final genotyping matrix, created in Step 7.

**Outputs:**
* R-compatible final genotyping matrix **(SNPs + Indels)** (*output*.R.txt);  
* Tassel GUI-compatible final genotyping matrix **(SNPs only)** (*output*.Tassel.hmp.txt);  
* PLINK-compatible final genotyping matrix **(SNPs only)** (*output*.Plink.tped);
* GBS-SNP-CROP final genotyping matrix **(SNPs + Indels)** in VCF format (*output*.vcf)
* A matrix of allele depth ratios at all heterozygous loci **(SNPs + Indels)**, for use as input to PloidyVisualizer.R, as described below (*output*.HetFreq.txt)

**Requirements:**  
* cpan module Getopt::Long

**Details:**

The purpose of this script is to facilitate the conversion of the final genotyping matrix into forms appropriate for downstream analyses via familiar software packages, specifically R (input matrix), TASSEL GUI (HapMap file), PLINK (.tped file) or convert to VCF format.  
Based on the output formats specified by the user, this script can convert the final SNP genotyping matrix from Step 7 into:  
* A version appropriate for diversity analyses within R (R Development Core Team, 2013) (e.g. calculating distance metrics, generating cladograms, etc.), achieved by replacing primary homozygotes with 0, heterozygotes with 0.5, secondary homozygotes with 1, and unassignable genotypes with “NA”;  
* A HapMap file for use as input into Tassel GUI (Glaubitz et al., 2014), allowing users to easily access the functionality of that software package for forward analysis; 
* The transposed .tped file required by the whole genome association analysis toolset PLINK (Purcell et al., 2007);
* VCF (Variant Call Format) version 4.1.
* A matrix of allele depth ratios for all heterozygous loci. The resulting file (GSC.HetFreq.txt) can be parsed using the PloidyVisualizer.R, an R script that generates allele depth distribution plots that provide insight into the ploidy levels of individual genotypes. Please see link for more details.
***
## Script 9: Provide descriptors for all called variants 
*Only for Mock Reference analysis*  

**Help: perl GBS-SNP-CROP-9.pl**

**Arguments:**

|Flag|Explanation|Type|Default|
|---|---|---|---|
|**-in**|Final genotyping matrix input file|File|GSC.GenoMatrix.txt|
|**-out**|Output label name without extension|String|GSC|
|**-ref**|Reference FASTA file (the Cluster Mock Reference)|File|GSC.MR.Clusters.fa|

**UNIX command example:**
```bash
perl GBS-SNP-CROP-9.pl -in GSC.GenoMatrix.txt -out GSC -ref GSC.MR.Clusters.fa
```

**Inputs:**  
* Final genotyping matrix (.txt), created in Step 7.

**Outputs:**
* A descriptive file (.txt) containing information on the distribution of called variants within clusters.

**Details:**

To better support user decision-making in applying subsequent filters based on the distributions of variants within centroids/clusters, this script extracts and presents the following information for each identified variant (Note the first two columns from this output is the same two columns from the genotyping matrix):
![](https://cloud.githubusercontent.com/assets/14127603/15179846/1f0843f4-174c-11e6-81c4-4b0154e80389.png)
***
### DIRECTORY STRUCTURE CREATED BY GBS-SNP-CROP

The figure below presents the structure of all directories created by GBS-SNP-CROP over the course of the analysis and is intended to help users navigate efficiently during pipeline execution. Starting with the raw reads (fastq.gz files) in directory “Raw GBS data”, Step 1 creates and populates several sub-directories: 1) "parsed" contains the parsed paired-end FASTQ files with barcode-annotated headers; 2) “singles” contains the parsed, unpaired R1 reads, with barcode-annotated headers; 2) “distribs” contains text files of read length distribution summaries; and 4) “summaries" contains text files of parsing summary information from Step 1. After Step 1 is completed, users should move to the “parsed” directory to execute Steps 2 and 3.

Inside the “demultiplexed” sub-directory, created in Step 3, users will run all subsequent Steps (4 - 7). Step 4 creates the FASTA files (both PEAR-assembled and manually-stitched) used to assemble the Mock Reference and saves them in the “fastaForRef” directory. Step 4 also creates two Mock References (*Cluster.fasta and *Genome.fasta), both stored in the “demultiplexed” directory. Finally, in the case of PE data, Step 4 generates a log file (Pear.log) that contains all summary results from both PEAR (Zhang et al., 2014) assembly and manual read stitching; this file is also saved to the "demultiplexed" directory.

After mapping all genotype-specific high quality reads to the chosen reference sequence, Step 5 writes all alignment files (.BAM and .BAM.BAI) to the “alignments” sub-directory. At the end of Step 6, after all mpileup files have been parsed and the SNP discovery master matrix created, the alignment summary (.mpileup) and count (*count.txt) files for each genotype can be found in the “mpileup” sub-directory. Finally, in the end (Step 7), both the master matrix and the genotyping matrix can be found inside the “variants” sub-directory, within which the optional downstream scripts may be executed.
![](https://user-images.githubusercontent.com/14127603/36384305-db861abe-155c-11e8-8388-02429d093c5d.jpg)
***
### REFERENCES
Bolger AM, et al. (2014) Trimmomatic: A flexible trimmer for Illumina Sequence Data. Bioinformatics, 30(15):2114-2120.  

Glaubitz JC, et al. (2014) TASSEL-GBS: A High Capacity Genotyping by Sequencing Analysis Pipeline. PLoS One, doi: 10.1371/journal.pone.0090346.  

Li H & Durbin R (2009) Fast and accurate short read alignment with Burrows-Wheeler Transform. Bioinformatics, 25:1754-1760.

Li H, et al. (2009) The Sequence Alignment/Map format and SAMtools. Bioinformatics, 25(16):2078-2079.  

McKinney GJ, et al. (2017) Paralogs are revealed by proportion of heterozygotes and deviations in read ratios in genotyping-by-sequencing data from natural populations. Molecular Ecology Resources, 17(4):656-669.

Melo ATO, et al. (2016) GBS-SNP-CROP: A reference-optional pipeline for SNP discovery and plant germplasm characterization using variable length, paired-end genotyping-by-sequencing data. BMC Bioinformatics, doi:10.1186/s12859-016-0879-y.  

Poland JA, et al. (2012) Development of high-density genetic maps for barley and wheat using a novel two-enzyme Genotyping-by- Sequencing approach. PLoS One, doi:10.1371/journal.pone.0032253.  

Purcell S, et al. (2007) PLINK: a toolset for whole-genome association and population-based linkage analysis. American Journal of Human Genetics, 81(3):559-575.  

R Development Core Team. R: a language and environment for statistical computing. R Foundation for Statistical Computing. 2013.  

Rognes T, et al. (2016) VSEARCH: a versatile open source tool for metagenomics. PeerJ 4:e2584. doi: 10.7717/peerj.2584

Zhang J, et al. (2014) PEAR: a fast and accurate Illumina Paired-End reAd mergeR. Bioinformatics, 30(5): 614-20.

[1]:https://github.com/halelab/GBS-SNP-CROP/issues/3
[2]:https://www.java.com/en/
[3]:http://www.usadellab.org/cms/?page=trimmomatic
[4]:https://www.h-its.org/en/research/sco/software/#NextGenerationSequencingSequenceAnalysis
[5]:https://github.com/torognes/vsearch
[6]:http://bio-bwa.sourceforge.net
[7]:http://samtools.sourceforge.net
[8]:https://broadinstitute.github.io/picard/explain-flags.html
[9]:https://github.com/halelab/GBS-SNP-CROP/wiki/Appendix-A
[10]:https://github.com/halelab/GBS-SNP-CROP/wiki/Appendix-B