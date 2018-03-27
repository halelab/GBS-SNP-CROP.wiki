> Arthur T. O. Melo, Radhika Bartaula, and Iago Hale  
> Department of Agriculture, Nutrition and Food Systems, University of New Hampshire, Durham, NH, USA

## PIPELINE WORKFLOW
* **Stage 1. Process the raw GBS data**  
*Step 1: Parse the raw reads*  
*Step 2: Trim based on quality*  
*Step 3: Demultiplex*

* **Stage 2. Build the Mock Reference**   
*Step 4: Cluster reads and assemble the Mock Reference*

* **Stage 3. Map the processed reads and generate standardized alignment files**  
*Step 5: Align with BWA-mem and process with SAMtools*  
*Step 6: Parse mpileup output and produce the SNP discovery master matrix*

* **Stage 4. Call SNPs and Genotypes**  
*Step 7: Filter SNPs and call genotypes*

Below is a schematic of the workflow, with inputs and outputs (boxes) indicated for each step (arrows). Red steps (1, 3, 4, and 7) are executed via custom Perl scripts, while blue steps (2 and 5) call upon familiar bioinformatics tools.  
![](https://cloud.githubusercontent.com/assets/14127603/14888887/49c522e6-0d2a-11e6-8f50-77786343c2f9.png)

## STAGE 1. PROCESS THE RAW GBS DATA
### Step 1: Parsing the raw reads
**Perl script: GBS-SNP-CROP-1.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-d**|Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)|
|**-b**|Barcode-ID file name (.txt file). [See Appendix A][9]|
|**-fq**|FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq.gz|
|**-s**|Start number of FASTQ files (numeric). Ex: FileNameSeed_R1_00***1***.fastq.gz|
|**-e**|End number of FASTQ files (numeric). Ex: FileNameSeed_R1_0***34***.fastq.gz|
|**-enz1**| Enzyme 1 restriction site residue sequence (string). Ex: ***TGCA*** (PstI)|
|**-enz2**| Enzyme 2 restriction site residue sequence (string). Ex: ***CGG*** (MspI)|
|**-t**| Number of independent threads used by Parallel::ForkManager (numeric)|

**UNIX command examples:**  
```bash
# Parsing Paired-End (PE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-1.pl -d PE -b barcodesID.txt -fq FileNameSeed -s 1 -e 20 -enz1 TGCA -enz2 CGG -t 10 
# Parsing Single-End (SE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-1.pl -d SE -b barcodesID.txt -fq FileNameSeed -s 1 -e 20 -enz1 TGCA -enz2 CGG -t 10
```

**FASTQ file naming convention:**

|For ***P***aired-***E***nd (PE) reads:| |
|---|---|
|***FileNameSeed***_R1_001.fastq.gz|***FileNameSeed***_R2_001.fastq.gz|
|***FileNameSeed***_R1_002.fastq.gz|***FileNameSeed***_R2_002.fastq.gz|
|***FileNameSeed***_R1_003.fastq.gz|***FileNameSeed***_R2_003.fastq.gz|
|etc.|etc.|

|For ***S***ingle-***E***nd (SE) reads:|
|---|
|***FileNameSeed***_R1_001.fastq.gz|
|***FileNameSeed***_R1_002.fastq.gz|
|***FileNameSeed***_R1_003.fastq.gz|
|etc.|

**Inputs:**
* CASAVA-generated paired-end (R1, R2) or single-end (R1) compressed files (.fastq.tar.gz)  
* Barcode-ID file (.txt)

**Outputs:**  

Output files are placed in the following four (PE) or three (SE) directories:  
*./parsed*: Parsed paired-end or single-end compressed fastq files, with barcode-annotated headers  
*./singles*: Parsed, unpaired R1 reads, with barcode-annotated headers (PE data only)  
*./summaries*: Text files containing parsing summary information  
*./distribs*: Text files containing read length distribution information  

For **S**ingle-**E**nd (SE) reads, there are only three output directories (*./parsed* ; *./summaries* and *./distribs*).

**Details:**

The code associated with Step 1 is compatible with Illumina1.8+ sequencing data, where the input files are assumed to be CASAVA-processed, compressed (*.gz) FASTQ files, either paired-end (R1 and R2) or single-end (R1). As per the protocol developed by Poland et al. (2012), these FASTQ files are assumed to contain multiplexed reads from a barcoded library of genotypes. To execute this stage of the pipeline, an auxiliary text file is required that associates each barcode with its corresponding genotype ID (see example "Barcode-ID" file in [Appendix A][9]). The script for Step 1 processes the raw reads in a relatively standard manner, beginning by searching the R1 read for a high-confidence barcode sequence (i.e. no more than one mismatch, relative to the provided list of barcodes) immediately preceding the expected cut site remnant of the less frequent cutter. If both barcode and cut site are found, they are trimmed from the read, the barcode is appended to the R1 read headers (and the R2 read headers, for PE data), and the annotated read(s) are retained for further processing. This first parsing script then searches for the 3'-ends of the GBS fragments, indicated by the in-line presence of the Illumina common adapter, coupled with the appropriate cut site residue. If found, the reads are truncated appropriately. Finally, all reads consisting of a majority of uncalled bases (i.e. N’s) are discarded.

### Step 2: Trim based on quality and adaptors
**Perl script: GBS-SNP-CROP-2.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-d**|Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)|
|**-fq**|FASTQ file name seed (string). Ex: ***FileNameSeed***_001.R1parsed.fq.gz|
|**-t**|Number of threads used by Trimmomatic (numeric)|
|**-ph**|Trimmomatic Phred scale: ***33*** or ***64*** (numeric)|
|**-ad**|Trimmomatic ILLUMINACLIP adaptor (string). Ex: ***TruSeq3-PE.fa:2:30:10***|
|**-l**|Trimmomatic LEADING parameter value (numeric)|
|**-sl**|Trimmomatic SLIDINGWINDOW parameter values (colon-separated numeric)| 
|**-tr**|Trimmomatic TRAILING parameter value (numeric)|
|**-m**|Trimmomatic MINLEN parameter value (numeric)|

**UNIX command examples:**
```bash
# Trimming Paired-End (PE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d PE -fq FileNameSeed -t 10 -ph 33 -ad TruSeq3-PE.fa:2:30:10 -l 30 -sl 4:30 -tr 30 -m 32
# Trimming Single-End (SE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d SE -fq FileNameSeed -t 10 -ph 33 -ad TruSeq3-SE.fa:2:30:10:true -l 30 -sl 4:30 -tr 30 -m 32
```
If the Illumina adaptors were successfully removed by Script 1, you may disable Trimmomatic's "ILLUMINACLIP" option by simply setting **```-ad```** to 0:  
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d PE -fq FileNameSeed -t 10 -ph 33 -ad 0 -l 30 -sl 4:30 -tr 30 -m 32
```

**Inputs:**  
* Parsed PE or SE reads files (.fq.gz), created in Step 1.

**Outputs:**  
* One pair of files (R1, R2) for PE reads or a single file (R1) for SE reads containing all high quality, parsed reads (.fq.gz)  
* For ***P***aired-***E***nd (PE) reads only: one pair of files containing all parsed R1 and R2 singletons (SE) (.fq.gz)  

**Output filename example:**

|For ***P***aired-***E***nd (PE) reads:| |
|---|---|
|***FileNameSeed***_PE_R1parsed.fq.gz|***FileNameSeed***_PE_R2parsed.fq.gz|
|***FileNameSeed***_SE_R1parsed.fq.gz|***FileNameSeed***_SE_R2parsed.fq.gz|

|For ***S***ingle-***E***nd (SE) reads:|
|---|
|***FileNameSeed***_SE_R1parsed.fq.gz|

**Requirements:**  
* [Java 7][2] or higher  
* [Trimmomatic][3] (Bolger et al., 2014)

**Details:**

Trimmomatic performs a variety of useful trimming tasks for Illumina data, of which only a subset are called upon by GBS-SNP-CROP. What follows is a description of the parameters provided to Trimmomatic via the command line:  
*ILLUMINACLIP*: Cut adapter and other illumina-specific sequences from the read.  
*LEADING*: Trim bases from the beginning of a read, if below the specified quality threshold.  
*SLIDINGWINDOW*: Scan the read with a sliding window and truncate once the average quality within the window falls below the specified threshold.  
*TRAILING*: Trim bases from the end of a read, if below the specified quality threshold.  
*MINLEN*: Cull a trimmed read entirely if its length is below a specified minimum.  
More information about Trimmomatic, including detailed descriptions of parameters, can be found at [http://www.usadellab.org/cms/?page=trimmomatic][3].

Please note that users may use read-cleaning bioinformatics tools other than those specified in Steps 1 and 2 above. In that situation, we encourage users to concatenate all surviving R1 reads into a single FASTQ file per library/lane, and the same for the corresponding R2 reads (for PE data), because Step 3 (Demultiplex) requires this arrangement.

### Step 3: Demultiplex
**Perl script: GBS-SNP-CROP-3.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-d**|Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)|
|**-b**|Barcode-ID file name (.txt file). [See Appendix A][9]|
|**-fq**|FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq|

**UNIX command examples:**
```bash
# Demultiplexing Paired-End (PE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-3.pl -d PE -b barcodesID.txt -fq FileNameSeed
# Demultiplexing Single-End (SE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-3.pl -d SE -b barcodesID.txt -fq FileNameSeed
```

**Inputs:**  
* One pair (R1, R2) for PE reads or a single R1 for SE reads of high-quality files (.fq.gz) per library, created in Step 2;  
* Barcode-ID file (.txt)

**Outputs:**  
* One pair (R1, R2) for PE reads or a single R1 for SE reads of high-quality files (.fq.gz) per genotype, with all reads associated with that genotype placed inside a daughter directory named *./demultiplexed*.  

Output filename example:

|***P***aired-***E***nd (PE) reads:| |  
|---|---|  
|***TaxaName1***.R1.fq.gz| ***TaxaName1***.R2.fq.gz|  
|***TaxaName2***.R1.fq.gz| ***TaxaName2***.R2.fq.gz|  
|***TaxaName3***.R1.fq.gz| ***TaxaName3***.R2.fq.gz|  
|etc...|etc...|

|***S***ingle-***E***nd (PE) reads:|   
|---|
|***TaxaName1***.R1.fq.gz|  
|***TaxaName2***.R1.fq.gz|  
|***TaxaName3***.R1.fq.gz|  
|etc...|
 
**Details:**

For PE data, this script creates a pair of FASTQ files (R1 and R2) containing high-quality reads for each genotype. For SE data, it creates one such file (R1 only) for each genotype. Specifically, the script processes each entry of the high quality output files from Step 2, searches for the barcode appended to each header, and writes the reads for each index to its own genotype-specific FASTQ file. The final output from this step is a separate FASTQ file (or pair of files, for PE data) for each genotype, containing all reads associated with that genotype, and featuring the genotype's ID in the filename.

## STAGE 2. BUILD THE MOCK REFERENCE

### Step 4: Cluster reads and assemble the Mock Reference
**Perl script: GBS-SNP-CROP-4.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-d**|Data type (string). Ex: ***PE*** (***P***aired-End) or ***SE*** (***S***ingle-End)|
|**-b**|Barcode-ID file name (.txt file). [See Appendix A][9]|
|**-rl**|Raw GBS read lengths (numeric). Ex: ***100*** bp, ***150*** bp|
|**-pl**|Minimum length required after merging to retain read (numeric)| 
|**-p**|p-value for PEAR (Zhang et al., 2014) (numeric)|
|**-id**|Nucleotide identity value required for Vsearch read clustering (numeric)|
|**-t**|Number of threads dedicated to Vsearch clustering (numeric)|
|**-MR**| Mock Reference name (string)|

**UNIX command examples:**
```bash
# Paired-End (PE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-4.pl -d PE -b barcodesID.txt -rl 150 -pl 32 -p 0.01 -id 0.93 -t 10 -MR MockRefName
# Single-End (SE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-4.pl -d SE -b barcodesID.txt -rl 150 -pl 32 -p 0.01 -id 0.93 -t 10 -MR MockRefName
```

**Inputs:**  
* Genotype-specific high quality PE or SE files (.fq.gz), created in Step 3;  
* Barcode-ID file (.txt).

**Outputs:**  
* Two different Mock Reference FASTA files:  
*MockRefName*.MockRef_Genome.fa (used for alignment)   
*MockRefName*.MockRef_Clusters.fa (used for optional downstream analyses; see Script 9)  
* A "*Pear.log*" file detailing the output from PEAR software (Zhang et al., 2014) - **For PE analysis only**;  
* A "*PosToMask.txt*" file containing the coordinates of all adenine-based (poly A) boundaries separating adjacent clusters within the mock reference.  
A small number of false SNPs can be called due to the mis-alignment of the end of a GBS read across the boundary between two adjacent clusters in the Mock Reference.  To minimize such errors, adjacent centroids are now separated from one another by a string of 20 high-quality A’s, an adenine-based boundary found to enhance alignment accuracy.  If N clusters are used to build the mock reference, the mock reference will contain 20*(N-1) adenine boundary bases.  The coordinates of these bases (found in PosToMask.txt) should be used to mask the final list of putative SNPs in order to avoid calling false SNPs within these artificial boundaries. A simple way to do this (i.e. to compare the PosToMask.txt file with the final genotyping matrix) is:
```bash
# Print the positions of all putative SNPs in the genotyping matrix (output from step 7)
awk {'print $2'} GenoMatrix.txt > SNPsPos.txt
# Inspect the two lists for any duplicated values (position), which should be removed from the genotyping matrix
sort PosToMask.txt SNPsPos.txt | uniq -d > MaskedPos.txt
```

For ***P***aired-***E***nd (PE) reads only:  
* A daughter directory named ./fastaForRef which contains the PEAR-assembled and manually-stitched FASTA files used for building the Mock Reference;  
 

**Requirements:**  
* [PEAR v.0.96][4] (Zhang et al., 2014);  
* [Vsearch v2.6.2][5] (Rognes et al., 2016)]

**Details:**

If a suitable reference genome is available for the target population, one may move directly to Stage 3 of the pipeline, skipping Stage 2 entirely; although it may be worth conducting a Mock Reference analysis in any case, to complement the results of reference- based approaches. If a reference is unavailable, however, Stage 2 is necessary. In it, the parsed and quality-filtered reads from Stage 1 are used to build a GBS-specific, reduced-representation reference (Mock Reference) to enable GBS read mapping and facilitate SNP discovery.  
For paired-end (PE) reads, the pipeline first calls upon the PEAR software package to merge the processed PE reads into single reads spanning the full GBS fragment lengths, wherever sequence overlap is sufficient (e.g. ≥ 10 bp) between the paired reads to justify merging. For each genotype designated in the Barcode-ID file to contribute to the Mock Reference assembly ([see Appendix A][9]), this step generates four different FASTQ files: An “assembled” file, containing successfully merged reads; two “unassembled” files (R1 and R2), comprised of sequentially paired R1 and R2 reads which could not be merged; and a “discarded” file, containing assembled reads that failed to pass PEAR's user-specified minimum sequence length requirement. Next, the pipeline stitches together all unmerged reads by joining pairs of sufficiently long "unassembled" R1 and R2 sequences together with an intermediate run of 20 high-quality A's, thus producing a FASTQ file of "stitched" R1+R2 reads:

@header with barcode R1 seq + AAAAAAAAAAAAAAAAAAAA + R2 seq<br>
+<br>
R1 quality + IIIIIIIIIIIIIIIIIIII + R2 quality

Representing the reduced genomic space targeted by the GBS restriction protocol, these PEAR-assembled and manually-stitched reads are then concatenated into a single FASTQ file per genotype. The script then calls upon the Vsearch software package to cluster these "assembled" and "stitched" reads based on a user-specified similarity threshold, thereby producing a reduced list of non-redundant consensus sequences (centroids or clusters) that span the GBS fragment space. After clustering, the resultant list of non-redundant centroids are linked together via poly-A boundaries to constitute the Mock Reference. For single-end reads, no pairing or merging is required. Instead, the single-end FASTQ files are fed directly into Vsearch to cluster the reads as described above.

## STAGE 3. MAP THE PROCESSED READS AND GENERATE STANDARDIZED ALIGNMENT FILES

### Step 5: Align with BWA-mem and processing with SAMtools
**Perl script: GBS-SNP-CROP-5.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-d**|Data type (string). Ex: ***PE*** (***P***aired-End) or ***SE*** (***S***ingle-End)|
|**-b**|Barcode-ID file name (.txt file). [See Appendix A][9]|
|**-ref**|Reference FASTA file, either Mock Reference or true reference (file)|
|**-Q**|Phred score base call quality (numeric)| 
|**-q**|Alignment quality (numeric)|
|**-f**|SAMtools flags controlled by small f (numeric)|
|**-F**|SAMtools flags controlled by CAPS F (numeric)|
|**-t**|Number of threads dedicated to BWA-mem mapping and used by Parallel::ForkManager during SAMtools parsing (numeric)|
|**-Opt**|If desired, any additional options for SAMtools view (string within “quotes”)|

**UNIX command examples:**
```bash
# Paired-End (PE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-5.pl -d PE -b barcodesID.txt -ref MockRefName.MockRef_Genome.fasta -Q 30 -q 0 -f 2 -F 2308 -t 10 -Opt "-m1 -s156"
# Single-End (SE) reads:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-5.pl -d SE -b barcodesID.txt -ref MockRefName.MockRef_Genome.fasta -Q 30 -q 0 -f 0 -F 2308 -t 10 -Opt "-m1 -s156"
```

If you do not wish to use some of the above parameters, simply set them to zero. For example, using only the **```-Q```**, **```-f```** and **```-t```** parameters:
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-5.pl -d PE -b barcodesID.txt -ref MockRefName.MockRef_Genome.fasta -Q 30 -q 0 -f 2 -F 0 -t 10 -Opt 0
```

**Inputs:**  
* Genotype-specific high-quality PE or SE files (.fq.gz), created in Stage 1;  
* Barcode-ID file (.txt);  
* Reference genome or Mock Reference [genome], created in Stage 2.

**Outputs:**  
* Aligned and filtered reads (.bam);  
* Sorted BAM files (.sorted.bam);  
* Indexed BAM files (.sorted.bam.bai);  
* Indexed reference or Mock Reference (.fasta.idx);  
* Base call alignment summary file (.mpileup).

Note: One complete set of the above output files is created for each genotype in the population.

**Requirements:**  
* [BWA-mem][6] (Li & Durbin 2009);  
* [SAMTools][7] (Li et al., 2009).

**Details:**

In this step, the BWA-mem algorithm (Li & Durbin, 2009) is called upon to align the Stage 1 processed reads, genotype-by-genotype, to the reference/Mock Reference.  
SAMtools (Li et al., 2009) is then used to accomplish the following steps: 1) Filter the mapped reads via SAMtools flags, retaining only those which map appropriately as pairs without potentially confounding secondary or supplementary alignments to the reference; 2) Convert the filtered SAM files to BAM files; 3) Index and sort the BAM files; and 4) Index the FASTA reference sequence. These five steps (BWA-mem alignment and the four SAMtools procedures) are carried out individually for each genotype.  
After alignment, we encourage users to advance only those reads for further analysis that map in proper pairs (**```-f```** 2) with no supplementary alignments (**```-F```** 2308), criteria applied via SAMtools view flags. For more detailed explanation about SAMtools flags, please refer to [https://broadinstitute.github.io/picard/explain-flags.html][8]. Please note that requiring paired reads to map in proper orientation (**```-f```** 2) makes sense only for PE reads; so do not use this flag for SE reads or your .SAM file will be empty.  
Finally, the SAMtools mpileup algorithm is used to make a liberal identification of all potential SNPs based on the individual alignments of each genotype considered separately, producing a base call alignment summary (mpileup file) for each genotype. In addition, this script calls upon SAMtools mpileup flags –B and –C50 to reduce false SNP calling caused by misalignment and delete reads with excessive mismatches, respectively.

### Step 6: Parse mpileup output and produce the variants discovery master matrix
**Perl script: GBS-SNP-CROP-6.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-b**|Barcode-ID file name (.txt file). [See Appendix A][9]|
|**-out**|SNP discovery master matrix (tab-delimited .txt file)|
|**-indels**| Turn on indel parsing (string)|

**UNIX command example:**
```bash
# Identifying SNPs only (default):
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-6.pl -b barcodesID.txt -out SNPs_master_matrix.txt 
# Identifying both SNPs and indels:
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-6.pl -b barcodesID.txt -out SNPs_master_matrix.txt -indels
```

**Inputs:**  
* One base call alignment summary file (.mpileup) per genotype, created in Step 5;  
* Barcode_ID file (.txt)

**Outputs:**  
* One base call alignment summary count file (.txt) per genotype
* The variants (SNPs only or SNPs + indels) discovery master matrix (.txt)

**Details:**

The script for Step 6 scans the genotype-specific mpileup produced in Step 5 and extracts the necessary information to create distilled "count" files, human-readable text files containing four essential tab-delimited columns: (1) Reference genome/chromosome identifier; (2) Variant (SNP or indel) position; (3) Reference sequence at that position; and (4) A comma-delimited string containing alignment information (depth) at that position. 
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

During the mpileup parsing, all putative bi-allelic indels are rigorously detected and stored, along with putative SNPs, in a Perl hash along with their associated read counts. Thus using the basic strategy from previous versions, the count files can report indel information in addition to SNP information, provided the user calls the "-indel" flag. As before, each genotype-specific count file is then parsed, such that only those rows containing reads polymorphic to the reference sequence are retained. Once this is completed for each genotype separately, Step 6 proceeds by mining the full set of reduced genotype-specific count files to generate a single, non-redundant master list of all potential variant positions throughout the target population. Comprehensive alignment information for all potential variants is then extracted from the original count files of all genotypes in the population and organized into a "master matrix" for downstream processing.

## STAGE 4. CALLING SNPs AND GENOTYPES

### Step 7: Filter SNPs and call genotypes
**Perl script: GBS-SNP-CROP-7.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-in**|SNP discovery master matrix input file (file). The output from last step|
|**-out**|SNP genotyping matrix for the population output file (file)|
|**-indels**| Turn on indel parsing (string)|
|**-mnHoDepth0**|Minimum depth required for calling a homozygote when the alternative allele depth = 0 (numeric)|
|**-mnHoDepth1**|Minimum depth required for calling a homozygote when the alternative allele depth = 1 (numeric)|
|**-mnHetDepth**|Minimum depth required for each allele when calling a heterozygote (numeric)|
|**-altStrength**|Across the population for a given putative bi-allelic SNP, this alternate allele strength parameter is the minimum proportion of non-primary allele reads that are the secondary allele (numeric)|
|**-mnAlleleRatio**|Minimum required ratio of less frequent allele depth to more frequent allele depth (numeric)|
|**-mnCall**|Minimum acceptable proportion of genotyped individuals to retain a SNP (numeric)|
|**-mnAvgDepth**|Minimum average depth of an acceptable SNP (numeric)|
|**-mxAvgDepth**|Maximum average depth of an acceptable SNP (numeric)|

**UNIX command example:**  
```bash
# Calling SNPs only (default):
perl /path to GBS_SNP_CROP/GBS-SNP-CROP-7.pl -in SNPs_master_matrix.txt -out SNPs_genotyping_matrix.txt -mnHoDepth0 11 -mnHoDepth1 48 -mnHetDepth 3 -altStrength 0.9 -mnAlleleRatio 0.1 -mnCall 0.75 -mnAvgDepth 4 -mxAvgDepth 200
# Calling SNPs and indels:
perl /path to GBS_SNP_CROP/GBS-SNP-CROP-7.pl -in SNPs_master_matrix.txt -out SNPs_genotyping_matrix.txt -indels -mnHoDepth0 11 -mnHoDepth1 48 -mnHetDepth 3 -altStrength 0.9 -mnAlleleRatio 0.1 -mnCall 0.75 -mnAvgDepth 4 -mxAvgDepth 200
```

**Inputs:**  
* Variant discovery master matrix (.txt), created in Step 6.

**Outputs:**  
* Final genotyping matrix (.txt).

**Details:**

In this step, the master matrix created in Step 6 is systematically pared down, based on a series of variant culling filters, to arrive at a final "Genotyping matrix" that contains only high-confidence variants (SNPs or SNPs + Indels) for all genotypes. First, the master list of potential variants is parsed based upon a flat criterion of independence, namely that a variant is retained for further consideration if and only if there exist independent reads of the putative secondary allele at a specified minimum depth (**```-mnHetDepth```**) across at least three genotypes. This simple requirement for independent instances of the secondary allele is an essential strategy for minimizing false declarations due to random sequencing and PCR errors, including strand bias errors.  
GBS-SNP-CROP considers only potential bi-allelic markers (i.e. it excludes multi-allelic variants) by imposing a population-level allele frequency filter via a user-defined Alternative Allele Strength parameter (**```-altStrength```**). For each potential variant position, this parameter considers the total read depth, across the whole population, of all detected alleles (four bases, plus primary and secondary indels, if present). A potential variant is retained for further downstream analysis if and only if it is strongly bi-allelic, that is if:
 
((2° 𝐴𝑙𝑙𝑒𝑙𝑒 𝐷𝑒𝑝𝑡h / (Total Depth - 1° 𝐷𝑒𝑝𝑡h)) > 𝑎𝑙𝑡𝑆𝑡𝑟𝑒𝑛𝑔𝑡h   

For an allotetraploid species, we suggest a minimum value of 0.90 for this parameter, though higher values may be imposed in the interest of stricter error control ([see Appendix B][10]).  
For calling heterozygotes, a given genotype must have a user-specified minimum read depth for each allele (**```-mnHetDepth```**); and the depth ratio of the lower-depth to the higher-depth allele must exceed a specified ploidy-appropriate threshold (**```-mnAlleleRatio```**; [see Appendix B][10]). The GBS-SNP-CROP genotyping criterion for homozygotes is more stringent, requiring a relatively high, user-specified minimum depth when the secondary allele count is zero (**```-mnHoDepth0```**) and an even higher depth when the secondary allele count is one (**```-mnHoDepth1```**) in an effort to reduce the rate of erroneous calls (i.e. true heterozygotes called as homozygous due to sampling bias [see Appendix B][10]). 
Finally, users are able to retain only those variants with an average depth (D) within a specified range, as a means of deleting all markers with low coverage as well as those that are over-represented. In our example analysis, we accept only those SNPs such that 4 < D < 200. The lower bound of this range is in agreement with our **```-mnHetDepth```** of 3, a bare minimum depth for genotyping with any confidence. The upper bound is a value commensurate with what "over-representation" means in our particular dataset, namely that roughly 5% of the detected variants had an average read depth > 200.  
To facilitate the characterization of those high-confidence variants that satisfy the above filters and criteria, the final SNP genotyping matrix contains both summary statistics as well as complete genotype-specific alignment data for each retained locus. The first eleven columns of the matrix feature the following information: 1) Genome/chromosome identifier; 2) Variant position; 3) Variant Type; 4) Reference allele/primary allele (i.e. the most frequent allele at that position, based on read depth across the population); 5) Alternative allele/secondary allele (i.e. the less frequent allele at that position); 6) Average read depth at that variant position across the population; 7) Percentage of individuals genotyped at that position; 8) Total number of homozygotes for the primary allele; 9) Total number of heterozygotes; and 10) Total number of homozygotes for the secondary allele. Columns 11 and higher contain the complete alignment data for each individual genotype for all retained variants. The genotype order in this final matrix matches the order in the original barcode-ID file (i.e. the genotype in Column 11 is the genotype in row one of the barcode-ID file, and so forth). The structure of the final SNP genotyping matrix is shown in the figure below:

![](https://user-images.githubusercontent.com/14127603/37971306-992cf8e6-31a3-11e8-834f-8f0638a9fd3b.png)

## DOWNSTREAM TOOLS

### Creating input files to software packages R, TASSEL GUI and/or PLINK and the genotyping matrix in VCF for downstream analyses.
**Perl script: GBS-SNP-CROP-8.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-in**|Final SNP genotyping matrix input file (file)|
|**-out**|Output label name without extension (string)|
|**-b**|Barcode-ID file name (.txt file). [See Appendix A][9]|
|**-formats**|The name(s) (R, Tassel, Plink, vcf) for which the GBS-SNP-CROP final genotyping matrix should be converted. If more than one format is desired, the names should be separated by commas without any space, as in the examples shown below. (string)|

**UNIX command example:**
```bash
# Creating input files for R, Tassel GUI and PLINK
perl /path to GBS_SNP_CROP/GBS-SNP-CROP-8.pl -in SNPs_genotyping_matrix.txt -out SNP_genotyping -b barcodeID.txt -formats R,Tassel,Plink,vcf
# Creating an input file only for Tassel GUI
perl /path to GBS_SNP_CROP/GBS-SNP-CROP-8.pl -in SNPs_genotyping_matrix.txt -out SNP_genotyping -b barcodeID.txt -formats T
```

**Inputs:**  
* Final SNP genotyping matrix (.txt), created in Step 7.

**Outputs:**
* R-compatible final genotyping matrix **(SNPs + Indels)** (*OutString*.R.txt);  
* Tassel GUI-compatible final genotyping matrix **(SNPs only)** (*OutString*.Tassel.hmp.txt);  
* PLINK-compatible final genotyping matrix **(SNPs only)** (*OutString*.Plink.tped);
* GBS-SNP-CROP final genotyping matrix **(SNPs + Indels)** in VCF format (*OutString*.vcf)

**Details:**

To transform the final SNP genotyping matrix into forms appropriate for downstream analyses via familiar software packages, specifically R (input matrix), TASSEL GUI (HapMap file), PLINK (.tped file) or convert to VCF format.  
Based on the output formats specified by the user, this script converts the final SNP genotyping matrix from Step 7 into:  
* A version appropriate for diversity analyses within R (R Development Core Team, 2013) (e.g. calculating distance metrics, generating cladograms, etc.), achieved by replacing primary homozygotes with 0, heterozygotes with 0.5, secondary homozygotes with 1, and unassignable genotypes with “NA”;  
* A HapMap file for use as input into Tassel GUI (Glaubitz et al., 2014), allowing users to easily access the functionality of that software package for forward analysis; and/or  
* The transposed .tped file required by the whole genome association analysis toolset PLINK (Purcell et al., 2007);
* The VCF (Variant Call Format).

### Provide the cluster/centroid ID and other descriptors for all called SNPs - ***Only for Mock Reference analysis***
**Perl script: GBS-SNP-CROP-9.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|**-in**|Final SNP genotyping matrix input file (file)|
|**-out**|Output label name without extension (string)|
|**-ref**|Reference FASTA file (the Cluster MockRef) (file)|

**UNIX command example:**
```bash
perl /path to GBS_SNP_CROP/GBS-SNP-CROP-9.pl -in SNPs_genotyping_matrix.txt -out SNP_genotyping -ref MockRefName.MockRef_Cluster.fasta
```

**Inputs:**  
* Final SNP genotyping matrix (.txt), created in Step 7.

**Outputs:**
* A descriptive file (.txt) containing information on the distribution of called SNPs within clusters.

**Details:**

To better support user decision-making in applying subsequent filters based on the distributions of SNPs within centroids/clusters, this script extracts and presents the following information for each identified SNP (Note the first two columns from this output is the same two columns from the genotyping matrix):

![](https://cloud.githubusercontent.com/assets/14127603/15179846/1f0843f4-174c-11e6-81c4-4b0154e80389.png)

### DIRECTORY STRUCTURE CREATED BY GBS-SNP-CROP

The figure below presents the structure of all directories created by GBS-SNP-CROP over the course of the analysis and is intended to help users navigate efficiently during pipeline execution. Starting with the raw reads (fastq.gz files) in directory “Raw GBS data”, Step 1 creates and populates several subdirectories: 1) "parsed" contains the parsed paired-end FASTQ files with barcode-annotated headers; 2) “singles” contains the parsed, unpaired R1 reads, with barcode-annotated headers; 2) “distribs” contains text files of read length distribution summaries; and 4) “summaries" contains text files of parsing summary information from Step 1. After Step 1 is completed, users should move to the “parsed” directory to execute Steps 2 and 3.  
Inside the “demultiplexed” directory, created in Step 3, users will run all subsequent Steps (4, 5, 6 and 7). Step 4 creates the FASTA files (both PEAR-assembled and manually-stitched) used to assemble the Mock Reference and save them in the “fastaForRef” directory. Step 4 also creates two Mock References (*Cluster.fasta and *Genome.fasta), both stored in the “demultiplexed” directory. Finally, Step 4 generates a log file (Pear.log) that contains all summary results from both PEAR (Zhang et al., 2014) assembly and manual read stitching; this file is also saved to the "demultiplexed" directory.  
After mapping all genotype-specific high quality reads to the chosen reference sequence, Step 5 writes all alignment files (.BAM and .BAM.BAI) to the “alignments” directory. At the end of Step 6, after all mpileup files have been parsed and the SNP discovery master matrix created, the alignment summary (.mpileup) and count (*count.txt) files for each genotype can be found in the “mpileup” directory. Finally, in the end (Step 7), both the SNP master matrix and the SNP genotyping matrix can be found inside the “variants” directory, within which the optional downstream scripts may be executed.

![](https://user-images.githubusercontent.com/14127603/36384305-db861abe-155c-11e8-8388-02429d093c5d.jpg)

### REFERENCES
Bolger AM, Lohse M, Usadel B. Trimmomatic: A flexible trimmer for Illumina Sequence Data. Bioinformatics. 2014;30(15): 2114-2120.  

Glaubitz JC, Casstevens TM, Lu F, Harriman J, Elshire RJ, Sun Q, Buckler ES. TASSEL-GBS: A High Capacity Genotyping by Sequencing Analysis Pipeline. PLoS One. 2014; DOI: 10.1371/journal.pone.0090346.  

Li H, Durbin R. Fast and accurate short read alignment with Burrows-Wheeler Transform. Bioinformatics. 2009; 25:1754-1760.

Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer J, et al. The Sequence Alignment/Map format and SAMtools. Bioinformatics. 2009;25 (16): 2078-2079.  

Melo ATO, Bartaula R, Hale I. GBS-SNP-CROP: A reference-optional pipeline for SNP discovery and plant germplasm characterization using variable length, paired-end genotyping-by-sequencing data. BMC Bioinformatics. 2016; DOI 10.1186/s12859-016- 0879-y.  

Poland JA, Brown PJ, Sorrells ME, Jannink JL. Development of high-density genetic maps for barley and wheat using a novel two-enzyme Genotyping-by- Sequencing approach. PLoS One. 2012; doi:10.1371/journal.pone.0032253.  

Purcell S, Neale B, Todd-Brown K, Thomas L, Ferreira MAR, Bender D, et al. PLINK: a toolset for whole-genome association and population-based linkage analysis. American Journal of Human Genetics. 2007;81(3):559-575.  

R Development Core Team. R: a language and environment for statistical computing. R Foundation for Statistical Computing. 2013.  

Rognes T, Flouri T, Nichols B, Quince C, Mahé F. (2016) VSEARCH: a versatile open source tool for metagenomics. PeerJ 4:e2584. doi: 10.7717/peerj.2584

Zhang J, Kobert K, Flouri T, Stamatakis A. PEAR: a fast and accurate Illumina Paired-End reAd mergeR. Bioinformatics. 2014;30(5):614-20.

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