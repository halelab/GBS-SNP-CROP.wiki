# GBS SNP Calling Reference Optional Pipeline (GBS-SNP-CROP) User Manual

> Authors: Arthur T. O. Melo, Radhika Bartaula and Iago Hale

> Department of Biological Science, University of New Hampshire, Durham, NH, USA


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

On the following page is a schematic of the workflow, with inputs and outputs indicated for each step (arrow). Red steps (1, 3, 4, and 7) are executed via custom Perl scripts, while blue steps (2 and 5) call upon familiar bioinformatic tools.
![GBS-SNP-CROP workflow ](https://cloud.githubusercontent.com/assets/14127603/14888887/49c522e6-0d2a-11e6-8f50-77786343c2f9.png)

## STAGE 1. PROCESS THE RAW GBS DATA
### Step 1: Parsing the raw reads
**Perl script: GBS-SNP-CROP-1.pl**
***
**Flags : Explanation** (*all required*)

-**d**: Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)

-**b**: Barcode-ID file name (.txt file). See Appendix A

-**fq**: FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq.gz

-**s**: Start number of FASTQ files (numeric). Ex: FileNameSeed_R1_00***1***.fastq.gz 

-**e**: End number of FASTQ files (numeric). Ex: FileNameSeed_R1_0***34***.fastq.gz

-**enz1**: Enzyme 1 restriction site residue sequence (string). Ex: ***TGCA*** (PstI)

-**enz2**: Enzyme 2 restriction site residue sequence (string). Ex: ***CGG*** (MspI)
***

* Parsing ***P***aired-***E***nd (PE) reads:

**UNIX command example:**

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-1.pl -d PE -b barcodesID.txt -fq FileNameSeed -s 1 -e 34 -enz1 TGCA -enz2 CGG 
```
**FASTQ file naming convention:**

*FileNameSeed*_R1_001.fastq.gz *FileNameSeed*_R1_002.fastq.gz 

*FileNameSeed*_R2_001.fastq.gz *FileNameSeed*_R2_002.fastq.gz 

*FileNameSeed*_R1_003.fastq.gz *FileNameSeed*_R2_003.fastq.gz

etc...

**Inputs:**

-CASAVA-generated paired-end (R1, R2) files (.fastq.tar.gz) 

-Barcode-ID file (.txt)

**Outputs:**

Output files are placed in the following four directories:

./parsed: Parsed paired-end fastq files, with barcode-annotated headers.
 
./singles: Parsed, unpaired R1 reads, with barcode-annotated headers.

./summaries: Text files containing parsing summary information.

./distribs: Text files containing read length distribution summaries.


* Parsing ***S***ingle-***E***nd (SE) reads:

**UNIX command example:**
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-1.pl -d SE -b barcodesID.txt -fq FileNameSeed -s 1 -e 34 -enz1 TGCA -enz2 CGG 
```

**FASTQ file naming convention:**

*FileNameSeed*_R1_001.fastq.gz 

*FileNameSeed*_R1_002.fastq.gz 

*FileNameSeed*_R1_003.fastq.gz 

etc ...

**Inputs:**

-CASAVA-generated single-end (R1) files (.fastq.tar.gz) 

-Barcode-ID file (.txt)

**Outputs:**

Output files are placed in the following three directories:

./parsed: Parsed single-end fastq files, with barcode-annotated headers.
 
./summaries: Text files containing parsing summary information.

./distribs: Text files containing read length distribution summaries.

* **Details:**

The code associated with Step 1 is compatible with Illumina1.8+ sequencing data, where the input files are assumed to be CASAVA-processed, compressed (*.gz) FASTQ files, either paired-end (i.e. R1 and R2) or single-end (i.e. R1). As per the protocol developed by Poland et al. (2012), these FASTQ files are assumed to contain multiplexed reads from a barcoded library of genotypes. To execute this stage of the pipeline, an auxiliary text file is required that associates each barcode with its corresponding genotype ID (see example "Barcode-ID" file in Appendix A). The script for Step 1 processes the raw reads in a relatively standard manner, beginning by searching the R1 read for a high-confidence barcode sequence (i.e. no more than one mismatch, relative to the provided list of barcodes) immediately preceding the expected cut site remnant of the less frequent cutter. If both barcode and cut site are found, they are trimmed from the read, the barcode is appended to the R1 read headers (and the R2 read headers, for PE data), and the annotated read(s) are retained for further processing. This first parsing script then searches for the 3'-ends of the GBS fragment, indicated by the in-line presence of the Illumina common adapter, coupled with the appropriate cut site residue. If found, the reads are truncated appropriately. Finally, all reads consisting of a majority of uncalled bases (i.e. N’s) are discarded.


### Step 2: Trim based on quality and adaptors
**Perl script: GBS-SNP-CROP-2.pl**

***
**Flags : Explanation** (*all required*)

-**d**: Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)

-**fq**: FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq.gz

-**t**: Number of threads used by Trimmomatic (numeric)

-**ph**: Trimmomatic Phred scale: 33 or 64 (numeric)

-**-ad**: Trimmomatic ILLUMINACLIP adaptor (string). Ex: ***TrueSeq2-PE.fa:2:30:10***

-**l**: Trimmomatic LEADING parameter value (numeric)

-***sl***: Trimmomatic SLIDINGWINDOW parameter values (colon-separated numeric) 

-***tr***: Trimmomatic TRAILING parameter value (numeric)

-***m***: Trimmomatic MINLEN parameter value (numeric)
***

* Trimming ***P***aired-***E***nd (PE) reads:

**UNIX command example:**

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d PE -fq FileNameSeed -t 10 -ph 33 -ad TrueSeq3-PE.fq:2:30:10 -l 30 -sl 4:30 -tr 30 -m 32
```

If you do not wish to use some of the above parameters, simply set them to zero. For example, you can skip the use of "ILLUMINACLIP" Trimmomatic option by setting -ad 0, once the step 1 already searched by Illumina common adapter, trimming it.

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d PE -fq FileNameSeed -t 10 -ph 33 -ad 0 -l 30 -sl 4:30 -tr 30 -m 32
```

So, before run the GBS-SNP-CROP-2.pl, please check for remains of sequencing adapters in your reads.  

**Inputs:**

-Parsed PE read file pairs (.fastq), created in Step 1.

**Outputs:**

-One pair (R1, R2) of files containing all high quality, parsed PE reads (.fastq) 
-One file containing all parsed R1 singletons (.fastq)

Output filename example:

*FileNameSeed*_PE_R1parsed.fastq *FileNameSeed*_PE_R2parsed.fastq
 
*FileNameSeed*_SE_R1parsed.fastq *FileNameSeed*_SE_R2parsed.fastq

* Trimming ***S***ingle-***E***nd (SE) reads:

**UNIX command example:**

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d SE -fq FileNameSeed -t 10 -ph 33 -ad TrueSeq3-SE.fq:2:30:10 -l 30 -sl 4:30 -tr 30 -m 32
```

**Inputs:**

-Parsed SE read file pairs (.fastq), created in Step 1.

**Outputs:**

-One file containing all high quality, parsed SE reads (.fastq) 

Output filename example:

*FileNameSeed*_SE_R1parsed.fastq 

**Requirements:**

-Java 7 or higher

-Trimmomatic (Bolger et al., 2014)

* **Details:**

Trimmomatic performs a variety of useful trimming tasks for Illumina data, of which only a subset are called upon by GBS-SNP-CROP. What follows is a description of the parameters provided to Trimmomatic via the command line:
-ILLUMINACLIP: Cut adapter and other illumina-specific sequences from the read.
-LEADING: Trim bases from the beginning of a read, if below the specified quality threshold.
-SLIDINGWINDOW: Scan the read with a sliding window and truncate once the average quality within the window falls below the specified threshold.
-TRAILING: Trim bases from the end of a read, if below the specified quality threshold.
-MINLEN: Cull a trimmed read entirely if its length is below a specified minimum.
More information about Trimmomatic, including detailed descriptions of parameters, can be found at [http://www.usadellab.org/cms/?page=trimmomatic][1]
Please note that users may use read-cleaning bioinformatics tools other than those specified in the Steps 1 and 2 above. In that situation, we encourage users to concatenate all surviving R1 reads into a single FASTQ file per library/lane, and the same for the corresponding R2 reads (for PE data), because Step 3 (Demultiplex) requires this arrangement.

### Step 3: Demultiplex
**Perl script: GBS-SNP-CROP-3.pl**

***
**Flags : Explanation** (*all required*)

-**d**: Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)

-**b**: Barcode-ID file name (.txt file). See Appendix A

-**fq**: FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq.gz
***

* Demultiplexing ***P***aired-***E***nd (PE) reads:

**UNIX command example:**

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d PE -b barcodesID.txt -fq FileNameSeed
```

**Inputs:**

-One pair (R1, R2) of high-quality files (.fastq) per library, created in Step 2.

-Barcode-ID file (.txt)

**Outputs:**
-One pair (R1, R2) of high-quality files (.fastq) per genotype, with all reads associated with that genotype placed inside a daughter directory named ./demultiplexed

Output filename example: 
*TaxaName1*.R1.fastq *TaxaName1*.R2.fastq

*TaxaName2*.R1.fastq * TaxaName2*.R2.fastq

*TaxaName3*.R1.fastq *TaxaName3*.R2.fastq

etc...

* Demultiplexing ***S***ingle-***E***nd (SE) reads:

**UNIX command example:**

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d SE -b barcodesID.txt -fq FileNameSeed
```

**Inputs:**

-One high-quality R1 file (.fastq) per library, created in Step 2.

-Barcode-ID file (.txt)

**Outputs:**
-One high-quality R1 file (.fastq) per genotype, with all reads associated with that genotype placed inside a daughter directory named ./demultiplexed

Output filename example: 
*TaxaName1*.R1.fastq 

*TaxaName2*.R1.fastq 

*TaxaName3*.R1.fastq 

etc... 
 
* **Details:**

For PE data, this script creates a pair of FASTQ files (R1 and R2) containing high- quality reads for each genotype. For SE data, it creates one such file (R1 only) for each genotype. Specifically, the script processes each entry of the high quality output files from Step 2, searches for the barcode appended to each header, and writes the reads for each index to its own genotype-specific FASTQ file. The final output from this step is a separate FASTQ file (or pair of files, for PE data) for each genotype, containing all reads associated with that genotype, and featuring the genotype's ID in the filename.


## STAGE 2. BUILD THE MOCK REFERENCE

### Step 4: Cluster reads and assemble the Mock Reference
**Perl script: GBS-SNP-CROP-4.pl**

***
**Flags : Explanation** (*all required*)






[1]:http://www.usadellab.org/cms/?page=trimmomatic