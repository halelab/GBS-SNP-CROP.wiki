# UNDER CONSTRUCTION...please see the [User Manual][1] from the original page 

# GBS SNP Calling Reference Optional Pipeline (GBS-SNP-CROP) User Manual
  
> Authors: Arthur T. O. Melo, Radhika Bartaula and Iago Hale.  
> Department of Biological Science, University of New Hampshire, Durham, NH, USA
⋅⋅⋅  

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

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
| -**d**|Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)|
|-**b**|Barcode-ID file name (.txt file). See Appendix A|
|-**fq**|FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq.gz|
|-**s**|Start number of FASTQ files (numeric). Ex: FileNameSeed_R1_00***1***.fastq.gz| 
|-**e**|End number of FASTQ files (numeric). Ex: FileNameSeed_R1_0***34***.fastq.gz|
|-**enz1**| Enzyme 1 restriction site residue sequence (string). Ex: ***TGCA*** (PstI)|
|-**enz2**| Enzyme 2 restriction site residue sequence (string). Ex: ***CGG*** (MspI)|

* Parsing ***P***aired-***E***nd (PE) reads:

**UNIX command example:**  
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-1.pl -d PE -b barcodesID.txt -fq FileNameSeed -s 1 -e 34 -enz1 TGCA -enz2 CGG 
```

**FASTQ file naming convention:**  
***FileNameSeed***_R1_001.fastq.gz ***FileNameSeed***_R2_001.fastq.gz  
***FileNameSeed***_R1_002.fastq.gz ***FileNameSeed***_R2_002.fastq.gz  
***FileNameSeed***_R1_003.fastq.gz ***FileNameSeed***_R2_003.fastq.gz  
etc...

**Inputs:**  
CASAVA-generated paired-end (R1, R2) files (.fastq.tar.gz);  
Barcode-ID file (.txt).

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
***FileNameSeed***_R1_001.fastq.gz  
***FileNameSeed***_R1_002.fastq.gz  
***FileNameSeed***_R1_003.fastq.gz  
etc ...

**Inputs:**  
-CASAVA-generated single-end (R1) files (.fastq.tar.gz);  
-Barcode-ID file (.txt).

**Outputs:**  
-Output files are placed in the following three directories:  
./parsed: Parsed single-end fastq files, with barcode-annotated headers.  
./summaries: Text files containing parsing summary information.  
./distribs: Text files containing read length distribution summaries.

**Details:**  
The code associated with Step 1 is compatible with Illumina1.8+ sequencing data, where the input files are assumed to be CASAVA-processed, compressed (*.gz) FASTQ files, either paired-end (i.e. R1 and R2) or single-end (i.e. R1). As per the protocol developed by Poland et al. (2012), these FASTQ files are assumed to contain multiplexed reads from a barcoded library of genotypes. To execute this stage of the pipeline, an auxiliary text file is required that associates each barcode with its corresponding genotype ID (see example "Barcode-ID" file in Appendix A). The script for Step 1 processes the raw reads in a relatively standard manner, beginning by searching the R1 read for a high-confidence barcode sequence (i.e. no more than one mismatch, relative to the provided list of barcodes) immediately preceding the expected cut site remnant of the less frequent cutter. If both barcode and cut site are found, they are trimmed from the read, the barcode is appended to the R1 read headers (and the R2 read headers, for PE data), and the annotated read(s) are retained for further processing. This first parsing script then searches for the 3'-ends of the GBS fragment, indicated by the in-line presence of the Illumina common adapter, coupled with the appropriate cut site residue. If found, the reads are truncated appropriately. Finally, all reads consisting of a majority of uncalled bases (i.e. N’s) are discarded.

### Step 2: Trim based on quality and adaptors
**Perl script: GBS-SNP-CROP-2.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|-**d**|Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)|
|-**fq**|FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq.gz|
|-**t**|Number of threads used by Trimmomatic (numeric)|
|-**ph**|Trimmomatic Phred scale: 33 or 64 (numeric)|
|-**ad**|Trimmomatic ILLUMINACLIP adaptor (string). Ex: ***TrueSeq2-PE.fa:2:30:10***|
|-**l**|Trimmomatic LEADING parameter value (numeric)|
|-**sl**|Trimmomatic SLIDINGWINDOW parameter values (colon-separated numeric)| 
|-**tr**|Trimmomatic TRAILING parameter value (numeric)|
|-**m**|Trimmomatic MINLEN parameter value (numeric)|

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
-One pair (R1, R2) of files containing all high quality, parsed PE reads (.fastq);   
-One file containing all parsed R1 singletons (.fastq).  
-Output filename example:  
***FileNameSeed***_PE_R1parsed.fastq ***FileNameSeed***_PE_R2parsed.fastq  
***FileNameSeed***_SE_R1parsed.fastq ***FileNameSeed***_SE_R2parsed.fastq

* Trimming ***S***ingle-***E***nd (SE) reads:

**UNIX command example:**
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-2.pl -d SE -fq FileNameSeed -t 10 -ph 33 -ad TrueSeq3-SE.fq:2:30:10 -l 30 -sl 4:30 -tr 30 -m 32
```

**Inputs:**  
-Parsed SE read file pairs (.fastq), created in Step 1.

**Outputs:**  
-One file containing all high quality, parsed SE reads (.fastq).  
-Output filename example:  
***FileNameSeed***_SE_R1parsed.fastq 

**Requirements:**  
-[Java 7][2] or higher  
-[Trimmomatic][3] (Bolger et al., 2014)

**Details:**  
Trimmomatic performs a variety of useful trimming tasks for Illumina data, of which only a subset are called upon by GBS-SNP-CROP. What follows is a description of the parameters provided to Trimmomatic via the command line:
-ILLUMINACLIP: Cut adapter and other illumina-specific sequences from the read.
-LEADING: Trim bases from the beginning of a read, if below the specified quality threshold.
-SLIDINGWINDOW: Scan the read with a sliding window and truncate once the average quality within the window falls below the specified threshold.
-TRAILING: Trim bases from the end of a read, if below the specified quality threshold.
-MINLEN: Cull a trimmed read entirely if its length is below a specified minimum.
More information about Trimmomatic, including detailed descriptions of parameters, can be found at [http://www.usadellab.org/cms/?page=trimmomatic][3]
Please note that users may use read-cleaning bioinformatics tools other than those specified in the Steps 1 and 2 above. In that situation, we encourage users to concatenate all surviving R1 reads into a single FASTQ file per library/lane, and the same for the corresponding R2 reads (for PE data), because Step 3 (Demultiplex) requires this arrangement.

### Step 3: Demultiplex
**Perl script: GBS-SNP-CROP-3.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|-**d**|Data type (string). Ex: ***PE*** (***P***aired-***E***nd) or ***SE*** (***S***ingle-***E***nd)|
|-**b**|Barcode-ID file name (.txt file). See Appendix A|
|-**fq**|FASTQ file name seed (string). Ex: ***FileNameSeed***_R1_001.fastq.gz|

* Demultiplexing ***P***aired-***E***nd (PE) reads:

**UNIX command example:**
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-3.pl -d PE -b barcodesID.txt -fq FileNameSeed
```

**Inputs:**  
-One pair (R1, R2) of high-quality files (.fastq) per library, created in Step 2;  
-Barcode-ID file (.txt)

**Outputs:**  
-One pair (R1, R2) of high-quality files (.fastq) per genotype, with all reads associated with that genotype placed inside a daughter directory named ./demultiplexed.  
-Output filename example:  
***TaxaName1***.R1.fastq ***TaxaName1***.R2.fastq  
***TaxaName2***.R1.fastq ***TaxaName2***.R2.fastq  
***TaxaName3***.R1.fastq ***TaxaName3***.R2.fastq  
etc...

* Demultiplexing ***S***ingle-***E***nd (SE) reads:

**UNIX command example:**
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-3.pl -d SE -b barcodesID.txt -fq FileNameSeed
```

**Inputs:**  
-One high-quality R1 file (.fastq) per library, created in Step 2;  
-Barcode-ID file (.txt).

**Outputs:**  
-One high-quality R1 file (.fastq) per genotype, with all reads associated with that genotype placed inside a daughter directory named ./demultiplexed.  
Output filename example:   
***TaxaName1***.R1.fastq  
***TaxaName2***.R1.fastq  
***TaxaName3***.R1.fastq  
etc... 
 
**Details:**  
For PE data, this script creates a pair of FASTQ files (R1 and R2) containing high- quality reads for each genotype. For SE data, it creates one such file (R1 only) for each genotype. Specifically, the script processes each entry of the high quality output files from Step 2, searches for the barcode appended to each header, and writes the reads for each index to its own genotype-specific FASTQ file. The final output from this step is a separate FASTQ file (or pair of files, for PE data) for each genotype, containing all reads associated with that genotype, and featuring the genotype's ID in the filename.

## STAGE 2. BUILD THE MOCK REFERENCE

### Step 4: Cluster reads and assemble the Mock Reference
**Perl script: GBS-SNP-CROP-4.pl**

**Arguments (*all required*):**

|Flags|Explanation|
|---|---|
|-**d**|Data type (string). Ex: ***PE*** (***P***aired-End) or ***SE*** (***S***ingle-End)|
|-**b**|Barcode-ID file name (.txt file). See Appendix A|
|-**rl**|Raw GBS read lengths (numeric). Ex: ***100*** bp, ***150*** bp|
|-**pl**|Minimum length required after merging to retain read (numeric)| 
|-**p**|p-value for PEAR (Zhang et al. 2014) (numeric)|
|-**id**|Nucleotide identity value required for USEARCH read clustering (numeric)|
|-**t**|Number of threads dedicated to USEARCH clustering (Edgar, 2010) (numeric)|
|-**MR**| Mock Reference name (string)|

* ***P***aired-***E***nd (PE) reads:

**UNIX command example:**
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-4.pl -d PE -b barcodesID.txt -rl 150 -pl 32 -p 0.01 -id 0.93 -t 10 -MR MockRefName
```

**Inputs:**  
-Genotype-specific high quality PE files (.fastq), created in Step 3;  
-Barcode-ID file (.txt).

**Outputs:**  
-A daughter directory named ./fastqForRef which contains the PEAR-assembled and manually-stitched FASTQ files used for building the Mock Reference;  
-A "Pear.log" file detailing the output from PEAR software (Zhang et al., 2014);  
-Two different Mock Reference FASTA files:  
*MockRefName*.MockRef_Genome.fasta (used for alignment)   
*MockRefName*.MockRef_Clusters.fasta (used for optional downstream analyses)

* ***S***ingle-***E***nd (SE) reads:

**UNIX command example:**
```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-4.pl -d SE -b barcodesID.txt -rl 150 -pl 32 -p 0.01 -id 0.93 -t 10 -MR MockRefName
```

**Inputs:**  
-Genotype-specific high-quality SE files (.fastq), created in Step 3;  
-Barcode-ID file (.txt).

**Outputs:**  
-Two different Mock Reference FASTA files:  
*MockRefName*.MockRef_Genome.fasta (used for alignment)   
*MockRefName*.MockRef_Clusters.fasta (used for optional downstream analyses)

**Requirements:**  
[PEAR][4] (Zhang et al., 2014);  
[USEARCH][5] (Edgar, 2010).

**Details:**  
If a suitable reference genome is available for the target population, one may move directly to Stage 3 of the pipeline, skipping Stage 2 entirely; although it may be worth conducting a Mock Reference analysis in any case, to complement the results of reference- based approaches. If a reference is unavailable, however, Stage 2 is necessary. In it, the parsed and quality-filtered reads from Stage 1 are used to build a GBS-specific, reduced- representation reference (Mock Reference) to enable GBS read mapping and facilitate SNP discovery.
For paired-end reads, first, the pipeline calls upon the PEAR software package to merge the processed paired-end reads into single reads spanning the full GBS fragment lengths, wherever sequence overlap is sufficient (≥ 10 bp) between the paired reads to justify merging. For each genotype designated in the Barcode-ID file to contribute to the Mock Reference assembly (see Appendix A), this step generates four different FASTQ files: An “assembled” file, containing successfully merged reads; two “unassembled” files (R1 and R2), comprised of sequentially paired R1 and R2 reads which could not be merged; and a “discarded” file, containing assembled reads that failed to pass PEAR's user-specified minimum sequence length requirement. Second, the pipeline stitches together all unmerged reads by joining pairs of sufficiently long "unassembled" R1 and R2 sequences together with an intermediate run of 20 high-quality A's, thus producing a FASTQ file of "stitched" R1+R2 reads:

@header with barcode R1 seq + AAAAAAAAAAAAAAAAAAAA + R2 seq<br>
+<br>
R1 quality + IIIIIIIIIIIIIIIIIIII + R2 quality

Representing the reduced genomic space targeted by the GBS restriction protocol, these PEAR-assembled and manually-stitched reads are then concatenated into a single FASTQ file per genotype. Third, GBS-SNP-CROP calls upon the USEARCH software package to cluster these "assembled" and "stitched" reads based on a user-specified similarity threshold, thereby producing a reduced list of non-redundant consensus sequences (centroids) that span the GBS fragment space. To accomplish this, the USEARCH clustering procedure is executed first within each selected genotype and subsequently, if more than one genotype is selected to build the Mock Reference, across all selected genotypes. It is this final list of non-redundant clusters that are linked together, end-to-end, to constitute the Mock Reference. For single-end reads, no pairing or merging is required. Instead, the single-end FASTQ file are fed directly into USEARCH to cluster the reads as described above.


## STAGE 3. MAP THE PROCESSED READS AND GENERATE STANDARDIZED ALIGNMENT FILES

### Step 5: Align with BWA-mem and processing with SAMTools
**Perl script: GBS-SNP-CROP-5.pl**

***
**Flags : Explanation** (*all required*)

-**d**: Data type (string). Ex: ***PE*** (***P***aired-End) or ***SE*** (***S***ingle-End) 

-**b**: Barcode-ID file name (.txt file). See Appendix A

-**ref**: Reference FASTA file, either Mock Reference or true reference (file)

-**Q**: Phred score base call quality (numeric) 

-**q**: Alignment quality (numeric)

-**f**: SAMtools flags controlled by small f (numeric) 

-**F**: SAMtools flags controlled by CAPS F (numeric)

-**t**: Number of threads dedicated to BWA-mem mapping (numeric)

-**Opt**: If desired, any additional options for SAMtools view (string within “quotes”)
***

* ***P***aired-***E***nd (PE) reads:

**UNIX command example:**

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-5.pl -d PE -b barcodesID.txt -ref MockRefName.MockRef_Genome.fasta -Q 30 -q 0 -f 2 -F 2308 -t 10 -Opt "-m1 -s156"
```

If you do not wish to use some of the above parameters, simply set them to zero. For example, using only the “-Q”, “-f” and “-t” parameters:

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-5.pl -d PE -b barcodesID.txt -ref MockRefName.MockRef_Genome.fasta -Q 30 -q 0 -f 2 -F 0 -t 10 -Opt 0
```

**Inputs:**

-Genotype-specific high-quality PE files (.fastq), created in Stage 1. 

-Barcode-ID file (.txt)

-Reference genome or Mock Reference [genome], created in Stage 2.

**Outputs:**

-Aligned and filtered reads (.bam)

-Sorted BAM files (.sorted.bam)

-Indexed BAM files (.sorted.bam.bai)

-Indexed reference or Mock Reference (.fasta.idx) 

-Base call alignment summary file (.mpileup)

Note: One complete set of the above output files is created for each genotype in the population.

* ***S***ingle-***E***nd (SE) reads:

**UNIX command example:**

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-5.pl -d SE -b barcodesID.txt -ref MockRefName.MockRef_Genome.fasta -Q 30 -q 0 -f 2 -F 2308 -t 10 -Opt "-m1 -s156"
```

If you do not wish to use some of the above parameters, simply set them to zero. For example, using only the “-Q”, “-f” and “-t” parameters:

```bash
perl /path-to-GBS-SNP-CROP/GBS-SNP-CROP-5.pl -d PE -b barcodesID.txt -ref MockRefName.MockRef_Genome.fasta -Q 30 -q 0 -f 2 -F 0 -t 10 -Opt 0
```

**Inputs:**

-Genotype-specific high-quality PE files (.fastq), created in Stage 1. 

-Barcode-ID file (.txt)

-Reference genome or Mock Reference [genome], created in Stage 2.

**Outputs:**

-Aligned and filtered reads (.bam)

-Sorted BAM files (.sorted.bam)

-Indexed BAM files (.sorted.bam.bai)

-Indexed reference or Mock Reference (.fasta.idx) 

-Base call alignment summary file (.mpileup)

Note: One complete set of the above output files is created for each genotype in the population.








[1]:https://github.com/halelab/GBS-SNP-CROP/blob/master/GBS-SNP-CROP-UserManual.pdf
[2]:https://www.java.com/en/
[3]:http://www.usadellab.org/cms/?page=trimmomatic
[4]:http://sco.h-its.org/exelixis/web/software/pear/
[5]:http://www.drive5.com/usearch/