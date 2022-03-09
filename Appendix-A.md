### BARCODE-ID file example

The Barcode-ID file is a simple tab-delimited text file required by GBS-SNP-CROP for the purpose of associating barcodes with genotype names in Stage 1. This file also allows users to specify which individual(s) from the target population are to be used for building the Mock Reference in Stage 2.
  
The file structure is simple. It consists of three tab-delimited fields per line (i.e. three columns), with one line needed for each unique genotype/barcode combination in the population. The first field (column) contains the 6-10 bp barcode sequences, or indices; the second contains the genotype name associated with that barcode; and the third contains a simple flag (“YES” or “NO”) indicating whether or not the genotype is to be used to build the Mock Reference (Stage 2). The file requires no header.

**Please note: If your data are already demultiplexed and you have no barcode information, don't worry! Simply enter the pipeline at Stage 2 and populate the Column 1 of the Barcode-ID file with a dummy string (e.g. AAAAAA). After Stage 1, Column 1 of the Barcode-ID file is not used. See [FAQs](https://github.com/halelab/GBS-SNP-CROP/wiki/Frequently-Asked-Questions-(FAQs)).**

An example of the appearance of a Barcode_ID file in Excel:

|Barcode|Genotype name| Used for building the Mock Reference?|
|:---:|:---:|:---:|
|TGACGCCA|Lib1_01|YES|
|CAGATA|Lib1_02|YES|
|GAAGTG|Lib2_05|YES|
|TAGCGGAT|Lib3_10|NO|
|TATTCGCAT|Lib3_11|YES|

The final file, saved without a header as a tab-delimited text file:  

TGACGCCA Lib1_01 YES  
CAGATA Lib1_02 YES   
GAAGTG Lib2_05 YES  
TAGCGGAT Lib3_10 NO  
TATTCGCAT Lib3_11 YES

As discussed in Melo et al. (2016), in practice users starting with raw sequence data should complete Stage 1 of the pipeline to decide, based on the number of recovered reads per genotype, which individual(s) to use to build the Mock Reference. After making this decision, the user will modify Column 3 of the Barcode-ID file before proceeding to Stage 2 of GBS-SNP-CROP. In other words, during Stage 1 users can simply initialize Column 3 with all "YES" flags and then simply update the “YES/NO” column before proceeding to Stage 2, using the results of Stage 1 to decide how many and which genotypes to use for building the Mock Reference.

**Please note: If you are using a reference genome and have no need to build a Mock Reference, you will skip Stage 2 altogether. In that case, Column 3 of the Barcode-ID file is never read so it makes no difference how you code the genotypes (YES or NO).**
  