### APPENDIX A: BARCODE-ID file example

The Barcode-ID file is a simple tab-delimited text file required by GBS-SNP-CROP for the purpose of associating barcodes with genotype names. This file also allows users to specify which individual(s) from the target population are to be used for building the Mock Reference.  
The file itself contains only three tab-delimited fields per line (i.e. three columns), with one line needed for each unique genotype/barcode combination in the population. The first field (column) contains the 6-10 bp barcode sequences, or index; the second contains the genotype name associated with that barcode; and the third contains a simple flag ( “YES” or “NO”) indicating whether or not the genotype is to be used to build the Mock Reference. The file requires no header. Example of the appearance of the file in Excel:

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

As discussed in the accompanying manuscript (Melo et al., 2016), users will need to complete Stage 1 of the pipeline to decide, based on the number of recovered reads per genotype, which individual(s) should be used to build the Mock Reference. In this situation, users should modify column 3 of the Barcode-ID file before running Step 4 of GBS-SNP- CROP. In other words, users can initialize column 3 with all "YES" flags in Stage 1 of the pipeline and then simply update the “YES/NO” column before Stage 2, using the result of Stage 1 to decide how many and which genotypes to use for building the Mock Reference.
  