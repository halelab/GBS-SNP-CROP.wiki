If you run into any issues or encounter any error, please first check your barcode ID file for empty characters or blank spaces and verify that it was saved as a tab-delimited file.

**1. My GBS data was prepared using only one restriction enzyme (RE). How can I run GBS-SNP-CROP?**   
Simple: Just use the same RE site residue sequence in both flags for Step 1 (e.g. **`-enz1`** TGCA **`-enz2`** TGCA).

**2. Can the script for Step 1 recognize the wobble bases in the RE site residue?**   
No, but there's an easy workaround. A wobble base means that one nucleotide of the RE site can assume any value within the IUPAC nucleotide code. For example, a RE site of CWGC means both CAGC and CTGC (i.e. W = A or T). An easy way to deal with such a situation is to run Script 1 twice, using the two different versions of the RE site residue (i.e. CTGC and CAGC) and then concatenate the outputs. When you do this, be sure to rename the output from the first run so that it is not overwritten by the second (or execute the two runs in two different folders). After merging the outputs, you can move as usual to Step 2.

**3. I have data from different sequencing runs that use the same set of barcodes, meaning more than one genotype is associated with a given barcode. How should I proceed?**   
GBS-SNP-CROP does not accept duplicate barcodes within the same library, but again there's a workaround. In such a case, Stage 1 from GBS-SNP-CROP (i.e. Steps 1, 2, and 3) should be run separately for each library/lane. To do this, you will need to create a separate barcodeID file for each library/lane. To move forward (Step 4 and beyond), you will then create a combined barcodeID file with a dummy string/barcode placeholder (e.g. AAAAAA) in the first column and the full set of genotypes you wish to parse in the second column. For example:  
 
AAAAAA  geno1   NO  
AAAAAA	geno2	YES   
AAAAAA	geno3	NO   
AAAAAA	geno4	NO   

The barcode sequences in the first column of the barcode ID file is used exclusively in Stage 1; all subsequent analyses are based on genotype names (second column).

**4. I am starting with data that has already been demultiplexed data, and I do not have the previous barcode information. Can I start at Stage 2 of GBS-SNP-CROP? How should I create my barcode ID file?**
No problem! The barcode sequences in the first column of the barcodeID file is used exclusively in Stage 1; all subsequent analyses are based on genotype names (second column). So, as explained in FAQ #3 above, you can simply create a barcodeID file with a non-redundant set of dummy strings/barcodes (e.g. AAAAA, AAAAB, AAAAC, ..., ZZZZZ) in the first column and the full set of genotypes you wish to parse in the second column. For example:

AAAAAA	geno1	NO   
AAAAAA	geno2	YES   
AAAAAA	geno3	NO   
AAAAAA	geno4	NO   
