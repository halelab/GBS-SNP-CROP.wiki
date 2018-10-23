**Approach**

By combining the GBS-SNP-CROP-8.pl with an R script (PloidyVisualizer.R) and following an approach described by Yoshida et al. (2013), it is possible to infer the ploidy of an individual on the basis of the distribution of allele depth ratios across all putative heterozygous loci. For a diploid (2x) accession, this distribution should exhibit a single mode at 0.5. For a triploid (3x), there should be two modes, at 0.33 and 0.67; for a tetraploid (4x), three modes, at 0.25, 0.5 and 0.75 (middle); and so on, up to hexaploids (bottom) and beyond. Distributions of allele depth ratios at heterozygous loci permit inference of the ploidy status of diploid (A), tetraploid (B), and hexaploid (C) Actinidia individuals, in agreement with flow cytometry results (see Melo et al., 2017):

![](https://github.com/halelab/GBS-SNP-CROP/blob/master/images/Ploidy.png)


Users of GBS-SNP-CROP can easily apply this visual strategy of ploidy inference to their own populations by specifying the *HetFreq* option of the `-formats` flag when calling Script 8 (GBS-SNP-CROP-8.pl). For example:  

`perl GBS-SNP-CROP-8.pl -in GSC.GenoMatrix.txt -out GSC -b BarcodeID.txt -formats HetFreq`  

When the *HetFreq* option is specified, Script 8 converts the final GBS-SNP-CROP genotyping matrix into a matrix of allele depth ratios at all heterozygous loci. Specifically, for each heterozygous genotype call, the allele depth ratio (ADR) is calculated as:

ADR = depth of primary allele / (depth of primary allele + depth of secondary allele)  

As part of this conversion, "NA" is printed wherever a genotypic call is missing or if the genotypic state is homozygous.  The converted matrix [GSC.HetFreq.txt](https://github.com/halelab/GBS-SNP-CROP/blob/master/PloidyVisualization/GSC.HetFreq.txt) can then be used as an input into the R script [PloidyVisualizer.R](https://github.com/halelab/GBS-SNP-CROP/blob/master/PloidyVisualization/PloidyVisualizer.R) to produce a [PDF output](https://github.com/halelab/GBS-SNP-CROP/blob/master/PloidyVisualization/PloidyVisualizerOut.pdf) containing separate distribution plots for all individuals in the population.

**References**

Melo ATO, et al. (2017) GBS-Based deconvolution of the surviving North American collection of cold-hardy kiwifruit (Actinidia spp.) germplasm. PloS ONE, 12(1): 1-21.  

Yoshida K, et al. (2013) The rise and fall of the Phytophthora infestans lineage that triggered the Irish potato famine. eLIFE. 2:e00731.
