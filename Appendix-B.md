### APPENDIX B: Suggested parameter values for Script 7, based on ploidy scenarios and confidence considerations

Various user-defined parameters within Script 7 of the GBS-SNP-CROP workflow should be adjusted depending on the ploidy of the species under study (i.e. the number of independent copies of a SNP locus in the genome) and the desired level of error control of the user. The following rationale and the summary table at the end of this Additional file are intended to guide users in their selection of these values:
  
* **```–mnHoDepth0```** and **```–mnHoDepth1```**:  

Assuming random (i.e. non-biased) allele sampling during GBS library preparation and sequencing, the maximum probability for any given heterozygous locus that a sequenced GBS fragment will capture the primary allele is:

*P(sequencing the primary allele) = (p − 1) / p*

where p is the ploidy of the species (i.e. p = 2 for a diploid, 4 for a tetraploid, 6 for a hexaploid, etc.). The probability that the primary allele will be sampled d (for depth) independent times is therefore:

*P(sequencing the primary allele d times) = ((p − 1) / p)^d*

Thus the probability that the alternate allele will be sampled at least once over d independent samples is:

*P(sequencing the alternate allele at least once in d samples) = 1 − ((p − 1) / p)^d*

For any single genotype call (i.e. for any single SNP-accession combination), it reasonable that a user would want this probability of detecting the alternate allele, if it exists, to be at least 95%. For the tetraploid case (p = 4), if one wishes to call a homozygote with at 95% confidence, this requirement dictates a minimum read depth of at least:

*dmin = ln(1 − 0.95) / ln((p - 1) / p)*  
*dmin = ln(1 − 0.95) / ln(0.75)*   
*dmin = 10.4 ~ 11*

Calculated in this way, this minimum depth required for calling homozygotes should be considered an absolute minimum because it controls error only in the case of a single genotypic call, whereas actual GBS datasets may require >106 such calls, if not more. To control error across the entire set of such calls (i.e. to permit, say, only 1 erroneous homozygote declaration in 106 calls), the minimum required depth increases significantly:

*dmin = ln (10^6) / ln (0.75) = 48* 

Which values are chosen for homozygote depth thresholds depends both on ploidy as well as on the user's attitude toward error control. For this manuscript (48 accessions of 4x kiwiberry), we set **```–mnHoDepth```** = 11 to call homozygotes in the absence of any reads of the alternative (i.e. secondary) allele but used the higher threshold (**```-mnHoDepth1```** = 48), commensurate with the size of our dataset, when calling a homozygote in the presence of a single read of the alternate allele, such higher error control being needed to dismiss this single read as an error.  

* **```-mnAlleleRatio```**:

At low read depth (e.g. the dmin = 11 case above), the minimum acceptable ratio of the depth of the secondary (2°) allele to that of the primary (1°) allele (**```-mnAlleleRatio```**) can be inferred directly, namely:

*2°:1°min = 1 / (dmin - 1)*
*2°:1°min = 1 / 10*
*2°:1°min = 0.1*

Simulations indicate that this cutoff ratio increases in value as overall read depth increases (e.g. for a tetraploid, this value increases to 0.25 [95% confidence] for a read depth of 200); therefore, the calculated value above should once again be considered an absolute minimum for users of this pipeline.

* **```-altStrength```**:

Another parameter with clear ploidy dependency is **```-altStrength```**, the minimum required proportion of secondary reads to all non-primary reads [i.e. 2° allele depth / (2° + 3° + 4° depths)]. In the tetraploid case, assuming an acceptable minimum 0.1 allele depth ratio as calculated above and an upper boundary on sequencing error of 10 errors per kbp [39,40], the suggested minimum value of **```-altStrength```** = 0.1 / (0.1 + 0.01) = 0.9.

With the above rationale and description as a guide, users will hopefully find the following table useful as a rough guide in setting appropriate values for GBS-SNP-CROP Script 7 parameters, based on their study and objectives:

![](https://cloud.githubusercontent.com/assets/14127603/14918422/d7880bda-0df1-11e6-86e6-fb27f0af02cd.png)