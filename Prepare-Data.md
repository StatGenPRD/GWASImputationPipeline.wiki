There are two Makefiles that automate preparing assayed genotype data for imputation. The [first](#QC) QCs the data and the [second](#resolve) resolves it to the appropriate format and contents.

**Terminology** - Throughout this documentation, "target" means the (initially unphased) genotype data for subjects of interest, typically assayed using a genotyping array and with phenotype data available.  "Reference" means the phased haplotypes, with denser genotyping than the target, typically from a sequencing project such as the 1000 Genomes Project. 

Firstly, the assayed genotype data must be in PLINK binary (.bed/.bim/.fam) format. Ideally, the subject identifiers within the plink files should be USUBJIDs. It is recommended that for all imputed genotype data, subjects are identified by their USUBJID identifiers. Converting other identifier schemes to USUBJID at this stage will help enormously if you ever need to track individual subject data through the workflow. In PLINK filesets, both the first "FID" and second "IID" identifiers should be set to the subject USUBJID. The USUBJID should be a trial identifier (the STUDYID), followed by a period, followed by a seven digit (zero padded) subject identifier (the SUBJID). 

Because PLINK is used for several of the genotype data handling steps, all markers and all subjects must have unique names (specifically the 2nd column of .bim file, the 1+2 columns of .fam file).

**Note** non-standard characters in either subject identifiers (e.g. USUBJID), or genetic variant names, may cause problems. Because this workflow makes use of a number of other programs (some of which are only available as precompiled binaries) to manipulate or analyse the genotype data, it is not possible to precisely define 'non-standard' characters. A conservative recommendation is that subject identifers use only [A-Za-z0-9.] and that genetic variant names use only [A-Za-z0-9]. There is a known (and hard-to-work-around) issue with forward slash '/' in subject identifers, which cause KING to misread the .fam file, causing fatal errors or (worse) silently producing incorrect results.  The dash/hyphen character in genetic variant names does not seem to cause any problems.


# <a name="QC">gwas-qc-Makefile</a>
##Marker and subject QC exclusions
Prior to starting genotype imputation, both marker and subject QC exclusions should be applied, using similar procedures as used for a standard GWASs.

For marker exclusions, this QC can be quite aggressive. At least for common variants, it is typically better to exclude a doubtful marker from the target genotypes and for it to then be imputed (usually with reasonable accuracy), rather than to include a doubtful marker in the target genotypes and for it to adversely affect imputation for nearby markers. You should always remove markers that are monomorphic in the target genotypes, because correctly called monomorphic markers provide very little useful information during imputation, but incorrect monomorphic calls caused by assay failure can adversely affect imputation for nearby markers.

The gwas-qc-Makefile automatically applies PLINK filters to exclude markers with >2% missing data, Hardy-Weinberg P<10-7, or MAF<10-6 (This MAF filter should only exclude monomorphic SNPs for any reasonable sample size).

### <a name="HW">Hardy-Weinberg<a>
By default, the Makefile expects files containing the subject identifiers for two ancestry groups (in the format required by PLINK --keep) in the "phenotypes" directory. Name these files "EUR.subjects" (non-Hispanic white European) and "ASN.subjects" (East- or South-East Asian). If you wish to use different group(s) of ancestry, specify as such in the [SUBGROUPS](#subgroups) variable when running. If you wish to perform Hardy-Weinberg tests without regard to ancestry (not recommended), you can set SUBGROUPS=ALL and the file phenotypes/ALL.subjects will be generated automatically.

These subgroups are used to remove markers out of HWE and thus it is important they are homogeneous and of sufficient size. For example, if your dataset contains 450 subjects, 400 are EUR and the remaining 50 are split between ASN and some other groups, then only specify SUBGROUPS=EUR here (it is ok to have the ASN and other .subject files in the phenotypes directory, they will be ignored).

For subject exclusions it is best to be permissive. This is because subjects can easily be excluded at a later stage during association analysis, but it may be computationally very expensive to re-run genotype imputation if it was decided to include more subjects.

##Running
The Makefile can be executed like
```
STUDY=genotypes/root HGVERSION=19 make SUBGROUPS="EUR ASN" -e -j --file=$GXAPPI/gwas-qc-Makefile
```
where
* STUDY=genotypes/root is the local path to the root of the plink binary dataset
* HGVERSION=19 specifies which genome for exclusion of the MHC region during PCA calculation
* <a name="subgroups">SUBGROUPS</a>="EUR ASN" optionally specifies to filter [Hardy-Weinberg](#HW) failures in either the EUR or ASN populations
* -e specifies to read these variables from the environment and override the default values specified in the Makefile
* -j
* --file=$GXAPPI/gwas-qc-Makefile is the path to the Makefile

##Results
If the Makefile runs successfully, it will produce:
* genotypes/root-pca.eigenvec -- results of PCA
* genotypes/root-make-grm.grm.bin [and .N.bin and .id] -- relatedness matrix used for the PCA 
* genotypes/root-remove2 [and .remove2.reason] -- subject exclusions to consider before associaton analyses
* genotypes/root-kinship.kin0 -- results of KING kinship test
* genotypes/root-clean3[.bed|.bim|.fam] -- The QCed data in a PLINK binary fileset


# <a name="resolve">imputation-Makefile</a>