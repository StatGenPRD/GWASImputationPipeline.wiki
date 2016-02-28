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
* STUDY=genotypes/root is the relative path to the root of the plink binary dataset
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
The main use of this Makefile is to automate variant (re)naming, strand flipping, and strand match checks to avoid accidentally performing computationally intensive imputation using incorrectly coordinate or strand aligned target genotypes. It is important to note that it is mostly concerned with reducing the human effort and time required and not necessarily with minimizing the computational start-to-finish wall time.

The schematic below shows the stages of the computational pipeline that is controlled by the imputation-Makefile.   The green oval represents user supplied target genotype data.  Blue, magenta, and red ovals represent the subtasks of alignment checking, pre-phasing, and imputation, respectively

![imputation-Makefile Schematic](https://github.com/StatGenPRD/GWASImputationPipeline/blob/master/imputation-Makefile.png)

**Figure 1.**  Stages of the imputation pipeline controlled by the imputation-Makefile.  Each arrow represents a stage (or "recipe" in Makefile terminology) in the imputation-Makefile.  Each oval represents a file [or set of files] that either are pre-requisites ("dependencies" in Makefile terminology) for a recipe, or are the product of a recipe, or both.  Overlapping ovals represent multiple files, one for each chromosome (with NN in the filename replaced by chromosome number 1-22).

## Obtaining consensus calls (consensus-merge.py)
If there are a large number of markers that are genotyped in duplicate (or more) on your genotyping platform, you should obtain consensus calls for each unique marker (especially relevant for the Illumina OmniExpressExome).  Consensus calls can be generated using PLINK, SVS, or using this python script, which is automatically run by this Makefile).

Although consensus calls can be obtained using a sequence of PLINK operations (extract/exclude then update-names then merge), this is an awkward procedure, and can generate incorrect results from markers genotyped three times.  Therefore a python script is provided to obtain consensus calls in a single pass.

The script takes two arguments, INROOT and OUTROOT, to which .ped and .map extensions are automatically added.  Since my python programming isn’t up to dealing directly with PLINK binary .bed/.bim/.fam filesets, this script works only with plain text .ped/.map filesets.  If you need to use the script outside the context of this Makefile, the required extra reformatting steps should hopefully not be too onerous.

The script merges each group of markers that have identical CHR and BP positions (1st and 4th columns of INROOT.map).  The merging is done by requiring perfect consensus (excluding no-calls), and otherwise a no-call is output.  This is illustrated in the following table:
 
|Input calls (multiple assays for same marker)|Output call|
|---|---|
|AG 00|AG|
|AG AA|00|
|AA AG AA|00|
|AA AA 00|AA|

The script will identify groups of markers to be merged, as long as they occur consecutively in INROOT.map and INROOT.ped. (This should always be the case if you use PLINK to convert a .bed/.bim/.fam fileset to the INROOT.ped/INROOT.map fileset). Markers that are not eligible for merging are copied verbatim into the output. For each merged marker group, the name of the first marker in the group is used in OUTROOT.map, unless a later marker name begins with (lower case) “rs”, in which case that name is used instead. The script also generates a file OUTROOT.info that gives the output marker name, chromosome and position, the list of all markers in the merged group, the total number of calls, the total number of calls agreeing with the consensus for each individual, and the frequency of mismatched calls.  You should inspect this file to identify any merged marker groups with high mismatch frequencies.

The script does not check that all markers in the output are biallelic (and as currently written it cannot check, because it processes the subjects one-at-a-time). It is therefore recommended that you map all markers to hg19 + strand, and exclude markers that cannot be mapped, before obtaining consensus calls.  Otherwise, imperfections in the Illumina array annotation mean that, at least in theory, non-biallelic markers could be output (e.g. for two input markers exm2137387 and exm2275972 on the OmniExpressExome, both mapping to chr7:117865028, with the following INROOT.ped file :
```
0001001 0001001 0 0 2 -9 C C G G
0001002 0001002 0 0 1 -9 C C G G
0001100 0001100 0 0 1 -9 C C G G
0001101 0001101 0 0 2 -9 C C 0 0
0001102 0001102 0 0 1 -9 0 0 G G
0001103 0001103 0 0 1 -9 A C 0 0
0001104 0001104 0 0 2 -9 0 0 A G
0001105 0001105 0 0 2 -9 A C A G
```
the single output marker will be triallelic, even though subject 0001105 is output as no-call). If you obtain >biallelic output in practice, you will have to use extra PLINK operations to remove the offending markers, or find a way to modify the python script.

## Resolving to 1000 Genomes Phase 1 Reference Haplotypes (imputation-alignment.py)
The imputation-liftover.py tool can be run with marker matching between target genotypes and reference haplotypes either by NAME or by CHRPOS, and either in SOFT or in HARD mode (to control allele/strand matching). Both these options must be specified. The combinations most likely to be useful are CHRPOS SOFT, for target genotypes already mapped to the same build coordinates and strand as the reference haplotypes, and NAME HARD, for target genotypes mapped to an older build. The imputation-liftover.py tool generates an output file of markers matched between target genotypes and reference haplotypes, which can be formatted using standard tools (cut, awk) to make files for feeding to PLINK to include markers, flip strand, update map information, ...
These options affect the behaviour of the imputation-liftover.py tools as follows.
 
The choice of either CHRPOS or NAME matching determines the mechanism for determining whether a target genotype marker and a reference haplotype marker are the same:
* CHRPOS matching uses a chr:pos identifier for each target genotype marker (constructed from the first and fourth columns of the PLINK format .bim file) to match to a chr:pos identifier for each reference haplotype marker (constructed from the first and second columns of the VCF file).  Target genotype markers with either chr or pos equal to '0' (string match) are dropped, and if more than one target genotype marker has the same chr:pos identifier a warning is generated, and the only the first such marker is used. 
* NAME matching uses the name for each target genotype marker (the second column of the PLINK format .bim file) to match (case insensitively) to the name for each reference haplotype marker (the third column of the VCF file).  If there is a name match, the chromosome and position of the target genotype marker will be updated to match the reference haplotype marker.

* SOFT mode means that target genotype markers are only retained if the alleles match those of the reference haplotype marker.  A reference haplotype marker with alleles 'A/C' requires that the target genotype marker has alleles 'A/C' and 'C/A', and not 'A/0', 'C/0', 'G/T' etc.
* HARD mode means that target genotype markers are only retained if the alleles can be made to match those of the reference haplotype marker, either as-is or with a strand flip.  All strand ambiguous target genotype markers are dropped.

Output
* SNP as named (.bim file column 2) in the target genotypes
* ALLELES in the target genotypes
* STRAND with respect to the reference haplotypes
* ID matched to in the reference haplotypes (=SNP if match by NAME)
* CHROM as reported in the reference haplotypes
* POS as reported in the reference haplotypes
* REF reference allele as reported in the reference haplotypes
* ALT alternate allele as reported in the reference haplotypes
* AC count of alternate allele
* AN total numer of alleles (freq=AC/AN)
The output can be filtered using e.g. awk to make include, update-name, update-map and flip files for PLINK

**Note** this step removes any non-SNVs. We had intentions to add indels when we knew strand was resolved correctly (as with Affymetrix) but the MaCH format haplotypes that go into minimac imputation won't support this (each haplotype is an un-delimited string of nucleotides with an assumption that each character is a different SNV). So, although removing the "safealleles" restriction in imputation-alignment.py should allow properly resolved indels to pass this step, it will have impact on downstream steps unless those are refactored (do newer versions of imputation programs accept haplotype formats that would allow indels? or would we have to encode the indels as single characters and make sure to do the same with the reference VCFs?)

##Running
The Makefile can be executed like:
```
TOPSOURCE=genotypes/root-clean4 REF=$STRAND make -e -j --file=$GXAPPI/imputation-Makefile aligned-hg19
```
where
* TOPSOURCE=genotypes/root-clean4 is the relative path to the root of the plink binary dataset
* REF=$STRAND is the path to the array-specific files necessary for running imputation-alignment.py in SOFT mode
* -e specifies to read these variables from the environment and override the default values specified in the Makefile
* -j
* file=$GXAPPI/imputation-Makefile is the path to the Makefile
* aligned-hg19 is the subsection of the Makefile to run

##Results
If the Makefile runs successfully, it will produce:
* aligned-hg19/report-freq.png -- The plot is generated by plotting the ref frequency data vs the imputation frequency data. The plot should display a vast majority of the data on a diagonal (slope=1) with few outliers
* aligned-hg19/report-match.csv -- Table summarizing results of allele resolution
* aligned-hg19/alignment3[.bed|.bim|.fam] -- The resolved data in a PLINK binary fileset

