Imputation of un-assayed variants in the study samples with minimac is done by chunks of chromosomes and automated with chunk-dispatch.py.

For larger sample sets with more markers (i.e. rarer content), some chunk sizes may exceed the default abq 2 GB limit so adding --submitopt=--memory=4g is suggested.

Then use chunk-dispatch.py with a --sleep option, which will check for complete (chr1-22) phasing results before starting, and will sleep for an hour between checks. 

If you wish to run individual chunks (for example, if you need to impute candidate SNPs and do not want to wait for the entire genome to impute) you can run the imputation command without the "--dispatch" option. This will generate the shell scripts to impute each chunk but will not submit the jobs to the grid. You can then look in the imputation jobs directory and select the scripts for only the chunks of interest.

##Running
This python script can be executed like:
```
chunk-dispatch.py --sleep --phased=phased-mach-hg19 --dispatch --submitopt=--memory=4g 
```
where
* --sleep indicates the jobs should be created but not run until the pre-phased assayed haplotypes are ready
* --phased=phased-mach-hg19 indicates the directory where the pre-phased assayed haplotypes are expected
* --dispatch indicates the jobs should be submitted to the grid (not just created)
* --submitopt=--memory=4g indicates each job should be allocated a maximum of 4 GB of memory

## Results
If the script runs successfully and the phasing jobs compelete successfully, they will produce:
* imputed-20120314/chrNNchunkMM.dose.gz and chrNNchunkMM.info.gz -- imputed genotype dosages
* imputed-20120314/jobs/chrNNchunkMM.sh -- run script submitted to grid
* imputed-20120314/jobs/chrNNchunkMM.[out|err] -- stdout and stderr from grid jobs