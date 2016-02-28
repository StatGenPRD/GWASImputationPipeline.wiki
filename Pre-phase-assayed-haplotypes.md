Pre-phasing of the assayed genotypes into haplotypes as required by minimac for computationally efficient imputation is done by chromosome and automated with phase-dispatch.py.

This will automatically choose MACH or HAPI-UR as the phasing algorithm (for <1000 subjects, and >=1000 subjects, respectively), and will automatically estimate memory requirements (using a rule of thumb that works for MACH with the default -states parameter).

If you want to override the choice of phasing algorithm or other default choices (e.g. only phase a single chromosome of interest), look at phase-dispatch.py --help . It is not recommended to use HAPI-UR for small sample sizes, since the algorithm was designed to be accurate only for large sample sizes and there is no guarantee of accuracy with small sample sizes, and furthermore the program may exit with an error for small sample sizes.

For HAPI-UR, it will use add-genetic-map-hg19.R to add the genetic map to the PLINK dataset as required by HAPI-UR and then run convert-hapiur-mach.py to convert the HAPI-UR formatted haplotypes into MaCH format as required by minimac.

##Running
This python script can be executed like:
```
phase-dispatch.py --genotypes=aligned-hg19/alignment3 --dispatch --submitopt=--mail_to=$EMAIL 
```
where
* --genotypes=aligned-hg19/alignment3 are the QCed and allele-resolved assayed genotypes in PLINK binary format
* --dispatch indicates the jobs should be submitted to the grid for running (and not just created)
* --submitopt=--mail_to=name@domain.com indicates an e-mail should be sent at the end of each job (each chromosome)

##Results
If the script runs successfully and the phasing jobs compelete successfully, they will produce:
* phased-mach(or hapuir)-hg19/chrNN.gz -- phased haplotypes
* phased-mach(or hapuir)-hg19/jobs/chrNN.sh -- run script submitted to grid
* phased-mach(or hapuir)-hg19/jobs/chrNN.[out|err] -- stdout and stderr from the grid jobs
