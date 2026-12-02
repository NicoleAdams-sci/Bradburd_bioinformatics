# Custom modules available on Great Lakes

**Need to use the following to initiate all custom modules**<br>
`module use /nfs/turbo/lsa-bradburd/shared/Lmod/` 

## ADMIXTURE
version: 1.3.0<br>
to use: `module load admixture`<br>
<br>
[ADMIXTURE website](https://dalexander.github.io/admixture/index.html)<br>

## ANGSD
version: 0.940<br>
to use: `module load angsd/0.940`<br>
<br>
[ANGSD website](https://www.popgen.dk/angsd/index.php/ANGSD)<br>

## ARG inference
version: 1.0.0<br>
to use: `module load arg_inference`<br>
<br>
Contains: THREADS v0.2.1, ARG-Needle v1.0.3<br>
<br>
Links: [THREADS](https://palamaralab.github.io/software/threads/) | [ARG-Needle](https://palamaralab.github.io/software/argneedle/)<br>

## argtest
version: 1.13.3<br>
to use: `module load argtest`<br>
<br>
*Read the help information!! Tere are multiple steps!*
<br>
Links: [argtest website](https://github.com/RILAB/argtest/tree/main)<br>

## ARGweaver
version: 0.8.1<br>
to use: `module load argweaver`<br>
<br>
Links: [THREADS](https://github.com/mdrasmus/argweaver)<br>

## Beagle
version: 5.5 (27Feb25.75f)<br>
to use: `module load beagle/5.5`<br>
<br>
Links: [Beagle](https://faculty.washington.edu/browning/beagle/beagle.html)<br>

## Degenotate
version: 1.3<br>
to use: `module load degenotate`<br>
<br>
Links: [Degenotate](https://github.com/harvardinformatics/degenotate)<br>

## fastp
version: 0.24.0<br>
to use: `module load fastp`<br>
<br>
[fastp website](https://github.com/OpenGene/fastp)<br>

## feems
version: 1.0.0<br>
to use: `module load feems`<br>
<br>
[feems website](https://github.com/NovembreLab/feems)<br>

## locator
version: 15.8.0<br>
to use: `module load locator`<br>
<br>
[locator website](https://github.com/kr-colab/locator)<br>

## MalariaGen Data
version: 1.2<br>
to use: `module load malariagen_data`<br>
<br>
[malariagen_data website](https://github.com/malariagen/malariagen-data-python)<br>

## pixy
version: 1.2.10.beta2<br>
to use: `module purge; module load pixy`<br>
<br>
[pixy website](https://pixy.readthedocs.io/en/latest/index.html)<br>

## rad_haplotyper
version: 1.1.9<br>
to use: `module purge; module load rad_haplotyper`<br>
<br>
[rad_haplotyper website](https://github.com/chollenbeck/rad_haplotyper)<br>

## Relate
version: 1.2.4<br>
to use: `module purge; module load relate/1.2.4`<br>
<br>
[Relate website](https://myersgroup.github.io/relate/)<br>

## ROHan
version: 20230216<br>
to use: `module load rohan`<br>
<br>
[ROHan website](https://github.com/grenaud/rohan)<br>

## SCAT
version: 3.0.2<br>
to use: `module purge; module load scat/3.0.2`<br>
<br>
[SCAT website](https://github.com/stephens999/scat)<br>

## SINGER
version: 0.1.8<br>
to use: `module purge; module load singer/0.1.8`<br>
*Dependencies*: Python 3, tskit, numpy (currently loads slim_postprocessing module to satisfy)<br>
<br>
[SINGER website](https://github.com/popgenmethods/SINGER)<br>

## SLiM
Available versions: 4.3 (default), 5.0<br>
### SLiM 4.3
to use: `module load SLiM` or `module load SLiM/4.3/4.3`<br>
### SLiM 5.0
to use: `module load SLiM/5.0/5.0`<br>
<br>
[SLiM website](https://messerlab.org/slim/)<br>

## SLiM post-processing
version: 1.0.0<br>
to use: `module load slim-postprocess/1.0.0`<br>
<br>
Purpose: SLiM simulation output analysis and tree sequence processing<br>
Contains: tskit v0.6.4, pyslim v1.0.4, msprime v1.3.4, fastgaia-0.1.1 (Python) + gaia (R), tsdate v0.2.4, tsinfer v0.4.1<br>
<br>
**Limitations**: When used with SLiM 5.0: works for single chromosome models, but limited support for multi-chromosome models (due to pyslim v1.0.4)<br>
<br>
Links: [tskit](https://tskit.dev/) | [pyslim](https://pyslim.readthedocs.io/) | [msprime](https://msprime.readthedocs.io/) | [gaia](https://github.com/blueraleigh/gaia) | [fastgaia](https://github.com/chris-a-talbot/fastgaia) | [tsdate](https://tskit.dev/tsdate/docs/stable/index.html) | [tsinfer](https://tskit.dev/tsinfer/docs/stable/index.html)<br>

## SpaceTrees
version: 2024-06-07<br>
to use: `module load spacetrees/2024-06-07`<br>
<br>
Purpose: spatial phylogenetic inference workflows using tree sequences, Relate, tsconvert, tskit, and Snakemake<br>
Contains: SpaceTrees, Python venv with required packages, tskit v0.5.6, tsconvert, Snakemake v8.13.0<br>
Dependencies: loads `relate/1.2.4`<br>
<br>
**Plotting/Jupyter**: for `plots.ipynb`, launch Jupyter Notebook/Lab through Great Lakes Open OnDemand. In the **"Source this setup file"** field, enter:<br>
`/nfs/turbo/lsa-bradburd/shared/programs/spacetrees/2024-06-07/spacetrees_jupyter_setup.sh`<br>
Then select the kernel `SpaceTrees 2024-06-07`. Recommended: copy `plots.ipynb` to your own working directory before running/editing:<br>
`cp $SPACETREES_REPO/plots.ipynb .`<br>
<br>
Links: [SpaceTrees](https://github.com/osmond-lab/spacetrees) | [Relate](https://myersgroup.github.io/relate/) | [tskit](https://tskit.dev/)<br>

## Structure Threader (fastStructure)
version: 1.0<br>
to use: `module load structure_threader/1.0`<br>
<br>
**Need to specify program location**<br>
fastStructure: "/nfs/turbo/lsa-bradburd/shared/programs/structure_threader/bin/fastStructure"<br>
structure: "/nfs/turbo/lsa-bradburd/shared/programs/structure_threader/bin/structure"<br>
structure threader: "/nfs/turbo/lsa-bradburd/shared/programs/structure_threader/bin/structure_threader"<br>
<br>
example fastStructure run: `structure_threader run -K <K> -R <R> -i <input.fam> --ind <indiv_list.txt> -o <out.st> -t <t> -fs /nfs/turbo/lsa-bradburd/shared/programs/structure_threader/bin/fastStructure`<br>
<br>
[Structure threader website](https://structure-threader.readthedocs.io/en/latest/usage/)<br>

## tsbrowse
version 0.0.3<br>
to use: `module load tsbrowse/0.0.3`<br>
<br>
Contains: tskit v1.0.0<br>
<br>
[tsbrowse website](https://github.com/tskit-dev/tsbrowse)<br>

## VCF2PCACluster
version: 1.41<br>
to use: `module load Bioinformatics VCF2PCACluster`<br>
<br>
[VCF2PCACluster website](https://github.com/hewm2008/VCF2PCACluster)<br>
