# Snakemake workflow: `DtriDaurAnnotate`

This workflow is intended to do several things:

annotate
    - putatively protein coding genes
    - tRNAs
    - rRNAs

Run orthofinder
    
### singularity

Developed with 3.1.0, but any recent version or should work fine.

### aria2

fast downloader, available via conda or on many hpc systems.

## Running on `amarel`

```
conda activate smk940
snakemake --use-conda --use-singularity --use-envmodules --executor slurm --default-resources slurm_partition=genetics_1 --jobs 100 -kpn
```