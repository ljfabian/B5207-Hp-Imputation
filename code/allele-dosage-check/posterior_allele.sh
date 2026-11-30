#!/bin/bash
#SBATCH --job-name=test_name
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=pn22681@bristol.ac.uk
#SBATCH --ntasks=1
#SBATCH --mem=2gb
#SBATCH --time=00:02:00
#SBATCH --account=sscm028544

# load modules in..
module load bcftools

source fps.py

# extract ids from 16:72092044 
bcftools query -r 16:72092044 -f '[%SAMPLE\t%TGT\t%DS\n]' $vcf > $outdir/out.tsv

module purge

# initate mamba environment..
. ~/initMamba.sh
mamba activate standard

python pa.py
