#!/bin/bash

#SBATCH --output=/home/alopez.1/slurm/slurm-%j.out  # Archivo que slurm generara con el output del trabajo
#SBATCH --error=/home/alopez.1/slurm/slurm-%j.err   # Archivo que slurm generara con los errores
#SBATCH --ntasks=1             # Tareas independientes que se van a ejecutar
#SBATCH --cpus-per-task=12     # Numero de CPUs por tarea
#SBATCH --mem=50G              # Memoria RAM necesaria
#SBATCH --time=12:00:00        # Tiempo que tu trabajo podra estar ejecutandose
#SBATCH --partition=short      # Particion del cluster
#SBATCH --mail-type=END,FAIL   # Slurm puede mandar un mail cuando el trabajo acabe
#SBATCH --mail-user=alopez.1@unav.es

module load bcl2fastq2

cd /home/alopez.1/XPAND/scATAC/

#nano /home/alopez.1/XPAND/scATAC/sample_ATAC.csv

#[Data]
#Lane,Sample_id,index
#1,RV12_2dpt,SI-NA-F9
#1,RV12_10dpt,SI-NA-E9
#1,LV13_2dpt,SI-NA-G8
#1,RV13_2dpt,SI-NA-C9
#1,RV13_10dpt,SI-NA-G9
#1,LV12_2dpt,SI-NA-F8
#1,LV12_10dpt,SI-NA-D9
#2,RV12_2dpt,SI-NA-F9
#2,RV12_10dpt,SI-NA-E9
#2,LV13_2dpt,SI-NA-G8
#2,RV13_2dpt,SI-NA-C9
#2,RV13_10dpt,SI-NA-G9
#2,LV12_2dpt,SI-NA-F8
#2,LV12_10dpt,SI-NA-D9

#cp -r /mnt/resultados/oncohematologia/resultados/raw_data/NEXTseq2000/260205_VH00461_759_222HC3HNX /home/alopez.1/XPAND/BCL/ ## ATAC RV12_2dpt, RV12_10dpt, LV13_2dpt, RV13_2dpt, RV13_10dpt, LV12_2dpt and LV12_10dpt

### run bcl2fastq cause cellranger mkfastq is deprecated and not running properly.

#bcl2fastq --use-bases-mask=Y50,I8,Y16,Y50 --create-fastq-for-index-reads --minimum-trimmed-read-length=8 --mask-short-adapter-reads=8 --ignore-missing-controls --ignore-missing-positions \
#	--ignore-missing-filter --ignore-missing-bcls -r 6 -w 6 -R /home/alopez.1/XPAND/BCL/260205_VH00461_759_222HC3HNX \
#	--output-dir="/home/alopez.1/XPAND/scATAC/Fastq" --interop-dir="/home/alopez.1/XPAND/scATAC/inter" --sample-sheet="/home/alopez.1/XPAND/scATAC/sample_ATAC.csv"


/home/alopez.1/conda_env/cellranger-atac-2.1.0/bin/cellranger-atac mkfastq --run=/home/alopez.1/XPAND/BCL/260205_VH00461_759_222HC3HNX \
	--output-dir="/home/alopez.1/XPAND/scATAC/Fastq" --samplesheet="home/alopez.1/XPAND/scATAC/sample_ATAC.csv"

#home/alopez.1/conda_env/cellranger-atac-2.1.0/bin/cellranger-atac count --id="RV12_2dpt" --sample="RV12_2dpt" --reference="/home/alopez.1/reference_genomes/GRCh38_RV" --fastqs="/home/alopez.1/XPAND/scATAC/Fastq" --localcores=12 --localmem=50
#home/alopez.1/conda_env/cellranger-atac-2.1.0/bin/cellranger-atac count --id="RV12_10dpt" --sample="RV12_10dpt" --reference="/home/alopez.1/reference_genomes/GRCh38_RV" --fastqs="/home/alopez.1/XPAND/scATAC/Fastq" --localcores=12 --localmem=50
#home/alopez.1/conda_env/cellranger-atac-2.1.0/bin/cellranger-atac count --id="LV13_2dpt" --sample="LV13_2dpt" --reference="/home/alopez.1/reference_genomes/GRCh38_LV" --fastqs="/home/alopez.1/XPAND/scATAC/Fastq" --localcores=12 --localmem=50
#home/alopez.1/conda_env/cellranger-atac-2.1.0/bin/cellranger-atac count --id="RV13_2dpt" --sample="RV13_2dpt" --reference="/home/alopez.1/reference_genomes/GRCh38_RV" --fastqs="/home/alopez.1/XPAND/scATAC/Fastq" --localcores=12 --localmem=50
#home/alopez.1/conda_env/cellranger-atac-2.1.0/bin/cellranger-atac count --id="LV12_2dpt" --sample="LV12_2dpt" --reference="/home/alopez.1/reference_genomes/GRCh38_LV" --fastqs="/home/alopez.1/XPAND/scATAC/Fastq" --localcores=12 --localmem=50
#home/alopez.1/conda_env/cellranger-atac-2.1.0/bin/cellranger-atac count --id="LV12_10dpt" --sample="LV12_10dpt" --reference="/home/alopez.1/reference_genomes/GRCh38_LV" --fastqs="/home/alopez.1/XPAND/scATAC/Fastq" --localcores=12 --localmem=50


