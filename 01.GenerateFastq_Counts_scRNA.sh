!/bin/sh
## nodo07

screen -R Ana_Xpand

mkdir /datos_2/Gene_Therapy/scRNA/Virus
cd /datos_2/Gene_Therapy/scRNA/Virus

mkdir Sample_1mPB/
cd Sample_3mPB

nano RNA_SampleSheet_S11_2dpt.csv

### File
Lane,Sample,Index
*,LV11_2dpt,SI-TT-A1
*,RV11_2dpt,SI-TT-B1

nano RNA_SampleSheet_S11_10dpt.csv

### File
Lane,Sample,Index
*,LV11_10dpt,SI-TT-C1
*,RV11_10dpt,SI-TT-D1

nano RNA_SampleSheet_S12_2dpt.csv

### File
Lane,Sample,Index
*,LV12_2dpt,SI-
*,RV12_2dpt,SI-

nano RNA_SampleSheet_S12_10dpt.csv

### File
Lane,Sample,Index
*,LV12_10dpt,SI-TT-B5
*,RV12_10dpt,SI-TT-C5

nano RNA_SampleSheet_S13_2dpt.csv

### File
Lane,Sample,Index
*,LV13_2dpt,SI-TT-D5
*,RV13_2dpt,SI-TT-E5

nano RNA_SampleSheet_S13_10dpt.csv

### File
Lane,Sample,Index
*,LV13_10dpt,SI-TT-F5
*,RV13_10dpt,SI-TT-G5

## scRNAseq
cd Fastq/RNA
## S11
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger mkfastq --run=/datos_2/Gene_Therapy/Virus_Analysis/RawData/250702_VH00461_694_AACWF2HHV/ \
--output-dir=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --samplesheet=/datos_2/Gene_Therapy/Virus_Analysis/Sample_3mPB/RNA_SampleSheet_2dpt.csv
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger mkfastq --run=/datos_2/Gene_Therapy/Virus_Analysis/RawData/250704_VH00461_695_AACWF2CHV/ \
--output-dir=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --samplesheet=/datos_2/Gene_Therapy/Virus_Analysis/Sample_3mPB/RNA_SampleSheet_10dpt.csv
## S12
#/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger mkfastq --run=/datos_2/Gene_Therapy/Virus_Analysis/RawData/250926_VH00461_723_222F5JTNX/ \
#--output-dir=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --samplesheet=/datos_2/Gene_Therapy/Virus_Analysis/Sample_3mPB/RNA_SampleSheet_S12_2dpt.csv
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger mkfastq --run=/datos_2/Gene_Therapy/Virus_Analysis/RawData/250926_VH00461_723_222F5JTNX/ \
--output-dir=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --samplesheet=/datos_2/Gene_Therapy/Virus_Analysis/Sample_3mPB/RNA_SampleSheet_S12_10dpt.csv
## S13
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger mkfastq --run=/datos_2/Gene_Therapy/Virus_Analysis/RawData/250929_VH00461_724_AACVTCKHV/ \
--output-dir=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --samplesheet=/datos_2/Gene_Therapy/Virus_Analysis/Sample_3mPB/RNA_SampleSheet_S13_2dpt.csv
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger mkfastq --run=/datos_2/Gene_Therapy/Virus_Analysis/RawData/251001_VH00461_726_AACW52MHV/ \
--output-dir=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --samplesheet=/datos_2/Gene_Therapy/Virus_Analysis/Sample_3mPB/RNA_SampleSheet_S13_10dpt.csv

cd ../../Count
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=LV11_2dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_LV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=LV11_2dpt --project=AACWF2HHV --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=RV11_2dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_RV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=RV11_2dpt --project=AACWF2HHV --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=LV12_2dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_LV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=LV12_2dpt --project= --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=RV12_2dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_RV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=RV12_2dpt --project= --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=LV13_2dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_LV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=LV13_2dpt --project=AACVTCKHV --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=RV13_2dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_RV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=RV13_2dpt --project=AACVTCKHV --create-bam=true

/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=LV11_10dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_LV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=LV11_10dpt --project=AACWF2CHV --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=RV11_10dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_RV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=RV11_10dpt --project=AACWF2CHV --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=LV12_10dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_LV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA --sample=LV12_10dpt --project=222F5JTNX --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=RV12_10dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_RV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA --sample=RV12_10dpt --project=222F5JTNX --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=LV13_10dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_LV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=LV13_10dpt --project=AACW52MHV --create-bam=true
/datos_2/Gene_Therapy/Virus_Analysis/cellranger-9.0.1/bin/cellranger count --id=RV13_10dpt --transcriptome=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_RV/ \
--fastqs=/datos_2/Gene_Therapy/Virus_Analysis/Fastq/RNA/ --sample=RV13_10dpt --project=AACW52MHV --create-bam=true




## scATCseq

nano ATAC_SampleSheet_S13_10dpt.csv

### File
Lane,Sample,Index
*,LV13_10dpt,SI-NA-E8


## S13
/opt_repository/cellranger-atac-2.1.0/bin/cellranger-atac mkfastq --run=/datos_2/Gene_Therapy/scRNA/Virus/RawData/250930_VH00461_725_AAHJTTFM5/ \
--output-dir=/datos_2/Gene_Therapy/scRNA/Virus/Sample_2mPB/Fastq/ --samplesheet=/datos_2/Gene_Therapy/scRNA/Virus/Sample_2mPB/ATAC_SampleSheet_S13_10dpt.csv


/opt_repository/cellranger-atac-2.1.0/bin/cellranger-atac count --id=LV13_10dpt --reference=/datos_2/datos_temporal/datos/reference_genomes/Xpand_Ref/GRCh38_LV/ \
--fastqs=/datos_2/Gene_Therapy/scRNA/Virus/Sample_2mPB/Fastq/AAHJTTFM5 --sample=LV13_10dpt --project=AAHJTTFM5
