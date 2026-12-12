#!/bin/bash

# Creation of aliases to call commands more efficiently.
picard="PicardCommandLine"
gatk="java -jar /home/fabien/00_SOFTWARE/gatk/gatk-4.2.0.0/gatk-package-4.2.0.0-local.jar"
vep="/home/fabien/00_SOFTWARE/ensembl-vep/vep"

################################
#
#         PARTIE 2 : ALIGNEMENT 
#
################################

# Genome indexation
STAR \
--runThreadN 16 \
--runMode genomeGenerate \
--genomeDir ./1_MappingSTAR/a_IndexedGenome/ \
--genomeFastaFiles ./0_Data/a_References/genomeDeReference.fa \
--genomeSAindexNbases 7 \
--sjdbGTFfile ./0_Data/a_References/annotationGenesGenomeDeRef.gtf \
--sjdbOverhang 199 \
--outFileNamePrefix ./1_MappingSTAR/b_LogFiles/

$picard CreateSequenceDictionary \
    R="./0_Data/a_References/genomeDeReference.fa" \
    O="./0_Data/a_References/genomeDeReference.dict" 

for fq in ./0_Data/b_FastqFiles/*_merged_sorted_end1.fq.gz
do

name=$(basename "$fq" _merged_sorted_end1.fq.gz)

# Alignment of each individual
STAR \
--runThreadN 16  \
--runMode alignReads \
--genomeDir ./1_MappingSTAR/a_IndexedGenome/ \
--outSAMtype BAM SortedByCoordinate \
--readFilesIn  \
	"./0_Data/b_FastqFiles/${name}_merged_sorted_end1.fq.gz" \
    "./0_Data/b_FastqFiles/${name}_merged_sorted_end2.fq.gz" \
--readFilesCommand zcat \
--alignIntronMin 10 \
--alignIntronMax 25000 \
--outFilterMismatchNmax 10 \
--outSAMstrandField intronMotif  \
--outFileNamePrefix "./1_MappingSTAR/b_LogFiles/${name}_"

mv "./1_MappingSTAR/b_LogFiles/${name}_Aligned.sortedByCoord.out.bam" "./1_MappingSTAR/c_ResultsBam/${name}.sort.bam"

samtools index "./1_MappingSTAR/c_ResultsBam/${name}.sort.bam"

################################
#
#         PARTIE 3 : VARIANT DETECTION (VARIANT CALLING)
#
################################

$picard AddOrReplaceReadGroups \
I="./1_MappingSTAR/c_ResultsBam/${name}.sort.bam" \
O="./2_VariantCalling/a_BamFiles_Pretraitement/${name}_ReadGroups.bam" \
SO=coordinate \
RGID="${name}" RGLB=library RGPL="ILLUMINA" RGPU=machine RGSM="${name}"

$picard MarkDuplicates \
    I="./2_VariantCalling/a_BamFiles_Pretraitement/${name}_ReadGroups.bam" \
    O="./2_VariantCalling/a_BamFiles_Pretraitement/${name}_rG_MarkDuplicates.bam" \
    M="./2_VariantCalling/b_LogFiles/${name}_output.metrics" \
    CREATE_INDEX=true \
    VALIDATION_STRINGENCY=SILENT

$picard ReorderSam \
I="./2_VariantCalling/a_BamFiles_Pretraitement/${name}_rG_MarkDuplicates.bam" \
O="./2_VariantCalling/a_BamFiles_Pretraitement/${name}_rG_mD_ReorderSam.bam" \
SEQUENCE_DICTIONARY="./0_Data/a_References/genomeDeReference.fa"

samtools index "./2_VariantCalling/a_BamFiles_Pretraitement/${name}_rG_mD_ReorderSam.bam"
samtools faidx "./0_Data/a_References/genomeDeReference.fa"

$gatk SplitNCigarReads \
-I "./2_VariantCalling/a_BamFiles_Pretraitement/${name}_rG_mD_ReorderSam.bam" \
-O "./2_VariantCalling/a_BamFiles_Pretraitement/${name}_rG_mD_rS_SplitNCIGAR.bam" \
-R "./0_Data/a_References/genomeDeReference.fa" \
--skip-mapping-quality-transform false 

## HaplotypeCalle launching
$gatk HaplotypeCaller  \
-R "./0_Data/a_References/genomeDeReference.fa" \
-I "./2_VariantCalling/a_BamFiles_Pretraitement/${name}_rG_mD_rS_SplitNCIGAR.bam" \
-O "./2_VariantCalling/c_ResultsVcf/GVCF/${name}_rG_mD_rS_sC_HaplotypeCaller.g.vcf.gz" \
--dont-use-soft-clipped-bases false \
-stand-call-conf 20.0 \
-ERC GVCF

done

# Identification .g.VCF files
ls ./2_VariantCalling/c_ResultsVcf/GVCF/*.g.vcf.gz > ./2_VariantCalling/c_ResultsVcf/GVCF/list_vcf.list

# Merge of HaplotypeCaller GVCF files into a single GVCF with appropriate annotations.
$gatk CombineGVCFs \
-R ./0_Data/a_References/genomeDeReference.fa \
--variant ./2_VariantCalling/c_ResultsVcf/GVCF/list_vcf.list \
-O ./2_VariantCalling/c_ResultsVcf/GVCF/output_cGVCF.g.vcf.gz

# Joint genotyping on one or more samples from HaplotyCaller
$gatk GenotypeGVCFs \
-V ./2_VariantCalling/c_ResultsVcf/GVCF/output_cGVCF.g.vcf.gz \
-O ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF.vcf \
-R ./0_Data/a_References/genomeDeReference.fa \
-stand-call-conf 20.0 


################################
#
#         PARTIE 4 : VARIANT ANNOTATION
#
################################


# Selection of SNP variants
$gatk SelectVariants \
-V ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF.vcf \
-O ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_SelectVariants.SNP.vcf \
-R ./0_Data/a_References/genomeDeReference.fa \
-select-type-to-include SNP \
--restrict-alleles-to BIALLELIC

# Variants filtering adopting RNAseq filters
$gatk VariantFiltration \
-V ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_SelectVariants.SNP.vcf \
-O ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_VariantFiltration.vcf \
-R ./0_Data/a_References/genomeDeReference.fa \
-window 35 -cluster 3 \
--filter-name "FS" \
--filter-expression "FS > 30.0" \
--filter-name "QD" \
--filter-expression "QD < 2.0" 

grep -a "^#"  ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_VariantFiltration.vcf > ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_vF_PASS.vcf
awk -F "\t" '{if ($7 == "PASS" || $7 =="SnpCluster") print $0}' ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_VariantFiltration.vcf >> ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_vF_PASS.vcf

$gatk IndexFeatureFile \
     -I ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_vF_PASS.vcf


# Transformation of a VCF into a table to open with R (or Excel)
$gatk VariantsToTable \
--show-filtered  \
-V ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_vF_PASS.vcf \
-O ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_VF_PASS_VariantToTable.table \
-F CHROM \
-F POS \
-F REF \
-F ALT \
-GF GT \
-GF AD \
-GF DP 

# Application of VEP to generate predictive impact of SNP
$vep \
-i ./2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_vF_PASS.vcf \
--format vcf \
-o ./3_AnnotationVEP/output_gGVCF_sV_vF_PASS_resVEP.txt \
--offline \
--dir_cache /home/fabien/.vep/ \
--cache \
--cache_version 92 \
--species gallus_gallus \
--everything \
--total_length 
