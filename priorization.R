library(tidyr)
library(dplyr)
library(stringr)
library(ggplot2)
########
#  VEP #
#########
# Maintenant que nous avons filtrer les SNPs de mauvaise qualité nous pouvons les filtrer grace à leur position
# vep <- read.table("D:/Griot/Scolarite_Cours/Mb2/NGS/NGS/3_AnnotationVEP/output_gGVCF_sV_vF_PASS_resVEP.txt", header = TRUE , sep = "\t", stringsAsFactors = TRUE, skip = 94, comment.char = "")

# grep -v "^#" output_gGVCF_sV_vF_PASS_resVEP.txt | cut -f7 | sort | uniq -c
#   90 3_prime_UTR_variant
#    4 5_prime_UTR_variant
#  554 downstream_gene_variant
#  372 intron_variant
#  37 intron_variant,non_coding_transcript_variant
#  32 missense_variant
#  24 non_coding_transcript_exon_variant
#   2 splice_acceptor_variant
#   2 splice_donor_5th_base_variant,intron_variant
#   3 splice_donor_region_variant,intron_variant
#   5 splice_donor_variant
#   4 splice_polypyrimidine_tract_variant,intron_variant
#   1 splice_region_variant,intron_variant
#   5 splice_region_variant,splice_polypyrimidine_tract_variant,intron_variant
#   2 splice_region_variant,synonymous_variant
#   3 stop_gained
#  63 synonymous_variant
# 648 upstream_gene_variant

# Nous filtrons les snps du fichier VEP pour les positions que nous recherchons : à l'intérieur des exons et des splice regions.
# grep -v -e "3_prime_UTR_variant" -e "5_prime_UTR_variant" -e "downstream_gene_variant" -e "intron_variant" -e "intron_variant,non_coding_transcript_variant" -e "missense_variant" -e "synonymous_variant" -e "upstream_gene_variant" output_gGVCF_sV_vF_PASS_resVEP.txt > /d/Griot/Scolarite_Cours/Mb2/NGS/output_gGVCF_sV_vF_PASS_resVEP_position.txt
vep <- read.table("D:/Griot/Scolarite_Cours/Mb2/NGS/output_gGVCF_sV_vF_PASS_resVEP_position.txt", header = TRUE , sep = "\t", stringsAsFactors = TRUE, skip = 94, comment.char = "")

vep_final <- vep %>%
  mutate(row_id = row_number()) %>%
  separate_rows(Extra, sep = ";") %>%
  separate(
    Extra,
    into = c("variable", "value"),
    sep = "=",
    extra = "merge",
    fill = "right"
  ) %>%
  pivot_wider(
    id_cols = row_id,
    names_from = variable,
    values_from = value
  ) %>%
  left_join(
    vep %>%
      mutate(row_id = row_number()),
    by = "row_id"
  ) %>%
  separate(Location, 
           sep = ":",
           into = c("Chromosome", "Position"),
           convert = TRUE) %>%
  select(-row_id)

# Si on regarde les consequences de nos SNPs prédite par VEP
# https://jun2026.archive.ensembl.org/info/genome/variation/prediction/predicted_data.html
vep_final %>%
  group_by(Consequence) %>%
  count(sort =TRUE)

# Consequence                            n
# <fct>                              <int>
#  1 non_coding_transcript_exon_variant    24
# 2 splice_donor_variant                   5
# 3 stop_gained                            3
# 4 splice_acceptor_variant                2

vep_final %>%
  group_by(SYMBOL) %>%
  count(sort =TRUE)

position_supImpact <- vep_final_filtered %>%
  select(Position) %>%
  unique() %>%
  unlist(use.names = FALSE)

##########
#  VCF  #
##########
vcf <- read.table("2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_VF_PASS_VariantToTable.table", header = TRUE, sep = "\t", stringsAsFactors = TRUE)

# Notre df est remplis de snp pour lesquelles le gentotype (GT), n'a pas pu être déterminer (./.) à cause du manque de profondeur.
# Nous filtrons donc ces SNP pour notre analyse : 700 obs => 384 obs
# Nous filtrons les SNPs pour lesquelles nous n'avons moins de 3 haplotypes pour un groupe.
vcf_filtered <- vcf %>%
  filter(
    rowSums(across(c(F5_GTTTCG.GT, F13_GATCAG.GT, F7_CCGTCC.GT, F10_GTGAAA.GT), ~ . == "./."), na.rm = TRUE) <= 1,
    rowSums(across(c(F6_GTCCGC.GT, F11_ACAGTG.GT, F8_TGACCA.GT, F9_GTGGCC.GT), ~ . == "./."), na.rm = TRUE) <= 1
  )

# On définie une fonction qui nous permettra de calculer la fréquence des allèle pour un groupes de genotypes
calc_freq <- function(genotypes, ref) {
  # On divise les genotypes en alleles
  alleles <- unlist(str_split(
    paste(genotypes, collapse = "/"),
    "[/|]"
  ))
  # On ne compte pas les "." et les NA
  alleles <- alleles[!is.na(alleles) & alleles != "." & alleles != ""]
  # On fait la somme de la boolénne que l'on divise par le nombre totale d'allèle.
  sum(alleles == ref) / length(alleles)
}
# Pour chacun de nos groupes nous calculons la fréquence allélque de la référence
vcf_filtered <- vcf_filtered %>%
  rowwise() %>%
  mutate(
    freq_FL = calc_freq(c(F5_GTTTCG.GT, F13_GATCAG.GT, F7_CCGTCC.GT, F10_GTGAAA.GT), REF),
    freq_LL = calc_freq(c(F6_GTCCGC.GT, F11_ACAGTG.GT, F8_TGACCA.GT, F9_GTGGCC.GT), REF)
  ) %>%
  ungroup()
nrow(vcf_filtered) # Il nous reste 384 SNPs.
# On calcul la différence de fréquence entre nos deux groupes FL et LL
vcf_filtered$freq_diff <- abs(vcf_filtered$freq_FL - vcf_filtered$freq_LL)
# Et on le plote
seuil <- 0.25
ggplot(vcf_filtered, aes(x=POS, y= freq_diff, colour = freq_diff)) +
  geom_point() +
  scale_colour_gradient(low = "black", high = 'red') +
  geom_hline(yintercept = seuil, color = "red") +
  labs (title = "Manhattan plot du chromosome 17 de G gallus",
        x = "Position sur le chromosome 17 (bp)",
        y = expression(abs(F[FL]-F[LL])))
vcf_filtered <- vcf_filtered %>%
  filter(freq_diff >= seuil)
nrow(vcf_filtered) # Il nous reste 241 SNPs


# On regroupe toutes nos informations dans un seul tableau pour faciliter leurs visualisation
vep_final <- vcf_filtered %>%
  inner_join(vep_final, 
            by = join_by("POS" == "Position"))

# Et on le plote
ggplot() +
  geom_point(data =vcf_filtered, aes( x = POS, y = freq_diff), colour = "darkgrey") +
  geom_point(data = vep_final,aes(x = POS, y = freq_diff), colour = "black") +
  labs (title = "Manhattan plot du chromosome 17 de G gallus",
        x = "Position sur le chromosome 17 (bp)",
        y = expression(abs(F[FL]-F[LL]))) +
  ylim(0,1)


# Si l'on regarde les gènes affecté
vep_best <- vep_final %>%
  # On créé la colonne impact_rank qui contient le niveau d'impact.
  mutate(impact_rank = match(IMPACT,
                             c("MODIFIER", "LOW", "MODERATE", "HIGH"))) %>%
  # On regroupe par position et on ne garde que le meilleur impact.
  group_by(POS) %>%
  slice_max(impact_rank, n = 1, with_ties = FALSE) %>%
  ungroup()

# Et on le plote
ggplot(vep_best, aes(x=POS, y= freq_diff, colour = IMPACT, size = IMPACT)) +
  geom_point(alpha = 0.8) +
  scale_size_manual(values = c("HIGH" = 4, 
                               "MODERATE" = 3, 
                               "LOW" = 2,
                               "MODIFIER" = 2)) +
  geom_hline(yintercept = seuil, color = "red") +
  scale_colour_manual(values = c("HIGH" = "green", 
                                 "MODERATE" = "darkcyan", 
                                 "LOW" = "blue",
                                 "MODIFIER" = "black")) +
  geom_hline(yintercept = seuil, color = "red") +
  labs (title = "Manhattan plot du chromosome 17 de G gallus",
        x = "Position sur le chromosome 17 (bp)",
        y = expression(abs(F[FL]-F[LL]))) +
  ylim(0,1)

# Nous pouvons observer que la grande majorité de nos SNPs sont des modifiers mais qu'ils semble se regrouper dans des régions spécifique
vep_best %>%
  filter(POS %in% SNPs_prioritized) %>%
  group_by(Gene, SYMBOL) %>%
  count(sort = TRUE)
# Nous pouvons observer que les genes avec le plus grand impact connus pour nos SNPs sont :
# Gene               SYMBOL      n
# <fct>              <chr>   <int>
# 1 ENSGALG00000044666 NA         13
# 2 ENSGALG00000004965 SLC27A4     2
# 3 ENSGALG00000005036 SH2D3C      1

# SLC27A4 a un rôle dans le métabolisme des lipides
# SH2D3C a un rôle dans la transduction d signal et l'immunité.
# ENSGALG00000044666 pas d'info "novel transcript", mais semble être un lncRNA

# Les gènes les plus affectés par nos SNPs avec la plus grande différence de fréquences
vep_best %>%
  filter(freq_diff == 1) %>%
  group_by(Gene, SYMBOL, Consequence, IMPACT) %>%
  summarise()

# Si nous nous concentrons sur nos SNPs à fréquence diff et impact HIGH pour nos gènes
vep_best %>%
  filter(IMPACT == "HIGH") %>%
  group_by(X.Uploaded_variation, Consequence, SYMBOL, freq_FL, freq_LL) %>%
  summarise()
# X.Uploaded_variation Consequence          SYMBOL  freq_FL freq_LL
# <fct>                <fct>                <chr>     <dbl>   <dbl>
#  1 17_5458993_C/T       stop_gained          SH2D3C     0.75    0.5 
#  2 17_5515091_C/T       splice_donor_variant SLC27A4    0       0.25
#  3 17_5515128_G/A       stop_gained          SLC27A4    1       0.5 

# => conclusion le gène à prioriser est les gène SLC27A4 car c'est un gène avec des fréquences alléliques 
# à gros impact différentiellement exprimé entre nos 2 groupes et c'est un gène qui a un rôle dans le métabolisme des lipides.


Individus_groupe = data.frame(Individu = c("F5_GTTTCG.GT", "F13_GATCAG.GT", "F7_CCGTCC.GT", "F10_GTGAAA.GT", 
                                           "F6_GTCCGC.GT", "F11_ACAGTG.GT", "F8_TGACCA.GT", "F9_GTGGCC.GT"),
                              Groupe = c("FL", "FL", "FL", "FL",
                                         "LL", "LL", "LL", "LL"))