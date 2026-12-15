library(tidyr)
library(dplyr)
library(stringr)
library(ggplot2)
########
#  VEP #
#########
# Maintenant que nous avons filtrer les SNPs de mauvaise qualité nous pouvons les filtrer grace à leur position
vep <- read.table("D:/Griot/Scolarite_Cours/Mb2/NGS/NGS/3_AnnotationVEP/output_gGVCF_sV_vF_PASS_resVEP.txt", header = TRUE , sep = "\t", stringsAsFactors = TRUE, skip = 94, comment.char = "")
# grep -v "^##" output_gGVCF_sV_vF_PASS_resVEP.txt | grep -v "MODIFIER" | grep -v "LOW" | sed 's/#//g' > /d/Griot/Scolarite_Cours/Mb2/NGS/output_gGVCF_sV_vF_PASS_resVEP_mMODIFIER_LOW.table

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
# Nous filtrons donc ces SNP pour notre analyse : 700 obs => 264 obs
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
SNPs_prioritized <- vcf_filtered$POS[which(vcf_filtered$freq_diff >= seuil)]
length(SNPs_prioritized) # Il nous reste 241 SNPs

# Si l'on regarde les gènes affecté
vep_best <- vep_final %>%
  # On créé la colonne impact_rank qui contient le niveau d'impact.
  mutate(impact_rank = match(IMPACT,
                             c("MODIFIER", "LOW", "MODERATE", "HIGH"))) %>%
  # On regroupe par position et on ne garde que le meilleur impact.
  group_by(Position) %>%
  slice_max(impact_rank, n = 1, with_ties = FALSE) %>%
  ungroup()

# On regroupe toutes nos informations dans un seul tableau pour faciliter leurs visualisation
vep_best <- vcf_filtered %>%
  left_join(vep_best, 
            by = join_by("POS" == "Position"))

# Et on le plote
seuil <- 0.25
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
        y = expression(abs(F[FL]-F[LL])))

# Nous pouvons observer que la grande majorité de nos SNPs sont des modifiers mais qu'ils semble se regrouper dans des régions spécifique
vep_best %>%
  filter(POS %in% SNPs_prioritized) %>%
  group_by(Gene, SYMBOL) %>%
  count(sort = TRUE)
# Nous pouvons observer que les genes avec le plus grand impact connus pour nos SNPs sont :
# SLC27A4 pour 58 de nos SNPs et 
# 
# SH2D3C pour 36 de nos SNPs


# Les gènes les plus affectés par nos SNPs avec la plus grande différence de fréquences
vep_best %>%
  filter(freq_diff == 1) %>%
  group_by(Gene, SYMBOL, Consequence, IMPACT) %>%
  summarise()

# Si nous nous concentrons sur nos SNPs à fréquence diff et impact HIGH pour notre gène SLC27A
vep_best %>%
  filter(IMPACT == "HIGH",
         SYMBOL == "SLC27A4",
         freq_diff >= 0.25) %>%
  group_by(X.Uploaded_variation, Consequence) %>%
  summarise()
#  X.Uploaded_variation Consequence         
#  1 17_5515091_C/T       splice_donor_variant
#  2 17_5515128_G/A       stop_gained 


Individus_groupe = data.frame(Individu = c("F5_GTTTCG.GT", "F13_GATCAG.GT", "F7_CCGTCC.GT", "F10_GTGAAA.GT", 
                                           "F6_GTCCGC.GT", "F11_ACAGTG.GT", "F8_TGACCA.GT", "F9_GTGGCC.GT"),
                              Groupe = c("FL", "FL", "FL", "FL",
                                         "LL", "LL", "LL", "LL"))