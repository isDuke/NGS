library(tidyr)
library(dplyr)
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
           into = c("Chromosome", "Position")) %>%
  select(-row_id)

# On recupere les position lier à un fort impact présdit par VEP
position_supImpact <- vep_final %>%
  filter(IMPACT != "MODIFIER",
         IMPACT != "LOW") %>%
  select(Position) %>%
  unique() %>%
  unlist(use.names = FALSE)

##########
#  VCF  #
##########
vcf <- read.table("2_VariantCalling/c_ResultsVcf/VCF/output_gGVCF_sV_VF_PASS_VariantToTable.table", header = TRUE, sep = "\t", stringsAsFactors = TRUE)

# Notre df est remplis de snp pour lesquelles le gentotype (GT), n'a pas pu être déterminer (./.) à cause du manque de profondeur.
# Nous filtrons donc ces SNP pour notre analyse : 700 obs => 264 obs
seuil_dp = 5
vcf_filtered <- vcf %>%
  filter(F10_GTGAAA.DP > seuil_dp,
         F11_ACAGTG.DP  > seuil_dp,
         F13_GATCAG.DP  > seuil_dp,
         F5_GTTTCG.DP  > seuil_dp,
         F6_GTCCGC.DP  > seuil_dp,
         F7_CCGTCC.DP  > seuil_dp,
         F8_TGACCA.DP  > seuil_dp,
         F9_GTGGCC.DP  > seuil_dp) %>%
  filter(F10_GTGAAA.GT != "./.",
         F11_ACAGTG.GT != "./.",
         F13_GATCAG.GT != "./.",
         F5_GTTTCG.GT != "./.",
         F6_GTCCGC.GT != "./.",
         F7_CCGTCC.GT != "./.",
         F8_TGACCA.GT != "./.",
         F9_GTGGCC.GT != "./.") %>%
  filter(POS %in% position_supImpact)

vcf_filtered_GT <- vcf_filtered %>% select(POS, F10_GTGAAA.GT, F11_ACAGTG.GT, F13_GATCAG.GT, F5_GTTTCG.GT, F6_GTCCGC.GT, F7_CCGTCC.GT, F8_TGACCA.GT, F9_GTGGCC.GT)
vcf_filtered_GT_long <- vcf_filtered_GT %>%
  pivot_longer(cols = -POS, #tout sauf POS
               names_to = "Individu",
               values_to = "Genotype")
Individus_groupe = data.frame(Individu = c("F5_GTTTCG.GT", "F13_GATCAG.GT", "F7_CCGTCC.GT", "F10_GTGAAA.GT", 
                                           "F6_GTCCGC.GT", "F11_ACAGTG.GT", "F8_TGACCA.GT", "F9_GTGGCC.GT"),
                              Groupe = c("FL", "FL", "FL", "FL",
                                         "LL", "LL", "LL", "LL"))
vcf_filtered_GT_long %>% select(Genotype) %>% unique() # Il y a des A/A et des A|A soit 21 alors qu'il ne devrait y avoir que 4**2=16 max
library(stringr)
# On change G|G en G/G
vcf_filtered_GT_long <- vcf_filtered_GT_long %>% mutate(Genotype = str_replace_all(Genotype, "\\|", "/"))
vcf_filtered_GT_long %>% select(Genotype) %>% unique() # On a 16 combinaison differentes.

vcf_filtered_GT_long <- vcf_filtered_GT_long %>% left_join(Individus_groupe, by = "Individu")
# Pusique nous avons moins de 5 individus par groupe nous utiliserons un test de fisher pour comparer nos frequence de genotypes.
# Il nous faut au moins 2 genotype pour différent pour que le test de fisher fonctionne
# Hors ce n'est pas le cas de toute mes positions
vcf_filtered_GT_long %>% filter(POS == 5434858) %>% with(table(Genotype, Groupe))


###################
#     ALLELES     #
###################
vcf_dosage <- vcf_filtered_GT_long %>%
  mutate(Genotype = str_replace_all(Genotype, "\\|", "/")) %>%
  separate(
    Genotype,
    into = c("A1", "A2"),
    sep = "/"
  )

tests_logistiques <- vcf_dosage %>%
  group_by(POS) %>%
  group_modify(~ {
    
    dat <- .x %>%
      filter(!is.na(A1), !is.na(A2))
    
    alleles <- sort(unique(c(dat$A1, dat$A2)))
    
    # On conserve les SNP bialléliques
    if (length(alleles) != 2 || n_distinct(dat$Groupe) != 2) {
      return(tibble(p_value = NA_real_))
    }
    
    allele_alt <- alleles[2]
    
    dat <- dat %>%
      mutate(
        dosage = as.integer(A1 == allele_alt) +
          as.integer(A2 == allele_alt),
        Groupe = factor(Groupe)
      )
    
    if (n_distinct(dat$dosage) < 2) {
      return(tibble(p_value = NA_real_))
    }
    
    model <- glm(
      Groupe ~ dosage,
      data = dat,
      family = binomial()
    )
    
    tibble(
      p_value = coef(summary(model))["dosage", "Pr(>|z|)"]
    )
  }) %>%
  ungroup() %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH")
  )
# Nous souhaitons effectuer un Manhattan plot pour visualiser nos données
seuil <- -log10(0.05)
tests_logistiques$log_p_value <- -log10(tests_logistiques$p_value)
ggplot(tests_logistiques, aes(x=POS, y= log_p_value, colour = log_p_value)) +
  geom_point() +
  scale_colour_gradient(low = "black", high = 'red') +
  geom_hline(yintercept = seuil, color = "red") +
  labs (title = "Manhattan plot du chromosome 17 de G gallus",
        x = "Position sur le chromosome 17 (bp)",
        y = expression(-log[10](p-value)))

significant_position_allele <- tests_logistiques$POS[which(tests_logistiques$log_p_value > seuil)]
length(significant_position_allele) # Nous avons 0 position significative pour la régression logistiques des alleles.


###################################
#    GENOTYPE  ####
############################################################################
# Il faut donc filtrer mes positions ayant moins de 2 génotype
vcf_filtered_GT_long <- vcf_filtered_GT_long %>%
  group_by(POS) %>%
  filter(n_distinct(Genotype, na.rm = TRUE) >= 2) %>%
  ungroup()
# Nous effectuons le test de fisher pour chaque position.
tests_fisher <- vcf_filtered_GT_long %>%
  group_by(POS) %>%
  summarise(
    p_value = fisher.test(table(Genotype, Groupe))$p.value,
  )
nrow(tests_fisher) # Nous effectuons donc 237 tests

# Pour prendre en compte ces tests multiple on modifiera notre seuil de p_value avec une correction de Bonferroni
# Nous souhaitons effectuer un Manhattan plot pour visualiser nos données
seuil <- -log10(0.05)

tests_fisher <- tests_fisher %>%
  mutate(
    p_value_BH = p.adjust(p_value, method = "BH")
  )
tests_fisher$log_p_value_BH <- -log10(tests_fisher$p_value_BH)
tests_fisher$log_p_value <- -log10(tests_fisher$p_value)
ggplot(tests_fisher, aes(x=POS, y=log_p_value, colour = log_p_value)) +
  geom_point() +
  scale_colour_gradient(low = "black", high = 'red') +
  geom_hline(yintercept = seuil, color = "red") +
  labs (title = "Manhattan plot du chromosome 17 de G gallus",
        x = "Position sur le chromosome 17 (bp)",
        y = expression(-log[10](p-value)))

significant_position_GT <- tests_fisher$POS[which(tests_fisher$log_p_value > seuil)]
length(significant_position_GT) # Nous avons 38 position significative.  
