###------------Bennett et al., 2026 Journal of Physiology--------------------------------------------------
###-----Prepare the correlations with calculating the inter and intra-correlations after merging-----------
# I need to perform PCA analysis before the batch effect correction
library(readxl)
#Load all the pre-processed data from Dominik's data
liver_exp1 <- read_xlsx("DataPreprocesse_Exp1_LIVER.xlsx")
muscle_exp1 <- read_xlsx("DataPreprocesse_Exp1_MUSCLE.xlsx")
serum_exp1 <- read_xlsx("DataPreprocesse_Exp1_SERUM.xlsx")

#Load also the annotation files, which are all in the C sheets in these excels
liver_exp1_ann <- read_xlsx("DataPreprocesse_Exp1_LIVER.xlsx", sheet = "SampleInfo")
muscle_exp1_ann <- read_xlsx("DataPreprocesse_Exp1_MUSCLE.xlsx", sheet = "SampleInfo")
serum_exp1_ann <- read_xlsx("DataPreprocesse_Exp1_SERUM.xlsx", sheet = "SampleInfo")

###-----Order the files by the metabolite class name alphabetically----------------------------------------
liver2  <- liver_exp1[order(liver_exp1$SUPER_PATHWAY),]
liver2
muscle2  <- muscle_exp1[order(muscle_exp1$SUPER_PATHWAY),]
muscle2
serum2 <- serum_exp1[order(serum_exp1$SUPER_PATHWAY),]
serum2

###-Extract the column with the metabolite classes from the liver dataset in order to make the complex heatmap
###---------------------------with the combined correlation---------------------------------------------------
super_pathway_l <- unlist(liver2[,4])
super_pathway_l
super_pathway_m <- unlist(muscle2[,4])
super_pathway_m
super_pathway_s <- unlist(serum2[,4])
super_pathway_s

###-------------------------------Extract the name of the metabolites--------------------------------
names_l <- liver2[,6]
names_m <- muscle2[,6]
names_s <- serum2[,6]

table(super_pathway)
###---------------------Remove additional information from the datasets------------------------------
liver3 <- liver2[,-1:-8]
muscle3 <- muscle2[,-1:-8]
serum3 <- serum2[,-1:-8]  

###---------------------------Extract the names of the samples to rename th columns of the datasets---
liver_id <- liver_exp1_ann[,6]
muscle_id <- muscle_exp1_ann[,6]
serum_id <- serum_exp1_ann[,7]

####--------------------------Rename the columns------------------------------------------------------
colnames(liver3) <- unlist(liver_id)
colnames(muscle3) <- unlist(muscle_id)
colnames(serum3) <- unlist(serum_id)

###---Exclude the liver and muscle samples that we will not use in LIVER(OCM3 & YEM4) and MUSCLE (OCM3)
###---These samples are outliers based on pehnotypical measurements-----------------------------------
liver4 <- liver3[, !colnames(liver3) %in% c("OCM3-L", "YEM4-L", "YCE6-L")]
muscle4 <- muscle3[, !colnames(muscle3) %in% c("OCM3-M", "YEM4-M", "YCE6-M")]

#### Prepare to split the datasets for all tissues between young and old
liver_y <- liver4[,grep("^Y",colnames(liver4))]
colnames(liver_y)
liver_ys <- cbind(liver_y[,1:3], liver_y[,7:9], liver_y[,13:15], liver_y[,18:19])
colnames(liver_ys)
liver_ye <- cbind(liver_y[,4:6], liver_y[,10:12], liver_y[,16:17], liver_y[,20:22])
colnames(liver_ye)
liver_o <- liver4[, grep("^O", colnames(liver4))]
colnames(liver_o)
liver_os <- cbind(liver_o[,1:3], liver_o[,6:8], liver_o[,12], liver_o[,16:17])
colnames(liver_os)
liver_oe <- cbind(liver_o[,4:5], liver_o[,9:11], liver_o[,13:15], liver_o[,18:20])
colnames(liver_oe)

muscle_y <- muscle4[,grep("^Y",colnames(muscle4))]
colnames(muscle_y)
muscle_ys <- cbind(muscle_y[,1:3], muscle_y[,7:9], muscle_y[,13:15], muscle_y[,18:19])
colnames(muscle_ys)
muscle_ye <- cbind(muscle_y[,4:6], muscle_y[,10:12], muscle_y[,16:17], muscle_y[,20:22])
colnames(muscle_ye)
muscle_o <- muscle4[, grep("^O", colnames(muscle4))]
colnames(muscle_o)
muscle_os <- cbind(muscle_o[,1:3], muscle_o[,6:8], muscle_o[,12], muscle_o[,16:17])
colnames(muscle_os)
muscle_oe <- cbind(muscle_o[,4:5], muscle_o[,9:11], muscle_o[,13:15], muscle_o[,18:20])
colnames(muscle_oe)

colnames(serum3)
serum_y <- cbind(serum3[,1:6], serum3[,12:17],  serum3[,24:29], serum3[,35:39])
colnames(serum_y)
serum_ys <- cbind(serum_y[,1:3], serum_y[,7:9], serum_y[,13:15], serum_y[,19:20])
colnames(serum_ys)
serum_ye <- cbind(serum_y[,4:6], serum_y[,10:12], serum_y[,16:18], serum_y[,21:23])
colnames(serum_ye)
serum_ye <- serum_ye[,-8]
colnames(serum_o)
serum_o <-cbind(serum3[,7:11], serum3[,18:23],  serum3[,30:34], serum3[,40:44])
serum_os <- cbind(serum_o[,1:3], serum_o[,6:8], serum_o[,13], serum_o[,17:18])
colnames(serum_os)
serum_oe <- cbind(serum_o[,4:5], serum_o[,9:11], serum_o[,14:16], serum_o[,19:21])
colnames(serum_oe)

#Remove sample 12 because it is not included in the other tissues probably it is OCM3-S
serum_o <- serum_o[,-12]
colnames(serum_o)

# Transpose the groups
liver_yst <- t(liver_ys)
muscle_yst <- t(muscle_ys)
serum_yst <- t(serum_ys)

liver_yet <- t(liver_ye)
muscle_yet <- t(muscle_ye)
serum_yet <- t(serum_ye)

liver_ost <- t(liver_os)
muscle_ost <- t(muscle_os)
serum_ost <- t(serum_os)

liver_oet <- t(liver_oe)
muscle_oet <- t(muscle_oe)
serum_oet <- t(serum_oe)

###------------Merge the groups young and old for each dataset--------------------------------------------
young_s <- cbind(liver_yst, muscle_yst, serum_yst)
young_e <-cbind(liver_yet, muscle_yet, serum_yet)

old_s <- cbind(liver_ost, muscle_ost, serum_ost)
old_e <- cbind(liver_oet, muscle_oet, serum_oet)

super_pathway <- c(super_pathway_l, super_pathway_m, super_pathway_s)
super_pathway

names_l <- unlist(names_l)
names_m <- unlist(names_m)
names_s <- unlist(names_s)
names_all <- c(names_l, names_m,names_s)

tissue <- c(rep("Liver",986), rep("Muscle", 783),rep("Serum", 851))
tissues <- c(paste0("Liver_", 1:986), paste0("Muscle_", 1:783), paste0("Serum_", 1:851))

###--Prepare the colnames for the total correlations in YS------------------------------------
colnames(young_s) <- super_pathway
colnames(young_s) <- tissues
colnames(young_s) <- names_all
###--Prepare the colnames for the total correlations in YE------------------------------------
colnames(young_e) <- super_pathway
colnames(young_e) <- tissues
colnames(young_e) <- names_all
###--Prepare the colnames for the total correlations in OS------------------------------------
colnames(old_s) <-super_pathway
colnames(old_s) <-tissues
colnames(old_s) <-names_all
###--Prepare the colnames for the total correlations in OE------------------------------------
colnames(old_e) <-super_pathway
colnames(old_e) <-tissues
colnames(old_e) <-names_all
#Perform pairwise correlation plots
young_cor <- rcorr(young_s, method = "pearson")
young_cor
colnames(young_cor) <- super_pathway
colnames(young) <- tissues
colnames(young) <- names_all

###------Perform Pearson correlations------------------------------------------------------------------------------
###-----Separate the 4 groups and perform Pearson correlation of the merged Livr-Serum-Muscle datasets-------------
library(Hmisc)
#YOUNG & OLD
coeffs_y <- rcorr(young_s, type="pearson")[[1]]
coeffs_y

coeffs_y <- rcorr(young_e, type="pearson")[[1]]
coeffs_y

coeffs_o <- rcorr(old_s, type="pearson")[[1]]
coeffs_o

coeffs_o <- rcorr(old_e, type="pearson")[[1]]
coeffs_o

pvalues_y <- rcorr(young_s, type = "pearson")[[3]]
pvalues_y

pvalues_y <- rcorr(young_e, type = "pearson")[[3]]
pvalues_y

pvalues_o <- rcorr(old_s, type = "pearson")[[3]]
pvalues_o

pvalues_o <- rcorr(old_e, type = "pearson")[[3]]
pvalues_o
#I will put zeros in the half lower triangle of the correlation matrix and the pvalues
coeffs_y[lower.tri(coeffs_y)] <-"N/A"
pvalues_y[lower.tri(pvalues_y)] <- "N/A"

coeffs_o[lower.tri(coeffs_o)] <- "N/A"
pvalues_o[lower.tri(pvalues_o)] <- "N/A"

#For the filtered OLD
df_o = data.frame(from = rep(rownames(coeffs_o), times = ncol(coeffs_o)),
                  to = rep(colnames(coeffs_o), each= nrow(coeffs_o)),
                  values= as.vector(coeffs_o),
                  stringsAsFactors = FALSE)
df_o

df1_o = data.frame(from = rep(rownames(pvalues_o), times = ncol(pvalues_o)),
                   to = rep(colnames(pvalues_o), each= nrow(pvalues_o)),
                   values= as.vector(pvalues_o),
                   stringsAsFactors = FALSE)
df1_o

#For the filtered YOUNG
df_y = data.frame(from = rep(rownames(coeffs_y), times = ncol(coeffs_y)),
                  to = rep(colnames(coeffs_y), each= nrow(coeffs_y)),
                  values= as.vector(coeffs_y),
                  stringsAsFactors = FALSE)
df_y

df1_y = data.frame(from = rep(rownames(pvalues_y), times = ncol(pvalues_y)),
                   to = rep(colnames(pvalues_y), each= nrow(pvalues_y)),
                   values= as.vector(pvalues_y),
                   stringsAsFactors = FALSE)

df2_y <- cbind(df_y, df1_y$values)
df2_o <- cbind(df_o, df1_o$values)
df2_o

#Filter all the zeros because are duplicated correlations
df3_y <- df2_y %>% filter (!df2_y$values =="N/A")
df3_o <- df2_o %>% filter (!df2_o$values =="N/A")

df1_y

df2_y <- cbind(df_y, df1_y$values)
df2_y
df2_o <- cbind(df_o, df1_o$values)
df2_o

#Filter all the zeros because are duplicated correlations
df3_y <- df2_y %>% filter (!df2_y$values =="N/A")
df3_o <- df2_o %>% filter(!df2_o$values == "N/A")

#multiple hypothesis-testing corrected p-values in the half matrix
adjusted_p_values <- p.adjust(df3_y$`df1_y$values`, method="fdr")
df4_y <- cbind(df3_y, adjusted_p_values)
df4_y

adjusted_p_values <- p.adjust(df3_o$`df1_o$values`, method="fdr")
df4_o <- cbind(df3_o, adjusted_p_values)
df4_o

#Filtering using FDR pvalues
df4_y_f <- df4_y %>% filter(df4_y$`df1_y$values` < 0.001)
df4_o_f <- df4_o %>% filter(df4_o$`df1_o$values` <0.001)

#Produce the whole matrix of correlations with the SUPER_PATHWAY information and the metabolite_Number
super_pathway_matrix <- df4_y_f
tissue_node_matrix <- df4_y_f
met_names_matrix <- df4_y_f

super_pathway_matrix_o <- df4_o_f
tissue_node_matrix_o <- df4_o_f
met_names_matrix_o <- df4_o_f

#Merge the 3 matrices and save the output of the correlations
final_ye <- cbind(tissue_node_matrix, met_names_matrix, super_pathway_matrix)
final_ye
write.table(final_ys, "YOUNG_SEDENTARY_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t", row.names = FALSE)

final_ys <- cbind(tissue_node_matrix, met_names_matrix, super_pathway_matrix)
final_ys
write.table(final_ye, "YOUNG_EXERCISE_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t", row.names = FALSE)

final_os <- cbind(tissue_node_matrix_o, met_names_matrix_o, super_pathway_matrix_o)
final_os
write.table(final_os, "OLD_SEDENTARY_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t", row.names = FALSE)

final_oe <- cbind(tissue_node_matrix_o, met_names_matrix_o, super_pathway_matrix_o)
final_oe
write.table(final_oe, "OLD_EXERCISE_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t", row.names = FALSE)

###-------------Panel 5a-----------------------------------------------------------------------------------
###-------------Measure the number of inter-organ correlations with pvalue < 0.001-------------------------
all_correl_ys <-read.csv("YOUNG_SEDENTARY_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t")
all_correl_es <- read.csv("YOUNG_EXERCISE_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t")
all_correl_os <- read.csv("OLD_SEDENTARY_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t")
all_correl_oe <- read.csv("OLD_EXERCISE_PVALUE_0.001_correlations_LIVER_MUSCLE_SERUM.txt", sep="\t")

###-------------Count all the interactions between Liver:Muscle; Liver:Serum; Muscle:Serum-----------------
###-------------Count the interactions for each group------------------------------------------------------
library(stringr)
###----------------------YS:YOUNG SEDENTARY----------------------------------------------------------------

hepatic_muscle_int <- all_correl_ys %>% filter(all_correl_ys$from == "Liver_*" & all_correl_ys$to == "Muscle_*")
hepatic_muscle_int <- all_correl_ys %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Muscle_\\d+"))
muscle_hepatic_int <- all_correl_ys %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Muscle 1070 correlations

hepatic_serum_int <- all_correl_ys %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Serum_\\d+"))
serum_hepatic_int <- all_correl_ys %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Serum 2850 correlations

muscle_serum_int <- all_correl_ys %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Serum_\\d+"))
serum_muscle_int <- all_correl_ys %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Muscle_\\d+"))
### Muscle:Serum 900 correlations
### Overview of inter-organ correlations
### Young sedentary have Liver:Muscle: 1070 interactions, Liver:Serum 2850 interactions, Muscle:Serum 900 interactions

###---Calculate also the intra-organ correlations for this condition-----------------------------------
hepatic_hepatic_int <- all_correl_ys %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Liver 7430 correlations
muscle_muscle_int <- all_correl_ys %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Muscle_\\d+"))
### Muscle:Muscle 1560 correlations
serum_serum_int <- all_correl_ys %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Serum_\\d+"))
### Serum:Serum 2088 correlations 
### Overview of intra-organ correlations
### Young sedentary have Liver:Liver 7430 interactions, Muscle:Muscle 1560 interactions, Serum:Serum 2088 interactions

####--------------------------YE:YOUNG EXERCISE------------------------------------------------------------

hepatic_muscle_int <- all_correl_es %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Muscle_\\d+"))
muscle_hepatic_int <- all_correl_es %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Muscle 1031 correlations

hepatic_serum_int <- all_correl_es %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Serum_\\d+"))
serum_hepatic_int <- all_correl_es %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Serum 3727 correlations

muscle_serum_int <- all_correl_es %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Serum_\\d+"))
serum_muscle_int <- all_correl_es %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Muscle_\\d+"))
### Muscle:Serum 743 correlations
### Overview of inter-organ correlations
### Young exercise have Liver:Muscle: 1031 interactions, Liver:Serum 3727 interactions, Muscle:Serum 743 interactions

hepatic_hepatic_int <- all_correl_es %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Liver  3850 correlations
muscle_muscle_int <- all_correl_es %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Muscle_\\d+"))
### Muscle:Muscle 1466 correlations
serum_serum_int <- all_correl_es %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Serum_\\d+"))
### Serum:Serum 3879 correlations
### Overview of intra-organ correlations
### Young exercise have Liver:Liver 3850 interactions, Muscle:Muscle 1466 interactions, Serum:Serum 3879 interactions

#####-----------------------------OS:OLD SEDENTARY----------------------------------------------------------------------

hepatic_muscle_int <- all_correl_os %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Muscle_\\d+"))
muscle_hepatic_int <- all_correl_os %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Muscle 1076 correlations 

hepatic_serum_int <- all_correl_os %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Serum_\\d+")) 
serum_hepatic_int <- all_correl_os %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Serum 1584 correlations

muscle_serum_int <- all_correl_os %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Serum_\\d+")) 
serum_muscle_int <- all_correl_os %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Muscle_\\d+"))
### Muscle:Serum 661 correlations
### Overview of intra-organ correlations
### Old sedentary have Liver:Muscle: 1076 interactions, Liver:Serum 1584 interactions, Muscle:Serum 661 interactions

hepatic_hepatic_int <- all_correl_os %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Liver_\\d+"))
### 2589 interactions
muscle_muscle_int <- all_correl_os %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Muscle_\\d+"))
### 662 interactions
serum_serum_int <- all_correl_os %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Serum_\\d+"))
### 1626 interactions
### Overview of intra-organ correlations
### Old sedentary have Liver:Liver 2589 interactions, Muscle:Muscle 662 interactions, Serum:Serum 1626 interactions

###----------------------------OE:OLD EXERCISE------------------------------------------------------------

hepatic_muscle_int <- all_correl_oe %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Muscle_\\d+"))
muscle_hepatic_int <- all_correl_oe %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Muscle 1492 correlations

hepatic_serum_int <- all_correl_oe %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Serum_\\d+")) 
serum_hepatic_int <- all_correl_oe %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Serum 2145 correlations

muscle_serum_int <- all_correl_oe %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Serum_\\d+"))
serum_muscle_int <- all_correl_oe %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Muscle_\\d+"))
### Muscle:Serum 1366 correlations
### Overview of inter-organ correlations
### Old exercise have Liver:Muscle 1492 interactions, Liver:Serum 2145 interactions, Muscle:Serum 1366 interactions

hepatic_hepatic_int <- all_correl_oe %>%
  filter(str_detect(from, "^Liver_\\d+") & str_detect(to, "^Liver_\\d+"))
### Liver:Liver 3158 correlations
muscle_muscle_int <- all_correl_oe %>%
  filter(str_detect(from, "^Muscle_\\d+") & str_detect(to, "^Muscle_\\d+"))
### Muscle:Muscle 2002 correlations
serum_serum_int <- all_correl_oe %>%
  filter(str_detect(from, "^Serum_\\d+") & str_detect(to, "^Serum_\\d+"))
### Serum:Serum 1728 correlations
### Overview of intra-organ correlations
### Old exercise have Liver:Liver 3158 interactions, Muscle:Muscle 2002 interactions, Serum:Serum 1728 interactions

###------------Panel 5a: Chord Diagrams-----------------------------------------------------------------------------
###You need to exhange the negative values with 0 and the positive with 1 for the correlations and add an extra column with this info

result <- ifelse(hepatic_muscle_int$values < 0, 0, 1)
hepatic_muscle_int1 <- cbind(hepatic_muscle_int, result)

result <- ifelse(hepatic_serum_int$values < 0, 0, 1)
hepatic_serum_int1 <- cbind(hepatic_serum_int, result)

result <- ifelse(muscle_serum_int$values < 0, 0, 1)
muscle_serum_int1 <- cbind(muscle_serum_int, result)

# Merge the information from the columns
hepatic_muscle_int1$Merged <- paste(hepatic_muscle_int1$from, 
                                    hepatic_muscle_int1$to.2, hepatic_muscle_int1$result, sep = "_")
hepatic_serum_int1$Merged <- paste(hepatic_serum_int1$from, 
                                   hepatic_serum_int1$to.2, hepatic_serum_int1$result, sep = "_")
muscle_serum_int1$Merged <- paste(muscle_serum_int1$from, 
                                  muscle_serum_int1$to.2, muscle_serum_int1$result, sep = "_")

#Remove duplicates from the merged column
hepatic_muscle_int2 <- hepatic_muscle_int1[!duplicated(hepatic_muscle_int1$Merged), ]

hepatic_serum_int2 <- hepatic_serum_int1[!duplicated(hepatic_serum_int1$Merged), ]

muscle_serum_int2 <- muscle_serum_int1[!duplicated(muscle_serum_int1$Merged), ]

# Find the unique metabolites interacting between each tissue for each case
unique_L <- unique(hepatic_muscle_int2$from)
unique_M <- unique(hepatic_muscle_int2$to)

unique_L <- unique(hepatic_serum_int2$from)
unique_S <- unique(hepatic_serum_int2$to)

unique_M <- unique(muscle_serum_int2$from)
unique_S <- unique(muscle_serum_int2$to)

result_liver_muscle <- hepatic_muscle_int2 %>%
  group_by(from.2, to.2) %>%
  summarise(
    num_positive = sum(values > 0),
    num_negative = sum(values < 0)
  )
result_liver_muscle

result_muscle_serum <- muscle_serum_int2 %>%
  group_by( from.2, to.2) %>%
  summarise(
    num_positive = sum(values > 0),
    num_negative = sum(values < 0)
  )
result_muscle_serum

result_serum_liver <- hepatic_serum_int2 %>%
  group_by( from.2, to.2) %>%
  summarise(
    num_positive = sum(values > 0),
    num_negative = sum(values < 0)
  )
result_serum_liver

# Modify column names by adding a letter and underscore
result_liver_muscle[["from.2"]] <- paste0(prefix, result_liver_muscle[["from.2"]])
result_liver_muscle[["to.2"]] <- paste0(prefix_M, result_liver_muscle[["to.2"]])
result_liver_muscle

result_muscle_serum[["from.2"]] <- paste0(prefix_M, result_muscle_serum[["from.2"]])
result_muscle_serum[["to.2"]] <- paste0(prefix_S, result_muscle_serum[["to.2"]])
result_muscle_serum

result_serum_liver[["from.2"]] <- paste0(prefix_S, result_serum_liver[["from.2"]])
result_serum_liver[["to.2"]] <- paste0(prefix, result_serum_liver[["to.2"]])
result_serum_liver

###----------------------------------------YS--------------------------------------------
sender <- c(rep("Liver", 54), rep("Muscle", 49), rep("Serum", 61))
receiver <- c(rep("Muscle", 54), rep("Serum", 49), rep("Liver", 61))
result_inter <- rbind(result_liver_muscle, result_muscle_serum, result_serum_liver)
result_inter2 <- cbind(sender, receiver, result_inter)
###---------------------------------------YE---------------------------------------------
sender <- c(rep("Liver", 59), rep("Muscle", 53), rep("Serum", 64))
receiver <- c(rep("Muscle", 59), rep("Serum", 53), rep("Liver", 64))
result_inter <- rbind(result_liver_muscle, result_muscle_serum, result_serum_liver)
result_inter2 <- cbind(sender, receiver, result_inter)
###----------------------------------------OS--------------------------------------------
sender <- c(rep("Liver", 60), rep("Muscle", 56), rep("Serum", 56))
receiver <- c(rep("Muscle", 60), rep("Serum", 56), rep("Liver", 56))
result_inter <- rbind(result_liver_muscle, result_muscle_serum, result_serum_liver)
result_inter
result_inter2 <- cbind(sender, receiver, result_inter)

###-----------------------------------------OE-------------------------------------------
sender <- c(rep("Liver", 58), rep("Muscle", 60), rep("Serum", 56))
receiver <- c(rep("Muscle",58), rep("Serum", 60), rep("Liver", 56))
result_inter <- rbind(result_liver_muscle, result_muscle_serum, result_serum_liver)
result_inter
result_inter2 <- cbind(sender, receiver, result_inter)

library(readxl)
###------------------Load all the pre-processed data from Dominik's data-----------------
liver_exp1 <- read_xlsx("DataPreprocesse_Exp1_LIVER.xlsx")
muscle_exp1 <- read_xlsx("DataPreprocesse_Exp1_MUSCLE.xlsx")
serum_exp1 <- read_xlsx("DataPreprocesse_Exp1_SERUM.xlsx")

###--------------- order the files by the metabolite class name alphabetically----------
liver2  <- liver_exp1[order(liver_exp1$SUPER_PATHWAY),]
liver2
muscle2  <- muscle_exp1[order(muscle_exp1$SUPER_PATHWAY),]
muscle2
serum2 <- serum_exp1[order(serum_exp1$SUPER_PATHWAY),]
serum2

###-----Extract the column with the metabolite classes from each dataset in order to make the circular plot
super_pathway_l <- unlist(liver2[,4])
super_pathway_l
super_pathway_m <- unlist(muscle2[,4])
super_pathway_m
super_pathway_s <- unlist(serum2[,4])
super_pathway_s

###--------merge the different super_pathway from all tissues from liver-muscle-serum----------
###--------we need to use as a sector the sum of all of metabolites for all tissues------------
super_pathway_l <-unlist(super_pathway_l)
super_pathway_m <- unlist(super_pathway_m)
super_pathway_s <- unlist(super_pathway_s)
super_pathway_l <- paste0(prefix, super_pathway_l) 
super_pathway_m <- paste0(prefix_M, super_pathway_m)
super_pathway_s <- paste0(prefix_S, super_pathway_s)
super_pathway_all <- c(super_pathway_l, super_pathway_m, super_pathway_s)
super_pathway_all
table(super_pathway_all)

###------Chord Diagram for YS: Young Sedentary---------------------------------------------------
###------------------check all the correlations for inter-organ interactions---------------------
df6_asc <- cbind((super_pathway_all), rev(super_pathway_all))
tissue_order <- c(rep("Liver", 721), rep("Muscle", 510), rep("Serum", 739))

df6_AL <- all_correl_ys[,11:15]

chordDiagram(
  df6_asc,
  order = super_pathway_all,
  grid.col = setNames(rep(brewer.pal(8, name="Paired"), 3), c("L_Amino Acid", "L_Carbohydrate", "L_Cofactors and Vitamins", "L_Energy", "L_Lipid", "L_Nucleotide", "L_Peptide", "L_Xenobiotics",
                                                              "M_Amino Acid", "M_Carbohydrate", "M_Cofactors and Vitamins", "M_Energy", "M_Lipid", "M_Nucleotide", "M_Peptide", "M_Xenobiotics",
                                                              "S_Amino Acid", "S_Carbohydrate", "S_Cofactors and Vitamins", "S_Energy", "S_Lipid", "S_Nucleotide", "S_Peptide", "S_Xenobiotics")),
  col = ifelse(df6_AL$values.2 > 0, "#FB9A99", "#A6CEE3"),
  transparency = 1,
  annotationTrack = c("grid"),
  annotationTrackHeight = c(0.1, 0.1),
  link.largest.ontop = FALSE,
  preAllocateTracks = list(
    track.height = 0.04,
    track.margin = c(0.05, 0)
  )
)

#Set up the connections for positive and negative separately since you have counted them and add them on top
result_in1 <- result_inter2[,-1:-2]
result_in3 <- result_in1[,-4]
result_in2 <- result_inter2[,-1:-2]
result_in4 <- result_in2[,-3]

#duplicate all the correlations
result_in3$num_positive <- result_in3$num_positive*2
result_in4$num_negative <- result_in4$num_negative*2

for(i in 1:nrow(result_in3)) {
  link <- result_in3[i, ]
  circos.link(link[[1]], c(0, link[[3]]), link[[2]], c(0, link[[3]]), col = add_transparency("#FB9A99",0.6), border = NA)
}

for(i in 1:nrow(result_in4)) {
  link <- result_in4[i, ]
  circos.link(max(link[[1]]), c(0, link[[3]]), link[[2]], c(0, link[[3]]), col =add_transparency("#A6CEE3",0.8), border = NA)
} 

# Add an outer sector
highlight.sector(super_pathway_l, track.index = 1, col = "#661100", 
                 text = "Liver", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_m, track.index = 1, col = "#AA4499", 
                 text = "Muscle", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_s, track.index = 1, col = "#CC6677", 
                 text = "Serum", cex = 3, text.col = "Black", niceFacing = TRUE) 

###-------Chord diagram for YE: Young Exercise----------------------------------------------------------------------
df6_asc <- cbind((super_pathway_all), rev(super_pathway_all))
tissue_order <- c(rep("Liver", 721), rep("Muscle", 510), rep("Serum", 739))

df6_AL <- all_correl_ye[,11:15]

chordDiagram(
  df6_asc,
  order = super_pathway_all,
  grid.col = setNames(rep(brewer.pal(8, name="Paired"), 3), c("L_Amino Acid", "L_Carbohydrate", "L_Cofactors and Vitamins", "L_Energy", "L_Lipid", "L_Nucleotide", "L_Peptide", "L_Xenobiotics",
                                                              "M_Amino Acid", "M_Carbohydrate", "M_Cofactors and Vitamins", "M_Energy", "M_Lipid", "M_Nucleotide", "M_Peptide", "M_Xenobiotics",
                                                              "S_Amino Acid", "S_Carbohydrate", "S_Cofactors and Vitamins", "S_Energy", "S_Lipid", "S_Nucleotide", "S_Peptide", "S_Xenobiotics")),
  col = ifelse(df6_AL$values.2 > 0, "#FB9A99", "#A6CEE3"),
  transparency = 1,
  annotationTrack = c("grid"),
  annotationTrackHeight = c(0.1, 0.1),
  link.largest.ontop = FALSE,
  preAllocateTracks = list(
    track.height = 0.04,
    track.margin = c(0.05, 0)
  )
)

#Set up the connections for positive and negative separately since you have counted them and add them on top
result_in1 <- result_inter2[,-1:-2]
result_in3 <- result_in1[,-4]
result_in2 <- result_inter2[,-1:-2]
result_in4 <- result_in2[,-3]

#duplicate all the correlations
result_in3$num_positive <- result_in3$num_positive*2
result_in4$num_negative <- result_in4$num_negative*2

for(i in 1:nrow(result_in3)) {
  link <- result_in3[i, ]
  circos.link(link[[1]], c(0, link[[3]]), link[[2]], c(0, link[[3]]), col = add_transparency("#FB9A99",0.6), border = NA)
}

for(i in 1:nrow(result_in4)) {
  link <- result_in4[i, ]
  circos.link(max(link[[1]]), c(0, link[[3]]), link[[2]], c(0, link[[3]]), col =add_transparency("#A6CEE3",0.8), border = NA)
} 

# Add an outer sector
highlight.sector(super_pathway_l, track.index = 1, col = "#661100", 
                 text = "Liver", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_m, track.index = 1, col = "#AA4499", 
                 text = "Muscle", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_s, track.index = 1, col = "#CC6677", 
                 text = "Serum", cex = 3, text.col = "Black", niceFacing = TRUE) 

###------Chord Diagram for OS: OLD Sedentary---------------------------------------------------
###------------------check all the correlations for inter-organ interactions---------------------
df6_asc <- cbind((super_pathway_all), rev(super_pathway_all))
tissue_order <- c(rep("Liver", 721), rep("Muscle", 510), rep("Serum", 739))

df6_AL <- all_correl_os[,11:15]

chordDiagram(
  df6_asc,
  order = super_pathway_all,
  grid.col = setNames(rep(brewer.pal(8, name="Paired"), 3), c("L_Amino Acid", "L_Carbohydrate", "L_Cofactors and Vitamins", "L_Energy", "L_Lipid", "L_Nucleotide", "L_Peptide", "L_Xenobiotics",
                                                              "M_Amino Acid", "M_Carbohydrate", "M_Cofactors and Vitamins", "M_Energy", "M_Lipid", "M_Nucleotide", "M_Peptide", "M_Xenobiotics",
                                                              "S_Amino Acid", "S_Carbohydrate", "S_Cofactors and Vitamins", "S_Energy", "S_Lipid", "S_Nucleotide", "S_Peptide", "S_Xenobiotics")),
  col = ifelse(df6_AL$values.2 > 0, "#FB9A99", "#A6CEE3"),
  transparency = 1,
  annotationTrack = c("grid"),
  annotationTrackHeight = c(0.1, 0.1),
  link.largest.ontop = FALSE,
  preAllocateTracks = list(
    track.height = 0.04,
    track.margin = c(0.05, 0)
  )
)

#Set up the connections for positive and negative separately since you have counted them and add them on top
result_in1 <- result_inter2[,-1:-2]
result_in3 <- result_in1[,-4]
result_in2 <- result_inter2[,-1:-2]
result_in4 <- result_in2[,-3]

#duplicate all the correlations
result_in3$num_positive <- result_in3$num_positive*2
result_in4$num_negative <- result_in4$num_negative*2

for(i in 1:nrow(result_in3)) {
  link <- result_in3[i, ]
  circos.link(link[[1]], c(0, link[[3]]), link[[2]], c(0, link[[3]]), col = add_transparency("#FB9A99",0.6), border = NA)
}

for(i in 1:nrow(result_in4)) {
  link <- result_in4[i, ]
  circos.link(max(link[[1]]), c(0, link[[3]]), link[[2]], c(0, link[[3]]), col =add_transparency("#A6CEE3",0.8), border = NA)
} 

# Add an outer sector
highlight.sector(super_pathway_l, track.index = 1, col = "#661100", 
                 text = "Liver", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_m, track.index = 1, col = "#AA4499", 
                 text = "Muscle", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_s, track.index = 1, col = "#CC6677", 
                 text = "Serum", cex = 3, text.col = "Black", niceFacing = TRUE) 

###------Chord Diagram for OE: OLD Exercise---------------------------------------------------
###------------------check all the correlations for inter-organ interactions---------------------
df6_asc <- cbind((super_pathway_all), rev(super_pathway_all))
tissue_order <- c(rep("Liver", 721), rep("Muscle", 510), rep("Serum", 739))

df6_AL <- all_correl_oe[,11:15]

chordDiagram(
  df6_asc,
  order = super_pathway_all,
  grid.col = setNames(rep(brewer.pal(8, name="Paired"), 3), c("L_Amino Acid", "L_Carbohydrate", "L_Cofactors and Vitamins", "L_Energy", "L_Lipid", "L_Nucleotide", "L_Peptide", "L_Xenobiotics",
                                                              "M_Amino Acid", "M_Carbohydrate", "M_Cofactors and Vitamins", "M_Energy", "M_Lipid", "M_Nucleotide", "M_Peptide", "M_Xenobiotics",
                                                              "S_Amino Acid", "S_Carbohydrate", "S_Cofactors and Vitamins", "S_Energy", "S_Lipid", "S_Nucleotide", "S_Peptide", "S_Xenobiotics")),
  col = ifelse(df6_AL$values.2 > 0, "#FB9A99", "#A6CEE3"),
  transparency = 1,
  annotationTrack = c("grid"),
  annotationTrackHeight = c(0.1, 0.1),
  link.largest.ontop = FALSE,
  preAllocateTracks = list(
    track.height = 0.04,
    track.margin = c(0.05, 0)
  )
)

#Set up the connections for positive and negative separately since you have counted them and add them on top
result_in1 <- result_inter2[,-1:-2]
result_in3 <- result_in1[,-4]
result_in2 <- result_inter2[,-1:-2]
result_in4 <- result_in2[,-3]

#duplicate all the correlations
result_in3$num_positive <- result_in3$num_positive*2
result_in4$num_negative <- result_in4$num_negative*2

for(i in 1:nrow(result_in3)) {
  link <- result_in3[i, ]
  circos.link(link[[1]], c(0, link[[3]]), link[[2]], c(0, link[[3]]), col = add_transparency("#FB9A99",0.6), border = NA)
}

for(i in 1:nrow(result_in4)) {
  link <- result_in4[i, ]
  circos.link(max(link[[1]]), c(0, link[[3]]), link[[2]], c(0, link[[3]]), col =add_transparency("#A6CEE3",0.8), border = NA)
} 

# Add an outer sector
highlight.sector(super_pathway_l, track.index = 1, col = "#661100", 
                 text = "Liver", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_m, track.index = 1, col = "#AA4499", 
                 text = "Muscle", cex = 3, text.col = "Black", niceFacing = TRUE)
highlight.sector(super_pathway_s, track.index = 1, col = "#CC6677", 
                 text = "Serum", cex = 3, text.col = "Black", niceFacing = TRUE) 

###------------Panel 5b: Barplot------------------------------------------------------------------------------------
###------------Prepare barplots with the number of significant correlations Pvalue<0.001----------------------------
values <- c(1070,1031,1076,1492,2850,3727,1584,2145,900,743,661,1366)
inter <- c(rep("Liver:Muscle", 4), rep("Liver-Serum", 4), rep("Muscle:Serum", 4))
type <- c("YS", "YE", "OS", "OE", "YS", "YE", "OS", "OE","YS", "YE", "OS", "OE")

data <- data.frame(type,inter, values)

# Using ggplot to create a stacked barplot
ggplot(data, aes(x = type, y=values, fill=inter)) + 
  geom_bar(stat= 'identity', color="black", position =position_dodge2()) +
  scale_fill_brewer() +
  xlab("") +
  ylab("# correlations") +
  ggtitle("Inter-tissue correlations") +
  theme_classic() +theme(text=element_text(size=18,  family="arial")) +
  #geom_text(aes(label = number, angle=0), size = 6, position = position_stack(vjust = 0.5), colour= "white") +
  #geom_text(aes(label = class), size = 5, hjust = 0.5, vjust = 2) +
  scale_y_continuous(expand = c(0,0), limits = c(0, 4000))+ #+
  coord_cartesian(ylim=c(0, 4000))
data$type <- factor(data$type, levels = c("YS", "YE", "OS", "OE"))
