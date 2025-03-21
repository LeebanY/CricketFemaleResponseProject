# Load packages -----
library(tidyverse) # already know about this from Step 1 script
library(edgeR) # well known package for differential expression analysis, but we only use for the DGEList object and for normalization methods
library(matrixStats) # let's us easily calculate stats on rows or columns of a data matrix
library(cowplot)# allows you to combine multiple plots in one figure
library(ggpubr)
library(EnhancedVolcano)
library(DESeq2)
library(data.table)

#####------ PCA for the deseq2
# make design for allele-specific expression.
designASE <- ~ Allele 

counts_summarized <- as.data.frame(counts_summarized)
#######--------------- Control -------------------##########

# deseq object from a count matrix.
dds_general <- DESeqDataSetFromMatrix(countData = counts_summarized,
                                      colData = targets,
                                      design =  designASE, tidy = TRUE)


# control for batch effects.
Temp_dataset  <- counts(dds_general, normalized = F)
idx  <- rowMeans(Temp_dataset) > 10
Temp_dataset  <- Temp_dataset[idx, ]
mod  <- model.matrix(~ Allele, colData(dds_general))
mod0 <- model.matrix(~  1, colData(dds_general))
svseq <- svaseq(Temp_dataset, mod, mod0, n.sv = 2)


dds_general_sva <- dds_general
targets$SV1 <- svseq$sv[,1]
targets$SV2 <- svseq$sv[,2]

designASESV <- ~ SV1+ SV2 + Allele

dds_general_sva <- DESeqDataSetFromMatrix(countData = counts_summarized,
                                      colData = targets,
                                      design =  designASESV, tidy = TRUE)


#Remove genes where there are very few counts for a gene
smallestGroupSize <- 6
keep <- rowSums(counts(dds_general_sva) >= 10) >= smallestGroupSize
dds_general_sva <- dds_general_sva[keep,]

# set up the groups or conditions to be tested -- or at least set the control to the reference.
#dds$group <- relevel(dds$group, ref= "Control")
m = 30 # sample size
#Run Deseq2
sizeFactors(dds_general_sva) <- rep(1, 2*m)
dds_general_sva <- DESeq(dds_general_sva, fitType="parametric")
## Get dataframe of all results, including contrasts
resultsNames(dds_general_sva)
res_ase<-results(dds_general_sva)

# visualise pca
vsd <- vst(dds_general_sva, blind=FALSE)
generalPCA<-plotPCA(vsd, intgroup=c("Allele"), pcsToUse = 1:2, ntop=20000, returnData = TRUE)
plotPCA(vsd, intgroup=c("Allele"), pcsToUse = 1:2, ntop=20000, returnData = F)

generalPCA<-generalPCA %>%
  mutate(Treatment = case_when(startsWith(as.character(name), "CS") ~ "Control",
                               startsWith(as.character(name), "M") ~ "Heterogenous",
                               startsWith(as.character(name), "Tc") ~ "Tcommodus",
                               startsWith(as.character(name), "To") ~ "Toceanicus"))


generalPCA_plot<-ggplot(generalPCA, aes(x=PC1,y=PC2, colour=Allele, shape=Treatment))+
  scale_colour_manual(values=c("purple", "darkgreen"))+geom_point(size=4, alpha=0.6)+
  theme_bw()+
  labs(x="PC1: 49% variance",
       y="PC2: 12% variance")


png("PCA_plot_general.png", units="in", width=5.0, height=3.0, res=600)
generalPCA_plot
dev.off()


#######-------- GENERAL ASE genes ------- #####

general_ASE_genes<-Reduce(intersect, list(control_ase_genes_DE$geneID,Tcom_ase_genes_DE$geneID,
                                          Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID ))


general_ASE_genes_DE<-control_ase_genes_DE[control_ase_genes_DE$geneID %in% general_ASE_genes,]


# add in flybase annotations too.
FlyAnnotsGeneralASE<-orthologs(genes = general_ASE_genes_DE$Symbol, species = "fruit fly")

general_ASE_genes_DE$Flybase<-FlyAnnotsGeneralASE$symbol[match(general_ASE_genes_DE$Symbol, FlyAnnotsGeneralASE$human_symbol)]
write.csv(general_ASE_genes_DE, "ASE_results/DE_generalASE.results.csv")


general_ASE_genes_DE %>%
  ggplot(aes(x=log2FoldChange))+
  geom_density()+
  theme_bw()+
  geom_vline(xintercept = 0, linetype="dashed")

general_GENEID<-general_ASE_genes_DE$geneID

# QUESTION 1. Are general ASE genes biased in one particular direction across all treatments.
# what I need - count data of T.oc v.s T.com biased genes from all treatments.

control_ase_genes_DE %>%
  mutate(
    Bias_direction = case_when(
      log2FoldChange > 0.0000001 ~ "Toceanicus",
      log2FoldChange < -.00000001 ~ "Tcommodus")) %>%
  group_by(Bias_direction) %>%
  summarise(n = n())



Toce_ase_genes_DE%>%
  mutate(
    Bias_direction = case_when(
      log2FoldChange > 0.0000001 ~ "Toceanicus",
      log2FoldChange < -.00000001 ~ "Tcommodus")) %>%
  group_by(Bias_direction) %>%
  summarise(n = n())

Tcom_ase_genes_DE%>%
  mutate(
    Bias_direction = case_when(
      log2FoldChange > 0.0000001 ~ "Toceanicus",
      log2FoldChange < -.00000001 ~ "Tcommodus")) %>%
  group_by(Bias_direction) %>%
  summarise(n = n())

Mixed_ase_genes_DE %>%
  mutate(
    Bias_direction = case_when(
      log2FoldChange > 0.0000001 ~ "Toceanicus",
      log2FoldChange < -.00000001 ~ "Tcommodus")) %>%
  group_by(Bias_direction) %>%
  summarise(n = n())


# join datasets together

Treatment = c("Control", "Control", "Toceanicus", "Toceanicus", "Tcommodus", "Tcommodus", "Mixed", "Mixed")
Allele = c("Toce", "Tcom", "Toce", "Tcom", "Toce", "Tcom", "Toce", "Tcom")
count = c(2453, 3511, 363,501,  257, 332, 1051,1166)

df_count_ASE_generalDE = data.frame(Allele, Treatment, count) 

summary(glm(count ~ Allele*Treatment, family=poisson, data = df_count_ASE_generalDE))
library(MASS)
summary(glm.nb(count ~ Allele+Treatment, data = df_count_ASE_generalDE))

col_allele = c("purple", "darkgreen")

DE_genes_across_Treatments<-ggplot(data = df_count_ASE_generalDE, aes(x = Allele, y = count, fill=Allele)) +
  geom_col(alpha = 0.9) +
  scale_fill_manual(values = col_allele)+
  facet_grid(. ~Treatment, scales="free")  +
  geom_text(aes(label = count), fontface = "bold", vjust = 1.5, colour = "white", size = 4) +
  labs(x = "\n Allele Specificity", y = "Count \n") +
  theme(plot.title = element_text(hjust = 0.5), 
        legend.title = element_text(face="bold", size = 10),
        strip.background = element_rect(fill="lightblue", colour="black", size=1),
        strip.text = element_text(face="bold", size=rel(1.2)))+
  theme_bw()+theme(legend.position = 'none')+
  theme(axis.title.x = element_text(face="bold", colour="black", size = 12),
        axis.text.x = element_text(colour="black", size = 11),
        axis.text.y = element_text(colour="black", size = 11),
        axis.title.y = element_text(face="bold", colour="black", size = 12),
        strip.text = element_text(face="bold", colour="black", size = 12))


png("DE_genes_across_treatments.png", units="in", width=7.0, height=3.0, res=300)
DE_genes_across_Treatments
dev.off()


#### Fisher's exact test function.

# Dataset


# Function for Fisher's Exact Test
perform_fisher_test <- function(df, treatment_name) {
  # Filter data for Control and the specified treatment
  sub_df <- df[df$Treatment %in% c("Control", treatment_name), ]
  
  # Create a contingency table
  contingency_table <- xtabs(count ~ Allele + Treatment, data = sub_df)
  
  # Perform Fisher's exact test
  fisher_test_result <- fisher.test(contingency_table)
  
  # Return results
  list(
    treatment = treatment_name,
    contingency_table = contingency_table,
    p_value = fisher_test_result$p.value,
    test_result = fisher_test_result
  )
}

# List of treatments to compare with Control
treatments <- unique(df_count_ASE_generalDE$Treatment)
treatments <- treatments[treatments != "Control"]

# Perform the tests
fisher_results <- lapply(treatments, function(trt) perform_fisher_test(df_count_ASE_generalDE, trt))

# Print results
for (result in fisher_results) {
  cat("\nComparison: Control vs", result$treatment, "\n")
  print(result$contingency_table)
  cat("P-value:", result$p_value, "\n")
}


