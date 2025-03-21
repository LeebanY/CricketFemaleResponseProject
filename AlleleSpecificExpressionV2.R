#Preliminary DESEQ2
library(devtools)
library(rhdf5)
library(BiocManager)
library(babelgene)
library(sleuth)
library(limma)
library(clusterProfiler)
#BiocManager::install('EnhancedVolcano')
#BiocManager::install("apeglm")
library(apeglm)
# the essentials ----
# this chunk contains the minimal essential code from this script. Simply uncomment the lines below and run the code.
library(tidyverse) # provides access to Hadley Wickham's collection of R packages for data science, which we will use throughout the course
library(tximport) # package for getting Kallisto results into R
library(ensembldb) #helps deal with ensembl
# Load packages -----
library(tidyverse) # already know about this from Step 1 script
library(edgeR) # well known package for differential expression analysis, but we only use for the DGEList object and for normalization methods
library(matrixStats) # let's us easily calculate stats on rows or columns of a data matrix
library(cowplot)# allows you to combine multiple plots in one figure
library(ggpubr)
library(EnhancedVolcano)
library(DESeq2)
library(data.table)
#BiocManager::install("sva")
library(sva)
# Include venn diagram libraries.
## Venn-diagram using the `VennDiagram` library (see below for alternative method)
library(VennDiagram)
library(pheatmap)
library(ggpubr)

Annotations <- read.table("TCO_filtered.annotations", header=T)
counts<-read.csv('FINAL.ASE.dataset.counts', header = TRUE, sep = ",")

#Calculate ASE for each sample using a two-tailed binomial test for each. 

# targets
targets <- read_csv("test_ASE_metadata.csv")# read in your study design
targets$group<-factor(targets$group)
targets$Allele<-factor(targets$Allele)
targets$sample<-factor(targets$sample)
targets$Seq_Batch<-factor(targets$Seq_Batch)

# make group specific targets.

Control_Condition <- targets %>%
  filter(group == "Control") %>% 
  select(sample, Allele, Seq_Batch)

Mixed_Condition <- targets %>%
  filter(group == "Mixed_Song") %>% 
  select(sample, Allele, Seq_Batch)

TcommodusSong_Condition <- targets %>%
  filter(group == "Tcommodus_song") %>% 
  select(sample, Allele, Seq_Batch)

ToceanicusSong_Condition <- targets %>%
  filter(group == "Toceanicus_song") %>% 
  select(sample, Allele, Seq_Batch)

# now make count data which has specific samples in it. 

Control_Counts<-counts %>% select(gene_id, starts_with("CS"))

Mixed_Counts<-counts %>% select(gene_id, starts_with("M"))

TcomSong_Counts<-counts %>% select(gene_id, starts_with("Tc"))
glimpse(TcomSong_Counts)
ToceSong_Counts<-counts %>% select(gene_id, starts_with("To"))


# make design for allele-specific expression.
designASE <- ~ Allele 


#######--------------- Control -------------------##########

# deseq object from a count matrix.
dds_Control <- DESeqDataSetFromMatrix(countData = Control_Counts,
                              colData = Control_Condition,
                              design =  designASE, tidy = TRUE)


# control for batch effects.
Temp_dataset  <- counts(dds_Control, normalized = F)
idx  <- rowMeans(Temp_dataset) > 10
Temp_dataset  <- Temp_dataset[idx, ]
mod  <- model.matrix(~ Allele, colData(dds_Control))
mod0 <- model.matrix(~  1, colData(dds_Control))
svseq <- svaseq(Temp_dataset, mod, mod0, n.sv = 2)


dds_Control_sva <- dds_Control
Control_Condition$SV1 <- svseq$sv[,1]
Control_Condition$SV2 <- svseq$sv[,2]

designASESV <- ~ SV1+ SV2 + Allele

dds_Control <- DESeqDataSetFromMatrix(countData = Control_Counts,
                                      colData = Control_Condition,
                                      design =  designASESV, tidy = TRUE)


#Remove genes where there are very few counts for a gene
smallestGroupSize <- 6
keep <- rowSums(counts(dds_Control) >= 10) >= smallestGroupSize
dds_Control <- dds_Control[keep,]

# set up the groups or conditions to be tested -- or at least set the control to the reference.
#dds$group <- relevel(dds$group, ref= "Control")
m = 6 # sample size
#Run Deseq2
sizeFactors(dds_Control) <- rep(1, 2*m)
dds_Control <- DESeq(dds_Control, fitType="parametric")
## Get dataframe of all results, including contrasts
resultsNames(dds_Control)
res_ase<-results(dds_Control)

# visualise pca
vsd <- vst(dds_Control, blind=FALSE)
controlPCA<-plotPCA(vsd, intgroup=c("Allele"), pcsToUse = 1:2, ntop=20000, returnData = FALSE)+
  scale_colour_manual(values=c("purple", "darkgreen"))+geom_point(alpha=0.6)+
  theme_bw()


# get specific results:
result_control_ASE <- results(dds_Control, name="Allele_Toceanicus_vs_Tcommodus")

# apply shrinkage.
control_ase_genes<-lfcShrink(dds_Control, coef="Allele_Toceanicus_vs_Tcommodus", type="apeglm")
control_ase_genes<-data.frame(control_ase_genes)
control_ase_genes <- tibble::rownames_to_column(control_ase_genes, "geneID")

# add annotations
control_ase_genes$Symbol<-Annotations$Preferred_name[match(control_ase_genes$geneID, Annotations$geneID)]

# add log fold change filters.
control_ase_genes_DE<-control_ase_genes %>% filter(padj < 0.05)





##################--------------- Now do T. commodus -----------#############
dds_Tcom <- DESeqDataSetFromMatrix(countData = TcomSong_Counts,
                                      colData = TcommodusSong_Condition,
                                      design =  designASE, tidy = TRUE)


# control for batch effects.
Temp_dataset  <- counts(dds_Tcom, normalized = F)
idx  <- rowMeans(Temp_dataset) > 10
Temp_dataset  <- Temp_dataset[idx, ]
mod  <- model.matrix(~ Allele, colData(dds_Tcom))
mod0 <- model.matrix(~  1, colData(dds_Tcom))
svseq <- svaseq(Temp_dataset, mod, mod0, n.sv = 2)


dds_Tcom_sva <- dds_Tcom
TcommodusSong_Condition$SV1 <- svseq$sv[,1]
TcommodusSong_Condition$SV2 <- svseq$sv[,2]

designASESV <- ~ SV1+ SV2 + Allele

TcommodusSong_Condition <- DESeqDataSetFromMatrix(countData = TcomSong_Counts,
                                      colData = TcommodusSong_Condition,
                                      design =  designASESV, tidy = TRUE)


#Remove genes where there are very few counts for a gene
smallestGroupSize <- 6
keep <- rowSums(counts(dds_Tcom) >= 10) >= smallestGroupSize
dds_Tcom <- dds_Tcom[keep,]

# set up the groups or conditions to be tested -- or at least set the control to the reference.
#dds$group <- relevel(dds$group, ref= "Control")
m = 6 # sample size
#Run Deseq2
sizeFactors(dds_Tcom) <- rep(1, 2*m)
dds_Tcom <- DESeq(dds_Tcom, fitType="parametric")
## Get dataframe of all results, including contrasts
resultsNames(dds_Tcom)
res_ase<-results(dds_Tcom)

# visualise pca
vsd <- vst(dds_Tcom, blind=FALSE)
plotPCA(vsd, intgroup=c("Allele"), pcsToUse = 1:2, ntop=20000)


# get specific results:
#result_Toceanicus_ASE <- results(dds_Toce, name="Allele_Toceanicus_vs_Tcommodus")

# apply shrinkage.
result_Tcommodus_ASE<-lfcShrink(dds_Tcom, coef="Allele_Toceanicus_vs_Tcommodus", type="apeglm")
result_Tcommodus_ASE<-data.frame(result_Tcommodus_ASE)
result_Tcommodus_ASE <- tibble::rownames_to_column(result_Tcommodus_ASE, "geneID")

# add annotations
result_Tcommodus_ASE$Symbol<-Annotations$Preferred_name[match(result_Tcommodus_ASE$geneID, Annotations$geneID)]

# add log fold change filters.
Tcom_ase_genes_DE<-result_Tcommodus_ASE %>% filter(padj < 0.05)

##################--------------- Now do T. oceanicus -----------#############

dds_Toce <- DESeqDataSetFromMatrix(countData = ToceSong_Counts,
                                   colData = ToceanicusSong_Condition,
                                   design =  designASE, tidy = TRUE)


# control for batch effects.
Temp_dataset  <- counts(dds_Toce, normalized = F)
idx  <- rowMeans(Temp_dataset) > 10
Temp_dataset  <- Temp_dataset[idx, ]
mod  <- model.matrix(~ Allele, colData(dds_Toce))
mod0 <- model.matrix(~  1, colData(dds_Toce))
svseq <- svaseq(Temp_dataset, mod, mod0, n.sv = 2)


dds_Toce_sva <- dds_Toce
ToceanicusSong_Condition$SV1 <- svseq$sv[,1]
ToceanicusSong_Condition$SV2 <- svseq$sv[,2]

designASESV <- ~ SV1+ SV2 + Allele

dds_Toce <- DESeqDataSetFromMatrix(countData = ToceSong_Counts,
                                   colData = ToceanicusSong_Condition,
                                   design =  designASESV, tidy = TRUE)


#Remove genes where there are very few counts for a gene
smallestGroupSize <- 6
keep <- rowSums(counts(dds_Toce) >= 10) >= smallestGroupSize
dds_Toce <- dds_Toce[keep,]

# set up the groups or conditions to be tested -- or at least set the control to the reference.
#dds$group <- relevel(dds$group, ref= "Control")
m = 6 # sample size
#Run Deseq2
sizeFactors(dds_Toce) <- rep(1, 2*m)
dds_Toce <- DESeq(dds_Toce, fitType="parametric")
## Get dataframe of all results, including contrasts
resultsNames(dds_Toce)
res_ase<-results(dds_Toce)

# visualise pca
vsd <- vst(dds_Toce, blind=FALSE)
plotPCA(vsd, "Allele", pcsToUse = 1:2, ntop=20000)


# get specific results:
#result_Toceanicus_ASE <- results(dds_Toce, name="Allele_Toceanicus_vs_Tcommodus")

# apply shrinkage.
result_Toceanicus_ASE<-lfcShrink(dds_Toce, coef="Allele_Toceanicus_vs_Tcommodus", type="apeglm")
result_Toceanicus_ASE<-data.frame(result_Toceanicus_ASE)
result_Toceanicus_ASE <- tibble::rownames_to_column(result_Toceanicus_ASE, "geneID")

# add annotations
result_Toceanicus_ASE$Symbol<-Annotations$Preferred_name[match(result_Toceanicus_ASE$geneID, Annotations$geneID)]

# add log fold change filters.
Toce_ase_genes_DE<-result_Toceanicus_ASE %>% filter(padj < 0.05)

#########-------------------- Mixed condition --------------##########

dds_Mixed <- DESeqDataSetFromMatrix(countData = Mixed_Counts,
                                   colData = Mixed_Condition,
                                   design =  designASE, tidy = TRUE)


# control for batch effects.
Temp_dataset  <- counts(dds_Mixed, normalized = F)
idx  <- rowMeans(Temp_dataset) > 10
Temp_dataset  <- Temp_dataset[idx, ]
mod  <- model.matrix(~ Allele, colData(dds_Mixed))
mod0 <- model.matrix(~  1, colData(dds_Mixed))
svseq <- svaseq(Temp_dataset, mod, mod0, n.sv = 2)


dds_Mixed_sva <- dds_Mixed
Mixed_Condition$SV1 <- svseq$sv[,1]
Mixed_Condition$SV2 <- svseq$sv[,2]

designASESV <- ~ SV1+ SV2 + Allele

dds_Mixed <- DESeqDataSetFromMatrix(countData = Mixed_Counts,
                                   colData = Mixed_Condition,
                                   design =  designASESV, tidy = TRUE)


#Remove genes where there are very few counts for a gene
smallestGroupSize <- 6
keep <- rowSums(counts(dds_Mixed) >= 10) >= smallestGroupSize
dds_Mixed <- dds_Mixed[keep,]

# set up the groups or conditions to be tested -- or at least set the control to the reference.
#dds$group <- relevel(dds$group, ref= "Control")
m = 6 # sample size
#Run Deseq2
sizeFactors(dds_Mixed) <- rep(1, 2*m)
dds_Mixed <- DESeq(dds_Mixed, fitType="parametric")
## Get dataframe of all results, including contrasts
resultsNames(dds_Mixed)
res_ase<-results(dds_Mixed)

# visualise pca
vsd <- vst(dds_Mixed, blind=FALSE)
plotPCA(vsd, intgroup=c("Allele"), pcsToUse = 1:2, ntop=20000)


# get specific results:
#result_Toceanicus_ASE <- results(dds_Toce, name="Allele_Toceanicus_vs_Tcommodus")

# apply shrinkage.
result_Mixed_ASE<-lfcShrink(dds_Mixed, coef="Allele_Toceanicus_vs_Tcommodus", type="apeglm")
result_Mixed_ASE<-data.frame(result_Mixed_ASE)
result_Mixed_ASE <- tibble::rownames_to_column(result_Mixed_ASE, "geneID")
length(result_Tcommodus_ASE$geneID)
# add annotations
result_Mixed_ASE$Symbol<-Annotations$Preferred_name[match(result_Mixed_ASE$geneID, Annotations$geneID)]

# add log fold change filters.
Mixed_ase_genes_DE<-result_Mixed_ASE %>% filter(padj < 0.05)



#### ------- Now use the geneIDs in the control treatment to remove DE genes from all the other treatments. -----

# relevant tables.
# control_ase_genes_DE
# Toce_ase_genes_DE
# Tcom_ase_genes_DE
# Mixed_ase_genes_DE


Toce_ase_genes_DE<-Toce_ase_genes_DE[Toce_ase_genes_DE$geneID %ni% control_ase_genes_DE$geneID,]
Tcom_ase_genes_DE <-Tcom_ase_genes_DE[Tcom_ase_genes_DE$geneID %ni% control_ase_genes_DE$geneID,]
Mixed_ase_genes_DE <-Mixed_ase_genes_DE[Mixed_ase_genes_DE$geneID %ni% control_ase_genes_DE$geneID,]

# now filter by DE?

Toce_ase_genes_DE<-Toce_ase_genes_DE %>% filter(log2FoldChange > 1 | log2FoldChange < -1)
Tcom_ase_genes_DE<-Tcom_ase_genes_DE %>% filter(log2FoldChange > 1 | log2FoldChange < -1)
Mixed_ase_genes_DE<-Mixed_ase_genes_DE %>% filter(log2FoldChange > 1 | log2FoldChange < -1)


#### INTERPRETATION -- negative DE genes are T. commodus biased and positive DE genes are Toceanicus biased.

#-------- convert to fly annotations -----

FlyAnnotsToceASE<-orthologs(genes = Toce_ase_genes_DE$Symbol, species = "fruit fly")
FlyAnnotsTcomASE<-orthologs(genes = Tcom_ase_genes_DE$Symbol, species = "fruit fly")
FlyAnnotsMixedASE<-orthologs(genes = Mixed_ase_genes_DE$Symbol, species = "fruit fly")

Mixed_ase_genes_DE$Flybase<-FlyAnnotsMixedASE$symbol[match(Mixed_ase_genes_DE$Symbol, FlyAnnotsMixedASE$human_symbol)]
Tcom_ase_genes_DE$Flybase<-FlyAnnotsTcomASE$symbol[match(Tcom_ase_genes_DE$Symbol, FlyAnnotsTcomASE$human_symbol)]
Toce_ase_genes_DE$Flybase<-FlyAnnotsToceASE$symbol[match(Toce_ase_genes_DE$Symbol, FlyAnnotsToceASE$human_symbol)]

# do so for the general dataset too.
Mixed_ase_genes_DE$Flybase<-FlyAnnotsMixedASE$symbol[match(Mixed_ase_genes_DE$Symbol, FlyAnnotsMixedASE$human_symbol)]
Tcom_ase_genes_DE$Flybase<-FlyAnnotsTcomASE$symbol[match(Tcom_ase_genes_DE$Symbol, FlyAnnotsTcomASE$human_symbol)]
Toce_ase_genes_DE$Flybase<-FlyAnnotsToceASE$symbol[match(Toce_ase_genes_DE$Symbol, FlyAnnotsToceASE$human_symbol)]


# fix weird annotations.
setDT(Toce_ase_genes_DE)
Toce_ase_genes_DE[is.na(Flybase), Flybase := Symbol]

setDT(Tcom_ase_genes_DE)
Tcom_ase_genes_DE[is.na(Flybase), Flybase := Symbol]

setDT(Mixed_ase_genes_DE)
Mixed_ase_genes_DE[is.na(Flybase), Flybase := Symbol]

# spit those results out into a csv file. -------
write.csv(Mixed_ase_genes_DE, "ASE_results/DE_resLFC_mixed_ase.results.csv")
write.csv(Tcom_ase_genes_DE, "ASE_results/DE_resLFC_Tcom_ase.results.csv")
write.csv(Toce_ase_genes_DE, "ASE_results/DE_resLFC_Toce_ase.results.csv")

# visualise the DE genes in each category using heatmaps.
counts_Mixed_HeatMap<-Mixed_Counts[Mixed_Counts$gene_id %in% Mixed_ase_genes_DE$geneID,]
counts_Tcom_HeatMap<-counts[counts$gene_id%in% Tcom_ase_genes_DE$geneID,]
counts_Toce_HeatMap<-counts[counts$gene_id%in% Toce_ase_genes_DE$geneID,]

counts_Mixed_HeatMap = data.matrix(counts_Mixed_HeatMap)
pheatmap(counts_Mixed_HeatMap, scale = "column", main = "column scaling")



#####----- plot counts with the most de in treatments. -----
RGNcounts_Mixed<-plotCounts(dds_Mixed_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T)
RGNcounts_Con<-plotCounts(dds_Control_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T )
RGNcounts_Toce<-plotCounts(dds_Toce_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T)
RGNcounts_Tcom<-plotCounts(dds_Tcom_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T)




RGN_counts_Mixed_plot<-ggplot(RGNcounts_Mixed, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() +labs(y= "count (Heterogenous song condition)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
                 geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")
  

RGN_counts_Control_plot<-ggplot(RGNcounts_Con, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (Control)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")



RGN_counts_Toce_plot<-ggplot(RGNcounts_Toce, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. oceanicus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

RGN_counts_Tcom_plot<-ggplot(RGNcounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


RGN_counts_altogether_plot<-ggarrange(RGN_counts_Control_plot, RGN_counts_Tcom_plot, RGN_counts_Toce_plot, RGN_counts_Mixed_plot, ncol=4, nrow=1)

png("RGN_counts.png", units="in", width=12.0, height=4.0, res=300)
annotate_figure(RGN_counts_altogether_plot, top = text_grob("Allelic expression differences of regucalcin (RGN) across treatments", 
                                      color = "black", face = "bold", size = 14))
dev.off()


# -----get genes expressed in both species. -----
Genes_Expressed_Both_Spp<-Reduce(intersect, list(Tcom_ase_genes_DE$geneID,Toce_ase_genes_DE$geneID))
Genes_Expressed_Three_Conditions<-Reduce(intersect, list(Tcom_ase_genes_DE$geneID,Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID))

test<-Toce_ase_genes_DE[Toce_ase_genes_DE$geneID %in% Genes_Expressed_Three_Conditions,]

# get reduced datasets for both spp.# get reduced datasets for both spp.# get reduced datasets for both spp.
Toce_ASE_BothSpp<-Toce_ase_genes_DE[Toce_ase_genes_DE$geneID %in% Genes_Expressed_Both_Spp,]
Tcom_ASE_BothSpp<-Tcom_ase_genes_DE[Tcom_ase_genes_DE$geneID %in% Genes_Expressed_Both_Spp,]

# join both datasets to examine genes with opposite expression patterns. Same function.
Toce_Tcom_Both_joined<-left_join(Toce_ASE_BothSpp, Tcom_ASE_BothSpp, by = "geneID")
Toce_Tcom_Both_joined %>%
  na.omit() %>%
  filter(log2FoldChange.x > 1 & log2FoldChange.y < -1)

# write out genes that shared between both species.
write.csv(Toce_Tcom_Both_joined, "ASE_results/Candidate_Genes_DEinBothParentalTreatments.csv")




######------- what genes are unique in the mixed condition that aren't any other condition ------####


Mixed_ase_genes_DE_unique <-Mixed_ase_genes_DE[Mixed_ase_genes_DE$geneID %ni% Toce_ase_genes_DE$geneID,]
Mixed_ase_genes_DE_unique <-Mixed_ase_genes_DE_unique[Mixed_ase_genes_DE_unique$geneID %ni% Tcom_ase_genes_DE$geneID,]
Mixed_ase_genes_DE_unique[Mixed_ase_genes_DE_unique$geneID %in% control_ase_genes_DE$geneID,]


######------- what genes are unique in the T.com condition that aren't any other condition condition ------####
Tcom_ase_genes_DE_unique <-Tcom_ase_genes_DE[Tcom_ase_genes_DE$geneID %ni% Toce_ase_genes_DE$geneID,]
Tcom_ase_genes_DE_unique <-Tcom_ase_genes_DE_unique[Tcom_ase_genes_DE_unique$geneID %ni% Mixed_ase_genes_DE$geneID,]
Tcom_ase_genes_DE_unique[Tcom_ase_genes_DE_unique$geneID %in% control_ase_genes_DE$geneID,]


######------- what genes are unique in the T.oce condition that aren't in any other condition ------####
Toce_ase_genes_DE_unique <-Toce_ase_genes_DE[Toce_ase_genes_DE$geneID %ni% Tcom_ase_genes_DE$geneID,]
Toce_ase_genes_DE_unique <-Toce_ase_genes_DE_unique[Toce_ase_genes_DE_unique$geneID %ni% Mixed_ase_genes_DE$geneID,]
Toce_ase_genes_DE_unique[Toce_ase_genes_DE_unique$geneID %in% control_ase_genes_DE$geneID,]


write.csv(Toce_ase_genes_DE_unique, "ASE_results/Toce_ase_genes_DE_unique.csv")
write.csv(Mixed_ase_genes_DE_unique, "ASE_results/Mixed_ase_genes_DE_unique.csv")
write.csv(Tcom_ase_genes_DE_unique, "ASE_results/Tcom_ase_genes_DE_unique.csv")


# Make venn diagrams of overlaps with control vs treatments. --------
# Control vs. T.commodus
CtrlvsTcom.vennplot <- draw.pairwise.venn(length(control_ase_genes_DE$geneID),
                                length(Tcom_ase_genes_DE$geneID),
                                # Calculate the intersection of the two sets
                                length(intersect(control_ase_genes_DE$geneID, Tcom_ase_genes_DE$geneID) ),
                                category = c("Control", "T.commodus song"), scaled = F,
                                fill = c("grey", "orange"), alpha = rep(0.5, 2),
                                cat.pos = c(0, 0))



CtrlvsToce.vennplot <- draw.pairwise.venn(length(control_ase_genes_DE$geneID),
                                          length(Toce_ase_genes_DE$geneID),
                                          # Calculate the intersection of the two sets
                                          length(intersect(control_ase_genes_DE$geneID, Toce_ase_genes_DE$geneID) ),
                                          category = c("Control", "T.oceanicus song"), scaled = F,
                                          fill = c("grey", "pink"), alpha = rep(0.5, 2),
                                          cat.pos = c(0, 0))




CtrlvsMixed.vennplot <- draw.pairwise.venn(length(control_ase_genes_DE$geneID),
                                          length(Mixed_ase_genes_DE$geneID),
                                          # Calculate the intersection of the two sets
                                          length(intersect(control_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID)),
                                          category = c("Control", "Heterogenous song"), scaled = F,
                                          fill = c("grey", "lightblue"), alpha = rep(0.5, 2),
                                          cat.pos = c(0, 0))



ggarrange(CtrlvsTcom.vennplot, CtrlvsToce.vennplot, CtrlvsMixed.vennplot, nrow=1, ncol=3)


# venn diagram between uniquely expressed genes (i.e. control genes removed.)

draw.pairwise.venn(length(Tcom_ase_genes_DE$geneID),
                   length(Mixed_ase_genes_DE$geneID),
                   # Calculate the intersection of the two sets
                   length(intersect(Tcom_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID) ),
                   category = c("T.oceanicus song", "T.commodus song"), scaled = F,
                   fill = c("pink", "orange"), alpha = rep(0.5, 2),
                   cat.pos = c(0, 0))


# Parameters
N <- (13539+ 13517)/2  # Total pool of genes
K <- 864   # Genes differentially expressed in condition 1
n <- 589    # Genes differentially expressed in condition 2
x <- 234    # Observed overlap

# Perform the hypergeometric test
p_value <- phyper(q = x - 1, m = K, n = N - K, k = n, lower.tail = FALSE)

# Output the result
p_value

draw.pairwise.venn(length(Tcom_ase_genes_DE$geneID),
                   length(Toce_ase_genes_DE$geneID),
                   # Calculate the intersection of the two sets
                   length(intersect(Tcom_ase_genes_DE$geneID, Toce_ase_genes_DE$geneID) ),
                   category = c("T.commodus song", "Heterogenous song"), scaled = F,
                   fill = c("pink", "lightblue"), alpha = rep(0.5, 2),
                   cat.pos = c(0, 0))

draw.pairwise.venn(length(Tcom_ase_genes_DE$geneID),
                   length(Mixed_ase_genes_DE$geneID),
                   # Calculate the intersection of the two sets
                   length(intersect(Tcom_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID) ),
                   category = c("T.com song", "Heterogenous song"), scaled = F,
                   fill = c("pink", "lightblue"), alpha = rep(0.5, 2),
                   cat.pos = c(0, 0))


draw.triple.venn(length(Toce_ase_genes_DE$geneID),
                   length(Tcom_ase_genes_DE$geneID),
                   length(Mixed_ase_genes_DE$geneID),
                   # Calculate the intersection of the two sets
                   length(intersect(Toce_ase_genes_DE$geneID, Tcom_ase_genes_DE$geneID)),
                   length(intersect(Tcom_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID)),
                   length(intersect(Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID)),
                   length(Reduce(intersect, list(Tcom_ase_genes_DE$geneID,
                                                 Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID))),
                   category = c("T.oceanicus song", "T. commodus song", "Heterogenous song"), scaled = F,
                   fill = c("pink", "orange","lightblue"), alpha = rep(0.5, 3),
                   cat.pos = c(-40, 40, 180))


AllThreeDE<-Reduce(intersect, list(Tcom_ase_genes_DE$geneID,
                       Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID))

AllThreeDE

t.test(result_Mixed_ASE$log2FoldChange, mu = 0)

AllThreeDE 

<-Reduce(intersect, list(Tcom_ase_genes_DE$geneID,
                       Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID))


SpeciesSpecificList<-intersect(Tcom_ase_genes_DE$geneID, Toce_ase_genes_DE$geneID)




#------- produce a nice volcano plot for each result. -----
Mixed<-EnhancedVolcano(result_Mixed_ASE,
                       lab = NA,
                       x = 'log2FoldChange',
                       y = 'pvalue',
                       title = 'Heterogenous condition',
                       pCutoff = -log10(0.05),
                       FCcutoff = 1,
                       pointSize = 3.0,
                       col=c('black', 'black', 'black', 'tomato'),
                       labSize = 3.0,
                       titleLabSize = 13)


Tcom<-EnhancedVolcano(result_Tcommodus_ASE,
                      lab = NA,
                      x = 'log2FoldChange',
                      y = 'pvalue',
                      title = 'T. commodus song',
                      pCutoff = -log10(0.05),
                      FCcutoff = 1,
                      pointSize = 3.0,
                      labSize = 3.0,drawConnectors = TRUE,
                      col=c('black', 'black', 'black', 'tomato'),
                      widthConnectors = 0.75,
                      titleLabSize = 13)

Toce<-EnhancedVolcano(result_Toceanicus_ASE,
                      lab = NA,
                      x = 'log2FoldChange',
                      y = 'pvalue',
                      title = 'T. oceanicus song',
                      pCutoff = -log10(0.05),
                      FCcutoff = 1,
                      pointSize = 3.0,
                      labSize = 3.0,drawConnectors = TRUE,
                      col=c('black', 'black', 'black', 'tomato'),
                      widthConnectors = 0.75,
                      titleLabSize = 13)


png("DifferentialExpression_AllelebyCondition.png", units="in", width=17.0, height=7.0, res=300)
ggarrange(Tcom, Toce, Mixed, ncol=3, nrow=1)
dev.off()

###----- -----better to plot the relationship between control vs treatment. -----
# join datasets together to be able to plot.
ToceControl_joined<-left_join(control_ase_genes, result_Toceanicus_ASE, by = "geneID")
ToceControl_joined<-ToceControl_joined %>%
  na.omit() %>%
  mutate(significance = case_when(padj.x < 0.05 & padj.y > 0.05  ~ "Control DE",
                                  padj.x > 0.05 & padj.y < 0.05~ "T. oceanicus song DE",
                                  padj.x < 0.05 & padj.y < 0.05 ~ "DE in both",
                                  padj.x > 0.05 & padj.y > 0.05 ~ "Not Significant"))


# ---- mixed vs t.oceanicus
TcomControl_joined<-left_join(control_ase_genes, result_Tcommodus_ASE, by = "geneID")
TcomControl_joined<-TcomControl_joined %>%
  na.omit() %>%
  mutate(significance = case_when(padj.x < 0.05 & padj.y > 0.05  ~ "Control DE",
                                  padj.x > 0.05 & padj.y < 0.05~ "T. commodus song DE",
                                  padj.x < 0.05 & padj.y < 0.05 ~ "DE in both",
                                  padj.x > 0.05 & padj.y > 0.05 ~ "Not Significant"))



# ---- mixed vs t. commodus
MixedControl_joined<-left_join(control_ase_genes, result_Mixed_ASE, by = "geneID")
MixedControl_joined<-MixedControl_joined %>%
  na.omit() %>%
  mutate(significance = case_when(padj.x < 0.05 & padj.y > 0.05  ~ "Control DE",
                                  padj.x > 0.05 & padj.y < 0.05~ "Mixed Song DE",
                                  padj.x < 0.05 & padj.y < 0.05 ~ "DE in both",
                                  padj.x > 0.05 & padj.y > 0.05 ~ "Not Significant"))


# relevel the significance column
TcomControl_joined$significance = factor(TcomControl_joined$significance, levels = c("Not Significant", "Control DE", "T. commodus song DE", "DE in both"))
ToceControl_joined$significance = factor(ToceControl_joined$significance, levels = c("Not Significant", "Control DE", "T. oceanicus song DE", "DE in both"))
MixedControl_joined$significance = factor(MixedControl_joined$significance, levels = c("Not Significant", "Control DE", "Mixed Song DE", "DE in both"))



# define colour scheme
colors <- c("darkgrey","darkgrey","red","darkgrey")
alphacols <- (c(0.1, 0.1, 1, 0.1))

# make first plot of the relationship between both types of test.
ToceControl_joined_plot<-ggplot(ToceControl_joined, aes(x=log2FoldChange.x, y=log2FoldChange.y,
                                                        fill=significance, alpha=alphacols))+
  geom_point(alpha=0.5, size=3, colour="black",pch=21)+
  scale_fill_manual(values=colors)+
  geom_vline(xintercept = 0, linetype='dashed')+
  geom_hline(yintercept = 0, linetype='dashed')+
  theme_bw()+
  labs(x="log2 fold change - Control",
       y="log2 fold change - T. oceanicus song treatment.",
       fill="")+ theme(legend.position="none")


TcomControl_joined_plot<-ggplot(TcomControl_joined, aes(x=log2FoldChange.x, y=log2FoldChange.y,
                                                        fill=significance))+
  geom_point(alpha=0.5, size=3, colour="black",pch=21)+
  scale_fill_manual(values=colors)+
  geom_vline(xintercept = 0, linetype='dashed')+
  geom_hline(yintercept = 0, linetype='dashed')+
  theme_bw()+
  labs(x="log2 fold change - Control",
       y="log2 fold change - T. commodus song treatment.",
       fill="")+ theme(legend.position="none")

MixedControl_joined_plot<-ggplot(MixedControl_joined, aes(x=log2FoldChange.x, y=log2FoldChange.y,
                                                        fill=significance))+
  geom_point(alpha=0.5, size=3, colour="black",pch=21)+
  scale_fill_manual(values=colors)+
  geom_vline(xintercept = 0, linetype='dashed')+
  geom_hline(yintercept = 0, linetype='dashed')+
  theme_bw()+
  labs(x="log2 fold change - Control.",
       y="log2 fold change - Heterogenous song treatment.",
       fill="")+theme(legend.position="none")

png("ComplexTreatmentbyTreatmentplot.png", units="in", width=15.0, height=4.0, res=300)
ggarrange(TcomControl_joined_plot, ToceControl_joined_plot, MixedControl_joined_plot, nrow=1, ncol=3)
dev.off()



cor.test(ToceControl_joined$log2FoldChange.x, ToceControl_joined$log2FoldChange.y, 
         method = "pearson")

cor.test(TcomControl_joined$log2FoldChange.x, TcomControl_joined$log2FoldChange.y, 
         method = "pearson")


cor.test(MixedControl_joined$log2FoldChange.x, MixedControl_joined$log2FoldChange.y, 
         method = "pearson")


#######-------- GENERAL ASE genes ------- #####

general_ASE_genes<-Reduce(intersect, list(control_ase_genes_DE$geneID,Tcom_ase_genes_DE$geneID,
                       Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID ))


general_ASE_genes_DE<-control_ase_genes_DE[control_ase_genes_DE$geneID %in% general_ASE_genes,]

####--- ALL SONG TREATMENTS genes ------ ######


AllSongTreatmentsDEgenes<-Reduce(intersect, list(Tcom_ase_genes_DE$geneID,
                         Toce_ase_genes_DE$geneID, Mixed_ase_genes_DE$geneID))


AllSongTreatments_ASE_genes_DE<-Toce_ase_genes_DE[Toce_ase_genes_DE$geneID %in% AllSongTreatmentsDEgenes,]
FlyAnnotsAllTreatmentsASE<-orthologs(genes = AllSongTreatments_ASE_genes_DE$Symbol, species = "fruit fly")
AllSongTreatments_ASE_genes_DE$Flybase<-FlyAnnotsAllTreatmentsASE$symbol[match(AllSongTreatments_ASE_genes_DE$Symbol, FlyAnnotsAllTreatmentsASE$human_symbol)]
setDT(AllSongTreatments_ASE_genes_DE)
AllSongTreatments_ASE_genes_DE[is.na(Flybase), Flybase := Symbol]
write.csv(AllSongTreatments_ASE_genes_DE, "ASE_results/AllSongTreatmentsOverlap_ASE_genes_DE.csv")

# add in flybase annotations too.
FlyAnnotsGeneralASE<-orthologs(genes = general_ASE_genes_DE$Symbol, species = "fruit fly")

general_ASE_genes_DE$Flybase<-FlyAnnotsGeneralASE$symbol[match(general_ASE_genes_DE$Symbol, FlyAnnotsGeneralASE$human_symbol)]
write.csv(general_ASE_genes_DE, "ASE_results/DE_generalASE.results.csv")

median(result_Toceanicus_ASE$log2FoldChange)
mean(result_Toceanicus_ASE$log2FoldChange)
hist_Toce<-result_Toceanicus_ASE%>%
  ggplot(aes(x=log2FoldChange))+
  geom_density(fill="black", alpha=0.5)+
  theme_pubr()+
  geom_vline(xintercept = -0.04413066, linetype='dashed')

median(result_Tcommodus_ASE$log2FoldChange)
hist_Tcom<-result_Tcommodus_ASE%>%
  ggplot(aes(x=log2FoldChange))+
  geom_density(fill="orange", alpha=0.5)+
  theme_pubr()+
  geom_vline(xintercept = -0.04351181, linetype='dashed')

median(result_control_ASE$log2FoldChange)
hist_control<-result_control_ASE%>%
  ggplot(aes(x=log2FoldChange))+
  geom_density(fill="pink", alpha=0.5)+
  theme_pubr()+
  geom_vline(xintercept = -0.04246405, linetype='dashed')

median(result_Mixed_ASE$log2FoldChange)
mean(result_Mixed_ASE$log2FoldChange)
hist_Mixed<-result_Mixed_ASE%>%
  ggplot(aes(x=log2FoldChange))+
  geom_density(fill="lightblue2", alpha=0.5)+
  theme_pubr()+
  geom_vline(xintercept = -0.05141167, linetype='dashed')


png("Hist-densityplots_ASE.png", units="in", width=7.0, height=5.0, res=300)
ggarrange( hist_Toce,hist_control,hist_Tcom, hist_Mixed, nrow=2, ncol=2)
dev.off()



#####-----  KRA -----
kracounts_Mixed<-plotCounts(dds_Mixed_sva, "TCO.5T.00862.t1", intgroup="Allele", returnData=TRUE, transform = T)
kracounts_Con<-plotCounts(dds_Control_sva, "TCO.5T.00862.t1", intgroup="Allele", returnData=TRUE, transform = T )
kracounts_Toce<-plotCounts(dds_Toce_sva, "TCO.5T.00862.t1", intgroup="Allele", returnData=TRUE, transform = T)
kracounts_Tcom<-plotCounts(dds_Tcom_sva, "TCO.5T.00862.t1", intgroup="Allele", returnData=TRUE, transform = T)


TCO.3T.00507.t1

kra_counts_Mixed_plot<-ggplot(kracounts_Mixed, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() +labs(y= "count (Het song condition)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


kra_counts_Control_plot<-ggplot(kracounts_Con, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (Control)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")



kra_counts_Toce_plot<-ggplot(kracounts_Toce, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. oceanicus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

kra_counts_Tcom_plot<-ggplot(kracounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


kra_counts_altogether_plot<-ggarrange(kra_counts_Control_plot, kra_counts_Tcom_plot, kra_counts_Toce_plot, kra_counts_Mixed_plot, ncol=4, nrow=1)


#####----- ARROW -----
arrcounts_Mixed<-plotCounts(dds_Mixed_sva, "TCO.2T.02435.t1", intgroup="Allele", returnData=TRUE, transform = T)
arrcounts_Con<-plotCounts(dds_Control_sva, "TCO.2T.02435.t1", intgroup="Allele", returnData=TRUE, transform = T )
arrcounts_Toce<-plotCounts(dds_Toce_sva, "TCO.2T.02435.t1", intgroup="Allele", returnData=TRUE, transform = T)
arrcounts_Tcom<-plotCounts(dds_Tcom_sva, "TCO.2T.02435.t1", intgroup="Allele", returnData=TRUE, transform = T)


plotCounts(dds_Tcom_sva, "TCO.11T.00038.t1", intgroup="Allele", transform = T)

arr_counts_Mixed_plot<-ggplot(arrcounts_Mixed, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() +labs(y= "count (Het song condition)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


arr_counts_Control_plot<-ggplot(arrcounts_Con, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (Control)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")



arr_counts_Toce_plot<-ggplot(arrcounts_Toce, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. oceanicus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

arr_counts_Tcom_plot<-ggplot(arrcounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

arr_counts_altogether_plot<-ggarrange(arr_counts_Control_plot, arr_counts_Tcom_plot, arr_counts_Toce_plot, arr_counts_Mixed_plot, ncol=4, nrow=1)


#####----- TOMOSYN -----
TOMOSYNcounts_Mixed<-plotCounts(dds_Mixed_sva, "TCO.2T.01955.t1", intgroup="Allele", returnData=TRUE, transform = T)
TOMOSYNcounts_Con<-plotCounts(dds_Control_sva, "TCO.2T.01955.t1", intgroup="Allele", returnData=TRUE, transform = T )
TOMOSYNcounts_Toce<-plotCounts(dds_Toce_sva, "TCO.2T.01955.t1", intgroup="Allele", returnData=TRUE, transform = T)
TOMOSYNcounts_Tcom<-plotCounts(dds_Tcom_sva, "TCO.2T.01955.t1", intgroup="Allele", returnData=TRUE, transform = T)


TOMOSYN_counts_Mixed_plot<-ggplot(TOMOSYNcounts_Mixed, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() +labs(y= "count (Het song condition)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


TOMOSYN_counts_Control_plot<-ggplot(TOMOSYNcounts_Con, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (Control)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")



TOMOSYN_counts_Toce_plot<-ggplot(TOMOSYNcounts_Toce, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. oceanicus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

TOMOSYN_counts_Tcom_plot<-ggplot(TOMOSYNcounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

TOMOSYN_counts_altogether_plot<-ggarrange(TOMOSYN_counts_Control_plot, TOMOSYN_counts_Tcom_plot, TOMOSYN_counts_Toce_plot, TOMOSYN_counts_Mixed_plot, ncol=4, nrow=1)


#####----- sgg -----
sggcounts_Mixed<-plotCounts(dds_Mixed_sva, "TCO.11T.00434.t1", intgroup="Allele", returnData=TRUE, transform = T)
sggcounts_Con<-plotCounts(dds_Control_sva, "TCO.11T.00434.t1", intgroup="Allele", returnData=TRUE, transform = T )
sggcounts_Toce<-plotCounts(dds_Toce_sva, "TCO.11T.00434.t1", intgroup="Allele", returnData=TRUE, transform = T)
sggcounts_Tcom<-plotCounts(dds_Tcom_sva, "TCO.11T.00434.t1", intgroup="Allele", returnData=TRUE, transform = T)


sgg_counts_Mixed_plot<-ggplot(sggcounts_Mixed, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() +labs(y= "count (Het song condition)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


sgg_counts_Control_plot<-ggplot(sggcounts_Con, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (Control)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")



sgg_counts_Toce_plot<-ggplot(sggcounts_Toce, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. oceanicus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

sgg_counts_Tcom_plot<-ggplot(sggcounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

sgg_counts_altogether_plot<-ggarrange(sgg_counts_Control_plot, sgg_counts_Tcom_plot, sgg_counts_Toce_plot, sgg_counts_Mixed_plot, ncol=4, nrow=1)




####-------------- ceng1a

Ceng1acounts_Mixed<-plotCounts(dds_Mixed_sva, "TCO.2T.00678.t1", intgroup="Allele", returnData=TRUE, transform = T)
Ceng1acounts_Con<-plotCounts(dds_Control_sva, "TCO.2T.00678.t1", intgroup="Allele", returnData=TRUE, transform = T )
Ceng1acounts_Toce<-plotCounts(dds_Toce_sva, "TCO.2T.00678.t1", intgroup="Allele", returnData=TRUE, transform = T)
Ceng1acounts_Tcom<-plotCounts(dds_Tcom_sva, "TCO.2T.00678.t1", intgroup="Allele", returnData=TRUE, transform = T)


Ceng1a_counts_Mixed_plot<-ggplot(Ceng1acounts_Mixed, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() +labs(y= "count (Het song condition)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


Ceng1a_counts_Control_plot<-ggplot(Ceng1acounts_Con, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (Control)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")



Ceng1a_counts_Toce_plot<-ggplot(Ceng1acounts_Toce, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. oceanicus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

Ceng1a_counts_Tcom_plot<-ggplot(Ceng1acounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

Ceng1a_counts_altogether_plot<-ggarrange(Ceng1a_counts_Control_plot, Ceng1a_counts_Tcom_plot, Ceng1a_counts_Toce_plot, Ceng1a_counts_Mixed_plot, ncol=4, nrow=1)




############-------------------- rgn -----------------------######
TCO.3T.00507.t1
RGNcounts_Mixed<-plotCounts(dds_Mixed_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T)
RGNcounts_Con<-plotCounts(dds_Control_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T )
RGNcounts_Toce<-plotCounts(dds_Toce_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T)
RGNcounts_Tcom<-plotCounts(dds_Tcom_sva, "TCO.3T.00507.t1", intgroup="Allele", returnData=TRUE, transform = T)


RGN_counts_Mixed_plot<-ggplot(RGNcounts_Mixed, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() +labs(y= "count (Het song condition)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


RGN_counts_Control_plot<-ggplot(RGNcounts_Con, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (Control)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")



RGN_counts_Toce_plot<-ggplot(RGNcounts_Toce, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. oceanicus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

RGN_counts_Tcom_plot<-ggplot(RGNcounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")


RGN_counts_Tcom_plot<-ggplot(RGNcounts_Tcom, aes(x = Allele, y = count, color = Allele)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0), size=3, alpha=0.4) +
  theme_bw() + labs(y= "count (T. commodus song)")+
  scale_colour_manual(values = c('purple', 'darkgreen'))+
  theme(plot.title = element_text(hjust = 0.5))+
  stat_summary(fun.data=mean_sdl, fun.args = list(mult=1), 
               geom="errorbar", width=0.2) +
  stat_summary(fun.y=mean, geom="point", size=3)+theme(legend.position="none")

ggarrange(RGN_counts_Control_plot, RGN_counts_Toce_plot, RGN_counts_Tcom_plot ,ncol=3, nrow=1)



