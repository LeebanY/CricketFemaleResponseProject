# identify genes that are significant and expressed in T. commodus across analyses.
#------ call relevant libraries. -----
library(GenomicRanges)
library(babelgene)
library(tidyverse) # already know about this from Step 1 script
library(edgeR) # well known package for differential expression analysis, but we only use for the DGEList object and for normalization methods
library(matrixStats) # let's us easily calculate stats on rows or columns of a data matrix
library(cowplot)# allows you to combine multiple plots in one figure
library(ggpubr)
library(EnhancedVolcano)
library(DESeq2)
library(data.table)



######------ FST from sympatry -------
SympatricFST<-read_tsv("~/Desktop/CricketRADseq/CricketWGRS/pixy_FSTinSympatric_fst.txt")
AllopatricFST<-read_tsv("~/Desktop/CricketRADseq/CricketWGRS/pixy_FSTinAllopatry_fst.txt")
#formatting
#Filter negative values and where there are not at least 100 snps (10%) in a window.
#remove any values that are negative.

SympatricFST <- SympatricFST %>%
  filter(avg_wc_fst > 0) %>%
  filter(no_snps > 100)

AllopatricFST <- AllopatricFST %>%
  filter(avg_wc_fst > 0) %>%
  filter(no_snps > 100)

# more formatting issues.
SympatricFST$chromosome<-gsub("Scaffold_", "", SympatricFST$chromosome)
SympatricFST$chromosome<-as.numeric(SympatricFST$chromosome)

AllopatricFST$chromosome<-gsub("Scaffold_", "", AllopatricFST$chromosome)
AllopatricFST$chromosome<-as.numeric(AllopatricFST$chromosome)

#quickly identify outliers
# identify the 95% and 99% percentile
quantile(SympatricFST$avg_wc_fst, 0.95, na.rm = T)
#define a threshold.
my_threshold <- quantile(SympatricFST$avg_wc_fst, 0.95, na.rm = T)
# Define SNPs meeting this threshold in the data frame.
SympatricFST <- SympatricFST %>% mutate(outlier = ifelse(SympatricFST$avg_wc_fst > my_threshold, "outlier", "background"))

quantile(AllopatricFST$avg_wc_fst, 0.95, na.rm = T)
#define a threshold.
my_threshold <- quantile(AllopatricFST$avg_wc_fst, 0.95, na.rm = T)
# Define SNPs meeting this threshold in the data frame.
AllopatricFST <- AllopatricFST %>% mutate(outlier = ifelse(AllopatricFST$avg_wc_fst > my_threshold, "outlier", "background"))


SympatricFST_outliers<-SympatricFST %>% filter(outlier == "outlier")
AllopatricFST_outliers<-AllopatricFST %>% filter(outlier == "outlier")
write.csv(SympatricFST_outliers, "SympatricFST.tsv", quote = F)
write.csv(AllopatricFST_outliers, "AllopatricFST.tsv", quote = F)
write.csv(Gff_granges_df_BothSpp, "DE_genes_coordinates.tsv", quote = F)

##### making those fst plots. ------
SympatricFSTplot<-SympatricFST %>%
  mutate(POS=(window_pos_1+window_pos_2)/2) %>%
  ggplot(aes(x=POS/1000000, y=avg_wc_fst))+
  geom_jitter(size=2.5,alpha=0.7, aes(colour=outlier))+
  scale_colour_manual(values=outlier_colours)+
  geom_smooth(method='loess', alpha=0.6, span=0.1, se=F)+
  labs(y="Sympatric FST")+
  ylim(0,1)+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  #geom_hline(yintercept = my_threshold, linetype='dashed', colour='red')+
  #scale_colour_viridis(option='D', discrete=T)+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_blank())+
  scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))



AllopatricFSTplot<-AllopatricFST %>%
  mutate(POS=(window_pos_1+window_pos_2)/2) %>%
  ggplot(aes(x=POS/1000000, y=avg_wc_fst))+
  geom_jitter(size=2.5,alpha=0.7, aes(colour=outlier))+
  scale_colour_manual(values=outlier_colours)+
  geom_smooth(method='loess', alpha=0.6, span=0.1, se=F)+
  labs(y="Allopatric FST")+
  ylim(0,1)+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  #geom_hline(yintercept = my_threshold, linetype='dashed', colour='red')+
  #scale_colour_viridis(option='D', discrete=T)+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_blank())+
  scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))

png("Genomewide_AllelicDivergence.png", units="in", width=15.0, height=6.0, res=300)
ggarrange(AllopatricFSTplot, SympatricFSTplot, GeneFlowLandscape, nrow=3, ncol=1)
dev.off()

#### Gene flow estimates.
######## ----- Gene flow analysis. #####
GeneFlowDf<-read_tsv("~/Desktop/CricketRADseq/CricketWGRS/Hawaii_Oceanicus_Allopatric_Oceanicus_Allopatric_Commodus_localFstats__100_100.txt")
#formatting
GeneFlowDf$chr<-gsub("Scaffold_", "", GeneFlowDf$chr)
GeneFlowDf$chr<-as.numeric(GeneFlowDf$chr)

#remove any nonsensical values for example f_d > 0 is because of noise, not any real biological signal. And remove chr larger than 14.
GeneFlowDf<-GeneFlowDf %>%
  filter(f_d >= 0 & D >= 0) %>%
  filter(chr < 15)

#Some of the fd values are nonsensical in that they're beyond the bound of 1. This is not possible since fd = 1 is the strongest possible signal of introgression (i.e. complete homogenisation of allele frequencies!).
GeneFlowDf<-GeneFlowDf %>%
  filter(f_d < 1)

#identify outliers by picking the top 1%.
# identify the 95% and 99% percentile
quantile(GeneFlowDf$f_d, 0.99, na.rm = T)
#define a threshold.
fd_threshold <- quantile(GeneFlowDf$f_d, 0.99, na.rm = T)
quantile(GeneFlowDf$f_d, 0.05, na.rm = T)
# Define SNPs meeting this threshold in the data frame.
GeneFlowDf <- GeneFlowDf %>% mutate(outlier = ifelse(GeneFlowDf$f_d > fd_threshold, "outlier", "background"))


# now plot this landscape.

colnames(GeneFlowDf) <- c("chromosome", "windowStart", "windowEnd", "D", 
                          "f_d", "f_dM", "d_f", "outlier")

GeneFlowLandscape<-GeneFlowDf %>%
  mutate(POS=(windowStart+windowEnd)/2) %>%
  ggplot(aes(x=POS/1000000, y=f_d))+
  #geom_jitter(size=2.5,alpha=0.1, colour="lightgrey")+
  geom_smooth(method='loess', alpha=0.8, span=0.05, linewidth=0.8, se=F, colour='maroon')+
  labs(y=expression(f[d]))+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_blank())+
  #scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))
  


GeneFlowLandscape

#formatting the gff data. ------
# Using genomic ranges to overlap female preference candidates from DE analysis from pop genomics analyses.
Gff<-read.table(gzfile("Toceanicus.fromTcomliftoff.genesonly.gff.gz"))  

# Split GFF by correct delimiter.
Gff<-Gff %>% separate_wider_delim(V9, ";", names = c("ID", "Name", "coverage", "sequence_id", "valid_orfs", "copy_no", "cop_numID"), too_few = "debug") %>%
  dplyr::select(V1, V4, V5, ID)

# formatting.
Gff$ID<-gsub("ID=", "", Gff$ID)
Gff$V1 <- gsub('Scaffold_', '', Gff$V1)

# Now produce range format in granges.
Gff_granges<-GRanges(seqnames = Gff$V1,
                ranges = IRanges(start = Gff$V4, end = Gff$V5),
                geneID = Gff$ID)


#### For DE genes get their distributions across the genome. 

process_gene_data <- function(joined_data, gff_data) {
  # Subset geneID by removing the last 3 characters
  joined_data$geneID2 <- substr(joined_data$geneID, 1, nchar(joined_data$geneID) - 3)
  
  # Filter Gff based on geneID2
  Gff_AllDEgenes <- gff_data[gff_data$ID %in% joined_data$geneID2,]
  
  # Create a midpoint for all genes
  Gff_AllDEgenes <- Gff_AllDEgenes %>%
    mutate(mid = (V4 + V5) / 2)
  
  # Rename columns
  colnames(Gff_AllDEgenes) <- c("chrom", "start", "end", "geneID", "position")
  
  # Clean chromosome names
  Gff_AllDEgenes$chrom <- gsub('Scaffold_', '', Gff_AllDEgenes$chrom)
  
  # Group by chromosome and count occurrences
  result <- Gff_AllDEgenes %>%
    group_by(chrom) %>%
    dplyr::count() %>%
    arrange(n) %>%
    filter(n > 5)
  
  return(result)
}

#-------------------------- Get Counts of genes for each comparison! 

GenomicCoordinatesofControlASE <- process_gene_data(control_ase_genes_DE, Gff)
GenomicCoordinatesofTcomASE <- process_gene_data(Tcom_ase_genes_DE, Gff)
GenomicCoordinatesofToceASE <- process_gene_data(Toce_ase_genes_DE, Gff)
GenomicCoordinatesofMixedASE <- process_gene_data(Mixed_ase_genes_DE, Gff)

GenomicCoordsAllSongTreatments_ASE_genes_DE<-process_gene_data_clean(AllSongTreatments_ASE_genes_DE, Gff)


#-------------------------- order levels of genes to make plots.
level_order <- c('1', '2', '3', '4', '5','6','7','8','9','10','11','12','13','14') 

ggplot(GenomicCoordinatesofTcomASE, aes(x=factor(chrom, level = level_order), y=n))+
  geom_col()+theme_bw()

ggplot(GenomicCoordinatesofToceASE, aes(x=factor(chrom, level = level_order), y=n))+
  geom_col()+theme_bw()

ggplot(GenomicCoordinatesofMixedASE, aes(x=factor(chrom, level = level_order), y=n))+
  geom_col()+theme_bw()

ggplot(GenomicCoordinatesofControlASE, aes(x=factor(chrom, level = level_order), y=n))+
  geom_col()+theme_bw()


##### ----- get a plottable dataframe containing gene coordinates for DE genes ---- ### 
process_gene_data_clean <- function(joined_data, gff_data) {
  # Subset geneID by removing the last 3 characters
  joined_data$geneID2 <- substr(joined_data$geneID, 1, nchar(joined_data$geneID) - 3)
  
  # Filter Gff based on geneID2
  Gff_AllDEgenes <- gff_data[gff_data$ID %in% joined_data$geneID2,]
  
  # Create a midpoint for all genes
  Gff_AllDEgenes <- Gff_AllDEgenes %>%
    mutate(mid = (V4 + V5) / 2)
  
  # Rename columns
  colnames(Gff_AllDEgenes) <- c("chromosome", "start", "end", "geneID", "POS")
  
  # Clean chromosome names by removing 'Scaffold_'
  Gff_AllDEgenes$chromosome <- gsub('Scaffold_', '', Gff_AllDEgenes$chromosome)
  
  # Divide POS by 1,000,000
  Gff_AllDEgenes$POS <- Gff_AllDEgenes$POS / 1000000
  
  # Return the cleaned dataframe
  return(Gff_AllDEgenes)
}


library(dplyr)
AdjustedSympatricPlot<-SympatricFSTplot +
  geom_rug(data = Alltogether_ase_genes_coords, aes(x = POS), inherit.aes = F, 
           sides = "top", length = unit(0.10, "npc"))


AdjustedAllopatricPlot<-AllopatricFSTplot +
  geom_rug(data = Alltogether_ase_genes_coords, aes(x = POS), inherit.aes = F, 
           sides = "top", colour='black', length = unit(0.10, "npc"))


AdjustedGeneflowLandscape<-GeneFlowLandscape +
  geom_rug(data = Alltogether_ase_genes_coords, aes(x = POS), inherit.aes = F, 
           sides = "top", colour='black', length = unit(0.10, "npc"))


## hmm this is not quite what I wanted. I want to colour the patterns by allele-specificity.
png("Genomewide_AllelicDivergence.png", units="in", width=15.0, height=6.0, res=300)
ggarrange(AdjustedSympatricPlot, AdjustedAllopatricPlot, AdjustedGeneflowLandscape, nrow=3, ncol=1)
dev.off()

# what is the distribution of t.oceanicus and t.commodus biased transcripts across the genome.

# To get this I first have to assign names to genes based on how they're expressed.
Tcom_ase_genes_DE<-Tcom_ase_genes_DE %>%
  mutate(bias = case_when(
    log2FoldChange > 0.0001 ~ "Toceanicus",
    log2FoldChange < -0.0001 ~ "Tcommodus"))
    

Toce_ase_genes_DE<-Toce_ase_genes_DE %>%
  mutate(bias = case_when(
    log2FoldChange > 0.0001 ~ "Toceanicus",
    log2FoldChange < -0.0001 ~ "Tcommodus"))

Mixed_ase_genes_DE<-Mixed_ase_genes_DE %>%
  mutate(bias = case_when(
    log2FoldChange > 0.0001~ "Toceanicus",
    log2FoldChange < -0.0001 ~ "Tcommodus"))


# # Function to subset datasets and bind them together
# # Load required package
# library(dplyr)
# 
# # Function to subset datasets, add first field of dataset name, and bind them together
# # Load required package
# library(dplyr)
# 
# # Function to subset datasets, add first field of dataset name, and bind them together
# subset_and_bind <- function(dataset1, dataset2, dataset3) {
#   
#   # Extract the first field of the dataset name using deparse(substitute()) to get dataset variable names
#   dataset1_prefix <- unlist(strsplit(deparse(substitute(dataset1)), split = "[_.]"))[1]
#   dataset2_prefix <- unlist(strsplit(deparse(substitute(dataset2)), split = "[_.]"))[1]
#   dataset3_prefix <- unlist(strsplit(deparse(substitute(dataset3)), split = "[_.]"))[1]
#   
#   # Subset and mutate each dataset by adding the first field of the dataset name
#   subset_toceanicus1 <- dataset1 %>%
#     filter(bias == "Toceanicus") %>%
#     mutate(file_prefix = dataset1_prefix)
#   
#   subset_tcommodus1 <- dataset1 %>%
#     filter(bias == "Tcommodus") %>%
#     mutate(file_prefix = dataset1_prefix)
#   
#   subset_toceanicus2 <- dataset2 %>%
#     filter(bias == "Toceanicus") %>%
#     mutate(file_prefix = dataset2_prefix)
#   
#   subset_tcommodus2 <- dataset2 %>%
#     filter(bias == "Tcommodus") %>%
#     mutate(file_prefix = dataset2_prefix)
#   
#   subset_toceanicus3 <- dataset3 %>%
#     filter(bias == "Toceanicus") %>%
#     mutate(file_prefix = dataset3_prefix)
#   
#   subset_tcommodus3 <- dataset3 %>%
#     filter(bias == "Tcommodus") %>%
#     mutate(file_prefix = dataset3_prefix)
#   
#   # Bind all 'Toceanicus' subsets together
#   all_toceanicus <- bind_rows(subset_toceanicus1, subset_toceanicus2, subset_toceanicus3)
#   
#   # Bind all 'Tcommodus' subsets together
#   all_tcommodus <- bind_rows(subset_tcommodus1, subset_tcommodus2, subset_tcommodus3)
#   
#   # Return both datasets
#   return(list(all_toceanicus = all_toceanicus, all_tcommodus = all_tcommodus))
# }
# 
# # Bind together the results so that you have gene information alongside all similarly biased genes.
# result <- subset_and_bind(Tcom_ase_genes_DE, Toce_ase_genes_DE, Mixed_ase_genes_DE)
# all_toceanicus_biased <- result$all_toceanicus
# all_tcommodus_biased <- result$all_tcommodus

# Now I need to partition them according to their species bias. 
process_gene_data_clean2 <- function(joined_data, gff_data) {
  # Subset geneID by removing the last 3 characters
  joined_data$geneID2 <- substr(joined_data$geneID, 1, nchar(joined_data$geneID) - 3)
  
  # Filter GFF based on geneID2
  Gff_AllDEgenes <- gff_data[gff_data$ID %in% joined_data$geneID2,]
  
  # Create a midpoint for all genes
  Gff_AllDEgenes <- Gff_AllDEgenes %>%
    mutate(mid = (V4 + V5) / 2)
  
  # Rename columns
  colnames(Gff_AllDEgenes) <- c("chromosome", "start", "end", "geneID", "POS")
  
  # Clean chromosome names by removing 'Scaffold_'
  Gff_AllDEgenes$chromosome <- gsub('Scaffold_', '', Gff_AllDEgenes$chromosome)
  
  # Divide POS by 1,000,000
  Gff_AllDEgenes$POS <- Gff_AllDEgenes$POS / 1000000
  
  # Merge with joined_data to add 'bias', 'padj', and 'log2FoldChange'
  Gff_AllDEgenes <- Gff_AllDEgenes %>%
    left_join(joined_data %>% dplyr::select(geneID2, padj, log2FoldChange), 
              by = c("geneID" = "geneID2"))
  
  # Return the cleaned dataframe with the added columns
  return(Gff_AllDEgenes)
}

# get coordinates for all the relevant datasets.
Toce_DE_gene_coords<-process_gene_data_clean2(Toce_ase_genes_DE, Gff)
Control_ASE_genes_coords<-process_gene_data_clean2(control_ase_genes_DE, Gff)
Tcom_DE_gene_coords<- process_gene_data_clean2(Tcom_ase_genes_DE, Gff)
Mixed_ase_genes_coords<-process_gene_data_clean2(Mixed_ase_genes_DE, Gff)
Alltogether_ase_genes_coords<-process_gene_data_clean(AllSongTreatments_ASE_genes_DE, Gff)

## Control set.
Control_ASE_genes_coords$change_type <- ifelse(Control_ASE_genes_coords$log2FoldChange > 0, "Positive", "Negative")

Control_ASE_genes_coords$chromosome <- factor(Control_ASE_genes_coords$chromosome, levels = sort(unique(as.numeric(as.character(Control_ASE_genes_coords$chromosome)))))

Control_summary <- Control_ASE_genes_coords %>%
  filter(as.integer(chromosome) < 15) %>%
  group_by(chromosome, change_type) %>%
  summarise(gene_count = n()) %>%
  ungroup()

# Make negative counts negative for divergent plot
Toce_summary$gene_count <- ifelse(Toce_summary$change_type == "Negative", -Toce_summary$gene_count, Toce_summary$gene_count)



### Plot where those DE genes are and their signals (what to plot -- fold change or -log10(pvalue))
Toce_DE_gene_coords$change_type <- ifelse(Toce_DE_gene_coords$log2FoldChange > 0, "Positive", "Negative")

Toce_DE_gene_coords$chromosome <- factor(Toce_DE_gene_coords$chromosome, levels = sort(unique(as.numeric(as.character(Toce_DE_gene_coords$chromosome)))))

Toce_summary <- Toce_DE_gene_coords %>%
  filter(as.integer(chromosome) < 15) %>%
  group_by(chromosome, change_type) %>%
  summarise(gene_count = n()) %>%
  ungroup()

# Make negative counts negative for divergent plot
Toce_summary$gene_count <- ifelse(Toce_summary$change_type == "Negative", -Toce_summary$gene_count, Toce_summary$gene_count)

# Create the plot
Toce_summary_plot<-ggplot(Toce_summary, aes(x = chromosome, y = gene_count, fill = change_type)) +
  geom_bar(stat = "identity", alpha=0.7) +
  labs(x = "Chromosome", y = "Number of Genes", fill = "Log2 Fold Change") +
  theme_minimal() + 
  labs(title = "T. oceanicus song DE genes")+
  scale_fill_manual(values = c("Positive" = "darkgreen", "Negative" = "purple")) +
  coord_flip() +   # Flip coordinates if you want horizontal bars, remove this line for vertical
  geom_hline(yintercept = 0, color = "black")# Add a baseline at 0

# Mixed
Tcom_DE_gene_coords$change_type <- ifelse(Tcom_DE_gene_coords$log2FoldChange > 0, "Positive", "Negative")
  
Tcom_DE_gene_coords$chromosome <- factor(Tcom_DE_gene_coords$chromosome, levels = sort(unique(as.numeric(as.character(Tcom_DE_gene_coords$chromosome)))))
  
Tcom_summary <- Tcom_DE_gene_coords %>%
    filter(as.integer(chromosome) < 15) %>%
    group_by(chromosome, change_type) %>%
    summarise(gene_count = n()) %>%
    ungroup()
  
  # Make negative counts negative for divergent plot
Tcom_summary$gene_count <- ifelse(Tcom_summary$change_type == "Negative", -Tcom_summary$gene_count, Tcom_summary$gene_count)
  
  # Create the plot
Tcom_summary_plot<-ggplot(Tcom_summary, aes(x = chromosome, y = gene_count, fill = change_type)) +
  geom_bar(stat = "identity", alpha=0.7) +
  labs(x = "Chromosome", y = "Number of Genes", fill = "Log2 Fold Change") +
  theme_minimal() + 
  labs(title = "T. commodus song DE genes")+
  scale_fill_manual(values = c("Positive" = "darkgreen", "Negative" = "purple")) +
  coord_flip() +   # Flip coordinates if you want horizontal bars, remove this line for vertical
  geom_hline(yintercept = 0, color = "black")  # Add a baseline at 0
    
    
##### MIXED -------- SUMMARY 


# Ensure chromosome is ordered numerically, even if it's a factor or character
Mixed_ase_genes_coords$chromosome <- factor(Mixed_ase_genes_coords$chromosome, levels = sort(unique(as.numeric(as.character(Mixed_ase_genes_coords$chromosome)))))
Mixed_ase_genes_coords$change_type <- ifelse(Mixed_ase_genes_coords$log2FoldChange > 0, "Positive", "Negative")

# Summarize data: count the number of positive/negative genes per chromosome
Mixed_summary <- Mixed_ase_genes_coords %>%
  filter(as.integer(chromosome) < 15) %>%
  group_by(chromosome, change_type) %>%
  summarise(gene_count = n()) %>%
  ungroup()

# Make negative counts negative for divergent plot
Mixed_summary$gene_count <- ifelse(Mixed_summary$change_type == "Negative", -Mixed_summary$gene_count, Mixed_summary$gene_count)

# Create the divergent bar plot
MixedSummaryPlot<-ggplot(Mixed_summary, aes(x = chromosome, y = gene_count, fill = change_type)) +
  geom_bar(stat = "identity", alpha = 0.7) +
  labs(x = "Chromosome", y = "Number of Genes", fill = "Log2 Fold Change") +
  theme_minimal()+
  labs(title = "Mixed song DE genes")+
  scale_fill_manual(values = c("Positive" = "darkgreen", "Negative" = "purple")) +
  coord_flip() +   # Flip coordinates if you want horizontal bars, remove this line for vertical
  geom_hline(yintercept = 0, color = "black")  # Add a baseline at 0

png("Chromosomes_DE_ASE.png", units="in", width=10.0, height=4.0, res=300)
ggarrange(Toce_summary_plot, Tcom_summary_plot, MixedSummaryPlot, ncol=3, common.legend = TRUE, legend="bottom")
dev.off()


# Join these datasets together.

Control_summary$experiment <- "Control"
Toce_summary$experiment <- "Toce"
Tcom_summary$experiment <- "Tcom"
Mixed_summary$experiment <- "Mixed"

combined_data <- rbind(Control_summary, Toce_summary, Tcom_summary, Mixed_summary)

model_chromosome_test<-glm(gene_count ~ chromosome * experiment, 
                           family = poisson(link = "log"), 
                           data = combined_data)

dispersiontest(model_chromosome_test) # not overdispersed.
summary(model_chromosome_test)


# ok now i'm writing a function which will add iMixedSummaryPlot# ok now i'm writing a function which will add in fst to these coordinates.
library(dplyr)
library(GenomicRanges)

# Function to merge FST from dataset C into Gff_AllDEgenes using coordinate matching
add_FST_with_GenomicRanges <- function(gff_all_degenes, dataset_c) {
  # Create GRanges object for Gff_AllDEgenes
  gr_gff <- GRanges(
    seqnames = gff_all_degenes$chromosome,  # Chromosome column
    ranges = IRanges(start = gff_all_degenes$start, end = gff_all_degenes$end)
  )
  
  # Create GRanges object for dataset C
  gr_dataset_c <- GRanges(
    seqnames = dataset_c$chromosome,  # Chromosome column in dataset C
    ranges = IRanges(start = dataset_c$window_pos_1, end = dataset_c$window_pos_2)
  )
  
  # Find overlaps between Gff_AllDEgenes and dataset C
  overlaps <- findOverlaps(gr_gff, gr_dataset_c)
  
  # Extract the FST column from dataset C for the matching rows
  fst_values <- dataset_c$avg_wc_fst[subjectHits(overlaps)]
  
  # Add the FST values to the gff_all_degenes dataframe
  gff_all_degenes$FST <- NA  # Initialize an FST column
  gff_all_degenes$FST[queryHits(overlaps)] <- fst_values
  
  # Return the updated dataframe with FST values
  return(gff_all_degenes)
}

# 
Toce_DE_gene_coords_FST<-add_FST_with_GenomicRanges(Toce_DE_gene_coords, SympatricFST)
Tcom_DE_gene_coords_FST<-add_FST_with_GenomicRanges(Tcom_DE_gene_coords, SympatricFST)
Mixed_ase_genes_coords_FST<-add_FST_with_GenomicRanges(Mixed_ase_genes_coords, SympatricFST)


# 
Toce_DE_gene_coords_FST<-add_FST_with_GenomicRanges(Toce_DE_gene_coords, AllopatricFST)
Tcom_DE_gene_coords_FST<-add_FST_with_GenomicRanges(Tcom_DE_gene_coords, AllopatricFST)
Mixed_ase_genes_coords_FST<-add_FST_with_GenomicRanges(Mixed_ase_genes_coords, AllopatricFST)
# AllTreatmentsOverlapping_DE_gene_coords_FST<-add_FST_with_GenomicRanges(GenomicCoordsAllSongTreatments_ASE_genes_DE, SympatricFST)
# 
# 
# Toce_DE_gene_coords_FST<-Toce_DE_gene_coords_FST[!duplicated(Toce_DE_gene_coords_FST$geneID), ]
# Tcom_DE_gene_coords_FST<-Tcom_DE_gene_coords_FST[!duplicated(Tcom_DE_gene_coords_FST$geneID), ]
# Mixed_ase_genes_coords_FST<-Mixed_ase_genes_coords_FST[!duplicated(Mixed_ase_genes_coords_FST$geneID), ]
AllTreatmentsOverlapping_DE_gene_coords_FST<-AllTreatmentsOverlapping_DE_gene_coords_FST[!duplicated(AllTreatmentsOverlapping_DE_gene_coords_FST$geneID), ]

Toce_DE_FST_Summarised<-Toce_DE_gene_coords_FST %>%
  na.omit() %>%
  group_by(chromosome, ) %>%
  summarise(n_rows = n(), mean_FST = mean(FST, na.rm = TRUE))

Tcom_DE_FST_Summarised<-Tcom_DE_gene_coords_FST %>%
  na.omit() %>%
  group_by(chromosome, ) %>%
  summarise(n_rows = n(), mean_FST = mean(FST, na.rm = TRUE))

Mixed_DE_FST_Summarised<-Mixed_ase_genes_coords_FST %>%
  na.omit() %>%
  group_by(chromosome, ) %>%
  summarise(n_rows = n(), mean_FST = mean(FST, na.rm = TRUE))


ggplot(Toce_DE_FST_Summarised, aes(x=n_rows, y=mean_FST, colour=chromosome))+
  geom_point(size=4, alpha=0.6)+
  theme_pubr()+labs(x="Number of significant DE genes (T. oceanicus song)",
                    y="Mean Sympatric FST")

ggplot(Tcom_DE_FST_Summarised, aes(x=n_rows, y=mean_FST, colour=chromosome))+
  geom_point(size=4, alpha=0.6)+
  theme_pubr()+labs(x="Number of significant DE genes (T. commodus song)",
                    y="Mean Sympatric FST")


ggplot(Mixed_DE_FST_Summarised, aes(x=n_rows, y=mean_FST, colour=chromosome))+
  geom_point(size=4, alpha=0.6)+
  theme_pubr()+labs(x="Number of significant DE genes (Mixed song)",
                    y="Mean Sympatric FST")

# testing that correlation.
cor.test(Toce_DE_FST_Summarised$n_rows, Toce_DE_FST_Summarised$mean_FST, method=c("pearson"))
cor.test(Tcom_DE_FST_Summarised$n_rows, Tcom_DE_FST_Summarised$mean_FST, method=c("pearson"))
cor.test(Mixed_DE_FST_Summarised$n_rows, Mixed_DE_FST_Summarised$mean_FST, method=c("pearson"))


ggplot(Toce_DE_gene_coords_FST, aes(x=FST, fill=bias))+geom_density(alpha=0.5)

FSTTcom<-ggplot(Tcom_DE_gene_coords_FST, aes(x=bias, y=FST, fill=bias))+geom_boxplot(size=1, width=0.3)+
  scale_fill_manual(values = c("purple", "darkgreen"))+theme_bw()+theme(legend.position='none')+
  labs(y="FST - T. commodus song exposure")
  
FSTToce<-ggplot(Toce_DE_gene_coords_FST, aes(x=bias, y=FST, fill=bias))+geom_boxplot(size=1, width=0.3)+
  scale_fill_manual(values = c("purple", "darkgreen"))+theme_bw()+ theme(legend.position='none')+
  labs(y="FST - T. oceanicus song exposure")

FSTMixed<-ggplot(Mixed_ase_genes_coords_FST, aes(x=bias, y=FST, fill=bias))+geom_boxplot(size=1, width=0.3)+
  scale_fill_manual(values = c("purple", "darkgreen"))+theme_bw()+ theme(legend.position='none')+
  labs(y="FST - Heterogenous song exposure")

AllTreatmentsOverlapping_DE_gene_coords_FST<-na.omit(AllTreatmentsOverlapping_DE_gene_coords_FST)

mean(Toce_DE_gene_coords_FST$FST)
mean(Tcom_DE_gene_coords_FST$FST)
mean(AllTreatmentsOverlapping_DE_gene_coords_FST$FST)

Tcom_DE_gene_coords_FST %>%
  group_by(bias) %>%
  summarise(meanFST=mean(FST)) #190 genes. Tcom FST = 0.341, Toce FST=0.382


Toce_DE_gene_coords_FST %>%
  group_by(bias) %>%
  summarise(meanFST=mean(FST)) %>%
  ungroup() %>%
  ggplot(aes(x=bias, y=FST))+
           geom_boxplot()
         #174 genes. Tcom FST=0.341, Toce FST=0.382
mean(SympatricFST$avg_wc_fst)

SympatryFSTHist<-ggplot(SympatricFST, aes(x=avg_wc_fst))+
  geom_density(fill='grey', alpha=0.9)+
  geom_vline(xintercept = 0.341157, linetype='dashed')+
  geom_vline(xintercept = 0.4535654, linetype='dashed', colour='red')+
  theme_bw()+labs(x="All genes - FST")

  
OverlappingGenesFSTDistribution<-ggplot(AllTreatmentsOverlapping_DE_gene_coords_FST, (aes(x=FST)))+
  geom_density(fill='grey', alpha=0.7)+
  geom_vline(xintercept=0.7555915, colour='red')+
  theme_bw()+labs(x="Overlapping DE genes - FST")

median(AllTreatmentsOverlapping_DE_gene_coords_FST$FST)

png("SymHistvsOverlappingGeneHist.png", units="in", width=6.0, height=2.0, res=300)
ggarrange(SympatryFSTHist, OverlappingGenesFSTDistribution)
dev.off()

#define a threshold.
quantile(SympatricFST$avg_wc_fst, 0.95, na.rm = T)

#Identify suites of genes that are differientiated through candidate approach.
Outliers_Toce_DE_gene_coords_FST<-Toce_DE_gene_coords_FST %>%
  filter(FST > 0.7555915)


Outliers_Tcom_DE_gene_coords_FST<-Tcom_DE_gene_coords_FST %>%
  filter(FST > 0.7555915)


AllTreatmentsOverlapping_DE_gene_coords_FST %>%
  filter(FST > 0.7555915)
  
intersect(Outliers_Toce_DE_gene_coords_FST$geneID, Outliers_Tcom_DE_gene_coords_FST$geneID)


# Regucalcin is the only gene which is differentially allelic between species, both song-specific treatments and shows FST in the 5% outlier range. It is also the only known preference gene. 


#####------   regucalcin1 seems to be the only gene which is within an FST peak and is DE between alleles in both song conditions. ----------

RGN_AlllopatricFST<-AllopatricFST %>%
  filter(chromosome == 3) %>%
  mutate(POS=(window_pos_1+window_pos_2)/2) %>%
  ggplot(aes(x=POS/1000000, y=avg_wc_fst))+
  geom_jitter(size=2.5,alpha=0.7)+
  #geom_smooth(method='loess', alpha=0.6, span=0.1, se=F)+
  labs(y="Allopatric FST")+
  ylim(0,1)+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  #geom_hline(yintercept = my_threshold, linetype='dashed', colour='red')+
  #scale_colour_viridis(option='D', discrete=T)+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))+
  #xlim(40, 150)+
  geom_vline(xintercept = 117.032609, linetype='dashed', colour='red')
  

RGN_SympatricFST<-SympatricFST %>%
  filter(chromosome == 3) %>%
  mutate(POS=(window_pos_1+window_pos_2)/2) %>%
  ggplot(aes(x=POS/1000000, y=avg_wc_fst))+
  geom_jitter(size=2.5,alpha=0.7,)+
  #geom_smooth(method='loess', alpha=0.6, span=0.1, se=F)+
  labs(y="Sympatric FST")+
  ylim(0,1)+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  #geom_hline(yintercept = my_threshold, linetype='dashed', colour='red')+
  #scale_colour_viridis(option='D', discrete=T)+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))+
  #xlim(100, 130)+
  geom_vline(xintercept = 117.032609, linetype='dashed', colour='red')



RGN_geneflow<-GeneFlowDf %>%
  filter(chromosome == 3) %>%
  mutate(POS=(windowStart+windowEnd)/2) %>%
  ggplot(aes(x=POS/1000000, y=f_d))+
  #geom_jitter(size=2.5,alpha=0.1, aes(colour=outlier))+
  geom_smooth(method='loess', alpha=0.8, span=0.01, se=F, colour='maroon')+
  labs(y=expression(f[d]))+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  #scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))+
  geom_vline(xintercept = 117.0211909, linetype='dashed', colour='red')+
  geom_vline(xintercept = 117.0326609, linetype='dashed', colour='red')
  #xlim(110, 120)



# characterising RGN --- is there any potential for this to be driven by a selective sweep situation.

########## ------------ Tajima's D in 50kb windows for allopatric commodus -------- ####
allopatric_oceanicus_tajd<-read_tsv("~/Desktop/CricketRADseq/CricketWGRS/allopatry_oceanicus.Tajima.D")

#quick change of the chr col name to actually be plottable.
allopatric_oceanicus_tajd$CHROM<-gsub("Scaffold_", "", allopatric_oceanicus_tajd$CHROM)
allopatric_oceanicus_tajd$CHROM<-as.numeric(allopatric_oceanicus_tajd$CHROM)

#filter out taj d with low snp numbers. ought to be at least 1k. 
allopatric_oceanicus_tajd<-allopatric_oceanicus_tajd %>%
  filter(allopatric_oceanicus_tajd$N_SNPS > 500) %>%
  filter(CHROM < 15)

quantile(allopatric_oceanicus_tajd$TajimaD, 0.01, na.rm = T)
allopatric_oceanicus_tajd <- allopatric_oceanicus_tajd %>% mutate(outlier = ifelse(allopatric_oceanicus_tajd$TajimaD > -1.418294, "background", "outlier"))

names(allopatric_oceanicus_tajd)[names(allopatric_oceanicus_tajd) == 'CHROM'] <- 'chromosome'


#plot tajimas d
RGN_allo_oceanicus_tajd<-allopatric_oceanicus_tajd  %>%
  filter(chromosome == 3) %>%
  ggplot(aes(x=BIN_START/1000000, y=TajimaD))+
  geom_jitter(size=2.5,alpha=0.7, aes(colour=outlier))+
  scale_colour_manual(values=outlier_colours)+
  labs(y="Tajima D (T. oceanicus)")+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  geom_hline(yintercept = -1.41829, linetype='dashed', colour='red')+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=16))+
  theme(strip.text.x = element_text(size = 14))+
  geom_vline(xintercept = 117.032609, linetype='dashed', colour='red')
  



# same thing for commodus.
########## ------------ Tajima's D in 50kb windows for allopatric commodus -------- ####
allopatric_commodus_tajd<-read_tsv("~/Desktop/CricketRADseq/CricketWGRS/allopatry_commodus.Tajima.D")

#quick change of the chr col name to actually be plottable.
allopatric_commodus_tajd$CHROM<-gsub("Scaffold_", "", allopatric_commodus_tajd$CHROM)
allopatric_commodus_tajd$CHROM<-as.numeric(allopatric_commodus_tajd$CHROM)

#filter out taj d with low snp numbers. ought to be at least 1k. 
allopatric_commodus_tajd<-allopatric_commodus_tajd %>%
  filter(allopatric_commodus_tajd$N_SNPS > 500) %>%
  filter(CHROM < 15)

quantile(allopatric_commodus_tajd$TajimaD, 0.01, na.rm = T)

allopatric_commodus_tajd <- allopatric_commodus_tajd %>% mutate(outlier = ifelse(allopatric_commodus_tajd$TajimaD > -0.8754326, "backgroun", "outlier"))

names(allopatric_commodus_tajd)[names(allopatric_commodus_tajd) == 'CHROM'] <- 'chromosome'


#plot tajimas d
RGN_allo_commodus_tajd<-allopatric_commodus_tajd  %>%
  filter(chromosome == 3) %>%
  ggplot(aes(x=BIN_START/1000000, y=TajimaD))+
  geom_jitter(size=2.5,alpha=0.7, aes(colour=outlier))+
  scale_colour_manual(values=outlier_colours)+
  labs(y="Tajima D (T. commodus)")+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  geom_hline(yintercept = -0.8754326, linetype='dashed', colour='red')+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=16))+
  theme(strip.text.x = element_text(size = 14))+
  geom_vline(xintercept = 117.032609, linetype='dashed', colour='red')

RGN_populationgenomics<-ggarrange(RGN_AlllopatricFST, RGN_SympatricFST, RGN_geneflow,  ncol=1, nrow=3)

RGN_sweep<-ggarrange(RGN_allo_commodus_tajd, RGN_allo_oceanicus_tajd, ncol=1, nrow=2)



png("RGN_AllelicDivergence.png", units="in", width=10.0, height=5.0, res=300)
annotate_figure(RGN_populationgenomics)
dev.off()

png("RGN_Sweep.png", units="in", width=10.0, height=5.0, res=300)
annotate_figure(RGN_sweep)
dev.off()



### add in evidence of male song (short chirp interval)
malesong_shortchirpinterval<- read.csv("MaleSongShortChirpInterval_Positions.csv")
malesong_shortchirpinterval <- malesong_shortchirpinterval %>%
  select(chr, pos, Parameter) %>%
  mutate(POS=pos/1000000)

colnames(malesong_shortchirpinterval) <- c("chromosome", "position", "Parameter", "POS")
malesong_shortchirpinterval_3<-malesong_shortchirpinterval %>% 
  filter(chromosome == "3")




AllopatricFSTplot+geom_rug(data = Mixed_ase_genes_coords, aes(x = POS), inherit.aes = F, 
                             sides = "top", colour='pink', length = unit(0.10, "npc"))
  



ZoomedInShortChirpIntervalHits<-SympatricFST %>%
  mutate(POS=(window_pos_1+window_pos_2)/2) %>%
  ggplot(aes(x=POS/1000000, y=avg_wc_fst))+
  geom_jitter(size=2.5,alpha=0.7, aes(colour=outlier))+
  scale_colour_manual(values=outlier_colours)+
  labs(y="Allopatric FST")+
  ylim(0,1)+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_blank())+
  scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))+
  geom_rug(data = malesong_shortchirpinterval, aes(x = POS), inherit.aes = F, 
         sides = "top", colour='blue', length = unit(0.10, "npc"))

png("RGN_MaleSongShortChirp.png", units="in", width=15.0, height=4.0, res=300)
ZoomedInShortChirpIntervalHits
dev.off()



##### I want to use Tajima's D to ask whether female preference genes are evolving under directional selection and whether there are differences based on bias.
#Toce_DE_gene_coords, Tcom_DE_gene_coords, Mixed_DE_gene_coords: all have coordinates. I want to intersect this with Tajimas D. 
#allopatric_commodus_tajd,
#allopatric_oceanicus_tajd.

# Join Tajimas D columns together.
merge_coords_files <- function(Toce_coords, Tcom_coords, Mixed_coords) {
  # Add identifier column to each dataset
  Toce_DE_gene_coords <- Toce_DE_gene_coords %>%
    mutate(Condition = "Toce")
  
  Tcom_DE_gene_coords <- Tcom_DE_gene_coords %>%
    mutate(Condition = "Tcom")
  
  Mixed_ase_genes_coords <- Mixed_ase_genes_coords %>%
    mutate(Condition = "Mixed")
  
  # Merge the three datasets
  merged_coords <- bind_rows(Toce_DE_gene_coords, Tcom_DE_gene_coords, Mixed_ase_genes_coords)
  
  return(merged_coords)
}

Merged_Coords<-merge_coords_files(Toce_DE_gene_coords, Tcom_DE_gene_coords, Mixed_ase_genes_coords)

# function for tajimas d and coords overlap.
library(tidyverse)
library(GenomicRanges)

join_coords_tajimasD <- function(Coords, TajimasD) {
  # Rename columns in TajimasD and ensure valid 'end' values
  TajimasD <- TajimasD %>%
    rename(chromosome = CHROM, start = BIN_START) %>%
    arrange(chromosome, start) %>%
    mutate(end = lead(start, default = max(start) + 50000)) %>%
    filter(end > start)  # Ensure end > start
  
  # Convert Coords to GRanges
  gr_coords <- makeGRangesFromDataFrame(Coords, 
                                        seqnames.field = "chromosome", 
                                        start.field = "start", 
                                        end.field = "end", 
                                        keep.extra.columns = TRUE)
  
  # Convert TajimasD to GRanges
  gr_tajimasD <- makeGRangesFromDataFrame(TajimasD, 
                                          seqnames.field = "chromosome", 
                                          start.field = "start", 
                                          end.field = "end",
                                          keep.extra.columns = TRUE)
  
  # Find overlaps and join
  overlaps <- findOverlaps(gr_coords, gr_tajimasD)
  joined_data <- cbind(as.data.frame(gr_coords[queryHits(overlaps)]), 
                       as.data.frame(gr_tajimasD[subjectHits(overlaps)]))
  
  return(joined_data)
}


# Oceanicus Song.
Merged_Song_TajimasD_Oceanicus<-join_coords_tajimasD(Merged_Coords, allopatric_oceanicus_tajd)
Merged_song_TajimasD_Commodus<-join_coords_tajimasD(Merged_Coords, allopatric_commodus_tajd)

Merged_Song_TajimasD_Oceanicus <- Merged_Song_TajimasD_Oceanicus[, !duplicated(names(Merged_Song_TajimasD_Oceanicus))]

Merged_song_TajimasD_Commodus <- Merged_song_TajimasD_Commodus[, !duplicated(names(Merged_song_TajimasD_Commodus))]


# two tailed for differences between different biases and conditions.
wilcox.test(TajimaD ~ bias, data=Merged_Song_TajimasD_Oceanicus,subset = Merged_Song_TajimasD_Oceanicus$Condition=="Tcom")
wilcox.test(TajimaD ~ bias, data=Merged_Song_TajimasD_Oceanicus,subset = Merged_Song_TajimasD_Oceanicus$Condition=="Mixed")
wilcox.test(TajimaD ~ bias, data=Merged_Song_TajimasD_Oceanicus, subset = Merged_Song_TajimasD_Oceanicus$Condition=="Toce")

wilcox.test(TajimaD ~ bias, data=Merged_song_TajimasD_Commodus,subset = Merged_song_TajimasD_Commodus$Condition=="Tcom")
wilcox.test(TajimaD ~ bias, data=Merged_song_TajimasD_Commodus,subset = Merged_song_TajimasD_Commodus$Condition=="Mixed")
wilcox.test(TajimaD ~ bias, data=Merged_song_TajimasD_Commodus, subset = Merged_song_TajimasD_Commodus$Condition=="Toce")
mean(allopatric_commodus_tajd$TajimaD)
mean(allopatric_oceanicus_tajd$TajimaD)

#one tailed difference - are female response genes under divergent selection (on average).
mean(SympatricFST$avg_wc_fst)
t.test( TajimaD ~ bias, data=Merged_Song_TajimasD_Oceanicus, mu=0.341157)


TajimasDOCeanicusPopulations<-ggplot(Merged_Song_TajimasD_Oceanicus, aes(x=bias, y=TajimaD, fill=bias, colour=bias))+
  geom_violin(alpha = 0.5) +
  geom_quasirandom(alpha=0.2) +
  theme(legend.position = "none")+theme_half_open()+
  scale_colour_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  scale_fill_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  geom_hline(yintercept = -0.3632673, colour='red', linetype='dashed')+
  geom_hline(yintercept = 0, colour='black', linetype='dashed')+
  stat_summary(fun = "mean",
               geom = "crossbar", 
               width = 0.5,
               colour = "black")+facet_wrap(~Condition)+
  labs(y="Tajima's D \n
       (T. oceanicus individuals)",
       x= "Allelic bias")+
  theme(axis.title.y = element_text(size=9))+
  ylim(-2, 2)

mean(allopatric_commodus_tajd$TajimaD)

wilcox.test(Merged_Song_TajimasD_Oceanicus$TajimaD, mu=-0.3632673) # no diff on female preference genes.
wilcox.test(Merged_song_TajimasD_Commodus$TajimaD, mu=-0.1190121) # higher on female preference genes.


TajimasDCommodusPopulations<-ggplot(Merged_song_TajimasD_Commodus, aes(x=bias, y=TajimaD, fill=bias, colour=bias))+
  geom_violin(alpha = 0.5, size=0.2) +
  geom_quasirandom(alpha = 0.2) +
  theme(legend.position = "none")+theme_half_open()+
  scale_colour_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  scale_fill_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  geom_hline(yintercept = -0.1190121, colour='red', linetype='dashed')+
  stat_summary(fun = "mean",
               geom = "crossbar", 
               width = 0.5,
               colour = "black")+
  facet_wrap(~Condition)+
  labs(y="Tajima's D \n
       (T. commodus individuals)",
       x="Allelic bias")+
  theme(axis.title.y = element_text(size=9))+
  ylim(-2, 2)


HistogramTajimasDCommodus<-ggplot(allopatric_commodus_tajd, aes(x=TajimaD))+
         geom_density()+theme_pubr()+
  labs(x="Tajima's D
       (T. commodus individuals)",
       y="count")+
  geom_vline(xintercept = -0.3632673, colour='black', linetype='dashed')+
  geom_vline(xintercept = -0.3397173, colour='red', linetype='dashed')


HistogramTajimasDOceanicus<-ggplot(allopatric_oceanicus_tajd, aes(x=TajimaD))+
  geom_density()+theme_pubr()+
  labs(x="Tajima's D
       (T. oceanicus individuals)",
       y="count")+
  geom_vline(xintercept = -0.1190121, colour='black', linetype='dashed')+
  geom_vline(xintercept = -0.06293803, colour='red', linetype='dashed')


png("HistogramsTajimasD.png", units="in", width=3, height=4.0, res=300)
ggarrange(HistogramTajimasDCommodus, HistogramTajimasDOceanicus, nrow=2, ncol=1)
dev.off()

Toceanicus_song_TajimasD_test <- Toceanicus_song_TajimasD_test[, !duplicated(names(Toceanicus_song_TajimasD_test))]

Tcommodus_song_TajimasD_test <- Tcommodus_song_TajimasD_test[, !duplicated(names(Tcommodus_song_TajimasD_test))]

ggarrange(Toceanicus_song_TajimasD_test, TajimasDCommodusPopulations, )

# ##### Do the same thing with Pi calculated across the genome.
# 
# NucDivTeleogryllus<-read_table("~/Desktop/CricketRADseq/GenomicAnalysisofRADseq/pixy_teleogryllus_pi.txt", col_names = TRUE)
# #Omit NAs in nuc diversity.
# NucDivTeleogryllus<-na.omit(NucDivTeleogryllus)
# NucDivTeleogryllus$chromosome<-gsub("Scaffold_", "", NucDivTeleogryllus$chromosome)
# 
# #Ask how many scaffolds+ windows there are.
# NoofScafd_NucDiv<-NucDivTeleogryllus %>% 
#   group_by(chromosome) %>%
#   summarise(no_of_windows = n()) %>%
#   filter(no_of_windows > 100)
# 
# # Filter weird scaffolds.
# NucDivTeleogryllus <- NucDivTeleogryllus%>%
#   filter(chromosome %in% NoofScafd_NucDiv$chromosome)

join_coords_nucleotideDiversity <- function(Coords, NucleotideDiversity) {
  # Rename columns in NucleotideDiversity for compatibility
  NucleotideDiversity <- NucleotideDiversity %>%
    rename(chromosome = chromosome,
           start = window_pos_1,
           end = window_pos_2) %>%
    arrange(chromosome, start)

  # Convert Coords to GRanges
  gr_coords <- makeGRangesFromDataFrame(Coords,
                                        seqnames.field = "chromosome",
                                        start.field = "start",
                                        end.field = "end",
                                        keep.extra.columns = TRUE)

  # Convert NucleotideDiversity to GRanges
  gr_nuc_div <- makeGRangesFromDataFrame(NucleotideDiversity,
                                         seqnames.field = "chromosome",
                                         start.field = "start",
                                         end.field = "end",
                                         keep.extra.columns = TRUE)

  # Find overlaps and join
  overlaps <- findOverlaps(gr_coords, gr_nuc_div)
  joined_data <- cbind(as.data.frame(gr_coords[queryHits(overlaps)]),
                       as.data.frame(gr_nuc_div[subjectHits(overlaps)]))

  return(joined_data)
}

add_control_group <- function(joined_data, NucleotideDiversity) {
  library(dplyr)
  
  # Extract the number of rows (dummycount) from the first function's output
  dummycount <- nrow(joined_data)
  
  # Ensure the control group uses the same column as the first function output
  # Selecting only `avg_wc_fst` to match joined_data and adding the control label
  random_subset <- NucleotideDiversity %>%
    select(avg_wc_fst) %>%
    slice_sample(n = dummycount) %>%
    mutate(bias = "GenomicControl")  # Label control group
  
  # Ensure joined_data has bias column, label as "Observed"
  joined_data <- joined_data %>%
    mutate(bias = "Observed") %>%
    select(avg_wc_fst, bias)  # Align columns to match control group's structure
  
  # Combine observed data with the control group
  final_data <- bind_rows(joined_data, random_subset)
  
  return(final_data)
}


# 
# Pi_Merged_Coords<-join_coords_nucleotideDiversity(Merged_Coords, NucDivTeleogryllus)
# 
# Pi_Merged_Coords <- Pi_Merged_Coords[, !duplicated(names(Pi_Merged_Coords))]
# 
# ggplot(Pi_Merged_Coords, aes(x=bias, y=avg_pi, fill=bias))+
#   geom_boxplot(alpha = 0.75, size=0.7, width=0.5) +
#   geom_quasirandom(alpha = 0.2, aes(colour=bias)) +
#   theme(legend.position = "none")+theme_bw()+
#   facet_wrap(~ pop + Condition, nrow = 2)+
#   labs(y=expression("Nucleotide Diversity"~(pi)),
#        x="")
# 
# 
# t.test(avg_pi ~ bias, data=Pi_Merged_Coords)


# ---------------- What about FST? --------------

# Sympatry.
SympatricFST_Merged_Coords<-join_coords_nucleotideDiversity(Merged_Coords, SympatricFST)


SympatricFST_Merged_Coords <- SympatricFST_Merged_Coords[, !duplicated(names(SympatricFST_Merged_Coords))]

Sympatry_test_FemalePref<-ggplot(SympatricFST_Merged_Coords, aes(x=bias, y=avg_wc_fst, fill=bias))+
  geom_violin(alpha=0.3) +
  geom_quasirandom(alpha = 0.2, size=3, aes(colour=bias)) +
  geom_boxplot(alpha = 0.75, size=0.7, width=0.3) +
  geom_hline(yintercept = 0.341157, colour='red', linetype='dashed')+
  scale_colour_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  scale_fill_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  theme(legend.position = "none")+theme_half_open()+
  facet_wrap(~ Condition, ncol = 3)+
  labs(y="Sympatric FST",
       x="")+
  ylim(0, 1)

# Allopatry
AllopatryFST_Merged_Coords<-join_coords_nucleotideDiversity(Merged_Coords, AllopatricFST)

AllopatryFST_Merged_Coords <- AllopatryFST_Merged_Coords[, !duplicated(names(AllopatryFST_Merged_Coords))]


Allopatry_test_FemalePref<-ggplot(AllopatryFST_Merged_Coords, aes(x=bias, y=avg_wc_fst, fill=bias))+
  geom_violin(alpha=0.3) +
  geom_quasirandom(alpha = 0.2, size=3, aes(colour=bias)) +
  scale_colour_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  scale_fill_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))+
  geom_boxplot(alpha = 0.75, size=0.7, width=0.3) +
  geom_hline(yintercept = 0.3235918, colour='red', linetype='dashed')+
  theme(legend.position = "none")+theme_half_open()+
  facet_wrap(~ Condition, ncol = 3)+
  labs(y="Allopatric FST",
       x="Allelic bias")+
  ylim(0, 1)

# Statistical tests for differences between allelically-biased genes. 

wilcox.test(avg_wc_fst ~ bias, data=AllopatryFST_Merged_Coords,subset = AllopatryFST_Merged_Coords$Condition=="Tcom")
wilcox.test(avg_wc_fst ~ bias, data=AllopatryFST_Merged_Coords,subset = AllopatryFST_Merged_Coords$Condition=="Mixed")
wilcox.test(avg_wc_fst ~ bias, data=AllopatryFST_Merged_Coords, subset = AllopatryFST_Merged_Coords$Condition=="Toce")

wilcox.test(avg_wc_fst ~ bias, data=SympatricFST_Merged_Coords,subset = SympatricFST_Merged_Coords$Condition=="Tcom")
wilcox.test(avg_wc_fst ~ bias, data=SympatricFST_Merged_Coords,subset = SympatricFST_Merged_Coords$Condition=="Mixed")
wilcox.test(avg_wc_fst ~ bias, data=SympatricFST_Merged_Coords, subset = SympatricFST_Merged_Coords$Condition=="Toce")

mean(SympatricFST$avg_wc_fst)
mean(AllopatricFST$avg_wc_fst)



#one tailed difference - are female response genes under divergent selection (on average).
mean(SympatricFST$avg_wc_fst)
wilcox.test(SympatricFST_Merged_Coords$avg_wc_fst, mu=0.341157)
wilcox.test(AllopatryFST_Merged_Coords$avg_wc_fst, mu=0.3235918)



HistogramSympatricFST<-ggplot(SympatricFST, aes(x=avg_wc_fst))+
  geom_histogram(fill='white', colour='black', alpha=0.3)+theme_pubr()+
  labs(x="Sympatric FST",
       y="count")+
  geom_vline(xintercept = 0.341157, colour='black', linetype='dashed')+
  geom_vline(xintercept = 0.3355823, colour='red', linetype='dashed')


HistogramAllopatricFST<-ggplot(AllopatricFST, aes(x=avg_wc_fst))+
  geom_histogram(fill='white', colour='black', alpha=0.3)+theme_pubr()+
  labs(x="Allopatric FST",
       y="count")+
  geom_vline(xintercept = 0.3235918, colour='black', linetype='dashed')+
  geom_vline(xintercept = 0.3561248, colour='red', linetype='dashed')

png("HistogramsFST.png", units="in", width=3, height=4.5, res=300)
ggarrange(HistogramAllopatricFST, HistogramSympatricFST, nrow=2, ncol=1)
dev.off()

### Really intriguing patterns of FST patterns in female response genes!
## Genes involved in responding to T.commodus and heterogenous song are under stronger divergence in T.oceanicus. 
## Stronger divergence for this subset of genes in T. oceanicus, except in response to T. oceanicus song. Implies some level of selection on response to heterospecific songs in T. oceanicus.
## Tajimas D in T. commodus populations shows no difference between Toce versus Tcom biased genes. 
## Tajimas D in T. oceanicus populations shows clear difference: T. oceanicus biased genes show lower Tajimas D in heterogenous song and T.commodus song.


## FST gets weaker in sympatry implying increased gene flow in 

ggarrange(Sympatry_test_FemalePref, Allopatry_test_FemalePref, nrow=2, common.legend = T)


###### Now finally with gene flow -- is gene flow homogenising female pref genes in sympatry.

join_coords_geneflow <- function(Coords, geneflowdf) {
  # Rename columns in NucleotideDiversity for compatibility
  geneflowdf <- geneflowdf %>%
    rename(chromosome = chromosome,
           start = windowStart,
           end = windowEnd) %>%
    arrange(chromosome, start)

  # Convert Coords to GRanges
  gr_coords <- makeGRangesFromDataFrame(Coords,
                                        seqnames.field = "chromosome",
                                        start.field = "start",
                                        end.field = "end",
                                        keep.extra.columns = TRUE)

  # Convert NucleotideDiversity to GRanges
  gr_nuc_div <- makeGRangesFromDataFrame(geneflowdf,
                                         seqnames.field = "chromosome",
                                         start.field = "start",
                                         end.field = "end",
                                         keep.extra.columns = TRUE)

  # Find overlaps and join
  overlaps <- findOverlaps(gr_coords, gr_nuc_div)
  joined_data <- cbind(as.data.frame(gr_coords[queryHits(overlaps)]),
                       as.data.frame(gr_nuc_div[subjectHits(overlaps)]))

  return(joined_data)
}

GeneFlow_Merged_Coords<-join_coords_geneflow(Merged_Coords, GeneFlowDf)

GeneFlow_Merged_Coords <- GeneFlow_Merged_Coords[, !duplicated(names(GeneFlow_Merged_Coords))]

mean(GeneFlow_Merged_Coords$f_d)
mean(GeneFlowDf$f_d)

GeneFlow_Merged_Coords$geneID<-paste0(GeneFlow_Merged_Coords$geneID, ".t1")

GeneFlow_Merged_Coords$Symbol<-Annotations$Preferred_name[match(GeneFlow_Merged_Coords$geneID, Annotations$geneID)]



# Define the function
generate_random_distribution <- function(data, variable, n_rows = 1000, n_iterations = 1000) {
  means <- numeric(n_iterations)  # Initialize a vector to store the means
  
  for (i in 1:n_iterations) {
    subset <- data[sample(nrow(data), n_rows, replace = FALSE), ]  # Randomly sample n_rows rows
    means[i] <- mean(subset[[variable]], na.rm = TRUE)  # Calculate the mean of the specified variable
  }
  
  return(means)  # Return the vector of means
}


# Example usage
# Assuming GeneFlowDf is your dataset and 'f_d' is the column of interest
random_means_fd <- generate_random_distribution(GeneFlowDf, variable = "f_d", n_rows = 1000, n_iterations = 1000)
SympatricFST<-generate_random_distribution(SympatricFST, variable="avg_wc_fst", n_rows=1000, n_iterations = 1000)
# Plot the distribution of means
hist(random_means_fd, main = "Random Distribution of Means", xlab = "Mean f_d", col = "lightblue", border = "black")
abline
wilcox.test(GeneFlowDf$f_d, mu=0.1206082)
mean(GeneFlowDf$f_d)

wilcox.test(f_d ~ bias, data=GeneFlow_Merged_Coords,subset = GeneFlow_Merged_Coords$Condition=="Tcom")
wilcox.test(f_d ~ bias, data=GeneFlow_Merged_Coords,subset = GeneFlow_Merged_Coords$Condition=="Mixed")
wilcox.test(f_d ~ bias, data=GeneFlow_Merged_Coords, subset = GeneFlow_Merged_Coords$Condition=="Toce")


ggplot(GeneFlow_Merged_Coords, aes(x=bias, y=f_d, fill=bias))+
  geom_violin(alpha=0.3) +
  geom_quasirandom(alpha = 0.2, size=3, aes(colour=bias)) +
  geom_boxplot(alpha = 0.75, size=0.7, width=0.3) +

  theme(legend.position = "none")+theme_bw()+
  facet_wrap(~ Condition, ncol = 3)+
  labs(y="Gene flow (fd)",
       x="Allelic bias")


png("PopulationGeneticTestsofDivergence.png", units="in", width=8.5, height=10.0, res=300)
ggarrange(Sympatry_test_FemalePref, Allopatry_test_FemalePref, 
          TajimasDOCeanicusPopulations, TajimasDCommodusPopulations,
          nrow=4, common.legend = T)
dev.off()

library(GenomicRanges)
library(dplyr)

library(GenomicRanges)
library(dplyr)

    
test<-add_control_group(SympatricFST_Merged_Coords, SympatricFST)

SympatricFST_Merged_Coords %>%
  group_by(bias) %>%
  summarize(row_count = n(), .groups = 'drop') %>%
  summarise(dummycount = round(mean(row_count))) %>%
  pull(dummycount)

random_subset <- NucleotideDiversity %>%
  select(avg_wc_fst) %>%
  slice_sample(n = dummycount) %>%
  mutate(bias = "GenomicControl")



# Sympatry.
join_coords_nucleotideDiversity(Alltogether_ase_genes_coords, SympatricFST)

########### Get the outliers from the Sympatric comparison.

SympatricFST_Merged_Coords_outliers<-SympatricFST_Merged_Coords %>%
  filter(outlier == "outlier")

AllopatricFST_Merged_Coords_outliers<-AllopatryFST_Merged_Coords %>%
  filter(outlier == "outlier")

# get outliers for oceanicus where we can actually perturb divergence in the lab.

allopatric_oceanicus_tajd_outlier<-Merged_Song_TajimasD_Oceanicus %>%
  filter(outlier == "outlier")


Outliers_To_Perturb<-intersect(SympatricFST_Merged_Coords_outliers$geneID, allopatric_oceanicus_tajd_outlier$geneID)

SympatricFST_Merged_Coords_outliers$Symbol<-Mixed_ase_genes_DE$Symbol[match(SympatricFST_Merged_Coords_outliers$geneID, Mixed_ase_genes_DE$geneID)]




################ ------ need to get outliers for sympatry and allopatry respesctively to figure out what genes of interest there are ----#### 
AllopatricFST_Merged_Coords_outliers$geneID<-paste0(AllopatricFST_Merged_Coords_outliers$geneID, ".t1")
SympatricFST_Merged_Coords_outliers$geneID<-paste0(SympatricFST_Merged_Coords_outliers$geneID, ".t1")

SympatricFST_Merged_Coords_outliers$Symbol<-Annotations$Preferred_name[match(SympatricFST_Merged_Coords_outliers$geneID, Annotations$geneID)]
AllopatricFST_Merged_Coords_outliers$Symbol<-Annotations$Preferred_name[match(AllopatricFST_Merged_Coords_outliers$geneID, Annotations$geneID)]

FlyAnnotsSympatricOutliers<-orthologs(genes = SympatricFST_Merged_Coords_outliers$Symbol, species = "fruit fly")
FlyAnnotsAllopatricOutliers<-orthologs(genes = AllopatricFST_Merged_Coords_outliers$Symbol, species = "fruit fly")

SympatricFST_Merged_Coords_outliers$Flybase<-FlyAnnotsSympatricOutliers$symbol[match(SympatricFST_Merged_Coords_outliers$Symbol, FlyAnnotsSympatricOutliers$human_symbol)]
AllopatricFST_Merged_Coords_outliers$Flybase<-FlyAnnotsAllopatricOutliers$symbol[match(AllopatricFST_Merged_Coords_outliers$Symbol, FlyAnnotsAllopatricOutliers$human_symbol)]




#####################################c
############################c




AllopatricFSTplot +
  geom_rug(data = Tcom_DE_gene_coords, aes(x = POS, colour=bias, sides='top',outside = F), inherit.aes = F, 
           sides = "top", length = unit(0.10, "npc"))+
  geom_rug(data = Toce_DE_gene_coords, aes(x = POS, colour=bias, sides='top', outside = T), inherit.aes = F, 
           sides = "top", length = unit(0.10, "npc"))+
  scale_colour_manual(values = c("Toceanicus" = "darkgreen", "Tcommodus" = "purple"))

Tcomsong_ASE<-Tcom_ase_genes_DE
Tbiased_Tcomsong_ASE$geneID<-gsub(".t1", "", Tbiased_Tcomsong_ASE$geneID)
Tocesong_ASE <- Toce_ase_genes_DE
Tocesong_ASE$geneID<-gsub(".t1", "", Tocesong_ASE$geneID)

intersect(gsub(".t1", "", Tcom_ase_genes_DE$geneID), AllopatricFST_Merged_Coords_outliers$geneID)
intersect(gsub(".t1", "", Toce_ase_genes_DE$geneID), AllopatricFST_Merged_Coords_outliers$geneID)
intersect(gsub(".t1", "", Mixed_ase_genes_DE$geneID), AllopatricFST_Merged_Coords_outliers$geneID)

intersect(gsub(".t1", "", Tcom_ase_genes_DE$geneID), SympatricFST_Merged_Coords_outliers$geneID)
intersect(gsub(".t1", "", Toce_ase_genes_DE$geneID), SympatricFST_Merged_Coords_outliers$geneID)
intersect(gsub(".t1", "", Mixed_ase_genes_DE$geneID), SympatricFST_Merged_Coords_outliers$geneID)



AllSongTreatments_ASE_genes_DE$geneID<-gsub(".t1", "", AllSongTreatments_ASE_genes_DE$geneID)

intersect(AllSongTreatments_ASE_genes_DE$geneID, Outliers_To_Perturb)
intersect(AllSongTreatments_ASE_genes_DE$geneID, AllopatricFST_Merged_Coords_outliers$geneID)
intersect(AllSongTreatments_ASE_genes_DE$geneID, SympatricFST_Merged_Coords_outliers$geneID)


############ sex chromosome versus autosome hypothesis.
Toce_DE_gene_coords<-Toce_DE_gene_coords %>%
  mutate(Sex_versus_Aut = case_when(chromosome == "1" ~ "X chromosome",
                           chromosome != "1" ~ "Autosomes"))
       

Tcom_DE_gene_coords<-Tcom_DE_gene_coords %>%
  mutate(Sex_versus_Aut = case_when(chromosome == "1" ~ "X chromosome",
                                    chromosome != "1" ~ "Autosomes")) 

Mixed_ase_genes_coords <- Mixed_ase_genes_coords %>%
  mutate(Sex_versus_Aut = case_when(chromosome == "1" ~ "X chromosome",
                                    chromosome != "1" ~ "Autosomes"))



library(tidyverse)

# Function to compare X chromosome with autosomes
compare_x_autosomes <- function(data) {
  # Check required columns
  if (!all(c("chromosome", "log2FoldChange", "geneID") %in% colnames(data))) {
    stop("Data must contain columns: Chromosome, Value, and GeneID")
  }
  
  # Calculate statistics for the X chromosome
  x_chromosome <- data %>%
    filter(chromosome == "1") %>%
    summarise(
      MeanValue_X = mean(log2FoldChange),
      GeneCount_X = n()
    )
  
  # Calculate statistics for autosomes
  autosomes <- data %>%
    filter(chromosome != "1") %>%
    group_by(chromosome) %>%
    summarise(
      MeanValue_PerAutosome = mean(log2FoldChange),
      GeneCount_PerAutosome = n()
    ) %>%
    summarise(
      MeanValue_Autosomes = mean(MeanValue_PerAutosome),
      GeneCount_Autosomes = sum(GeneCount_PerAutosome)
    )
  
  # Combine results
  results <- x_chromosome %>%
    bind_cols(autosomes)
  
  return(results)
}



# Call the function
compare_x_autosomes(Mixed_ase_genes_coords)
compare_x_autosomes(Tcom_DE_gene_coords)
compare_x_autosomes(Toce_DE_gene_coords)

Tcom_DE_gene_coords 


ggplot(Toce_DE_gene_coords, aes(x=Sex_versus_Aut, y=-log10(padj), fill=Sex_versus_Aut, colour=Sex_versus_Aut))+
  geom_violin(alpha = 0.5) +
  geom_quasirandom(alpha=0.2) +
  theme(legend.position = "none")+theme_half_open()+
  scale_colour_manual(values = c("X chromosome" = "red", "Autosomes" = "darkgrey"))+
  scale_fill_manual(values = c("X chromosome" = "red", "Autosomes" = "darkgrey"))+
  stat_summary(fun = "mean",
               geom = "crossbar", 
               width = 0.5,
               colour = "black")


ggplot(Tcom_DE_gene_coords, aes(x=Sex_versus_Aut, y=-log10(padj), fill=Sex_versus_Aut, colour=Sex_versus_Aut))+
  geom_violin(alpha = 0.5) +
  geom_quasirandom(alpha=0.2) +
  theme(legend.position = "none")+theme_half_open()+
  scale_colour_manual(values = c("X chromosome" = "red", "Autosomes" = "darkgrey"))+
  scale_fill_manual(values = c("X chromosome" = "red", "Autosomes" = "darkgrey"))+
  stat_summary(fun = "mean",
               geom = "crossbar", 
               width = 0.5,
               colour = "black")


ggplot(Mixed_ase_genes_coords, aes(x=Sex_versus_Aut, y=-log10(padj), fill=Sex_versus_Aut, colour=Sex_versus_Aut))+
  geom_boxplot(alpha=0.5, width=0.5, size=1)+
  geom_quasirandom(alpha=0.2) +
  theme(legend.position = "none")+theme_half_open()+
  scale_colour_manual(values = c("X chromosome" = "red", "Autosomes" = "darkgrey"))+
  scale_fill_manual(values = c("X chromosome" = "red", "Autosomes" = "darkgrey"))



######### Recombination rate inference.
# commodus
Recomb_commodus <- read_tsv('~/Desktop/CricketRADseq/CricketWGRS/AllopatricCommodus.PREDICT.txt')

Recomb_commodus$chrom<-gsub("Scaffold_", "", Recomb_commodus$chrom)
Recomb_commodus$chrom<-as.numeric(Recomb_commodus$chrom)

# oceanicus
Recomb_oceanicus <- read_tsv('~/Desktop/CricketRADseq/CricketWGRS/AllopatricOceanicus.PREDICT.txt')

Recomb_oceanicus$chrom<-gsub("b'", "", Recomb_oceanicus$chrom)
Recomb_oceanicus$chrom<-gsub("'", "", Recomb_oceanicus$chrom)
Recomb_oceanicus$chrom<-gsub("Scaffold_", "", Recomb_oceanicus$chrom)
Recomb_oceanicus$chrom<-as.numeric(Recomb_oceanicus$chrom)


# join datasets
join_coords_Recomb<- function(Coords, NucleotideDiversity) {
  # Rename columns in NucleotideDiversity for compatibility
  NucleotideDiversity <- NucleotideDiversity %>%
    rename(chromosome = chrom,
           start = start,
           end = end) %>%
    arrange(chromosome, start)
  
  # Convert Coords to GRanges
  gr_coords <- makeGRangesFromDataFrame(Coords,
                                        seqnames.field = "chromosome",
                                        start.field = "start",
                                        end.field = "end",
                                        keep.extra.columns = TRUE)
  
  # Convert NucleotideDiversity to GRanges
  gr_nuc_div <- makeGRangesFromDataFrame(NucleotideDiversity,
                                         seqnames.field = "chromosome",
                                         start.field = "start",
                                         end.field = "end",
                                         keep.extra.columns = TRUE)
  
  # Find overlaps and join
  overlaps <- findOverlaps(gr_coords, gr_nuc_div)
  joined_data <- cbind(as.data.frame(gr_coords[queryHits(overlaps)]),
                       as.data.frame(gr_nuc_div[subjectHits(overlaps)]))
  
  return(joined_data)
}

Recombination_Commodus_merged_df<-join_coords_Recomb(Merged_Coords, Recomb_commodus)
Recombination_Oceanicus_merged_df<-join_coords_Recomb(Merged_Coords, Recomb_oceanicus)

Recombination_Commodus_merged_df %>%
  summarise()

Recombination_Commodus_merged_df<-Recombination_Commodus_merged_df %>%
  select(geneID, recombRate, nSites, Condition, bias)

Recombination_Oceanicus_merged_df<-Recombination_Oceanicus_merged_df %>%
  select(geneID, recombRate, nSites, Condition, bias)


mean(Recomb_commodus$recombRate)
mean(Recombination_Commodus_merged_df$recombRate)

mean(Recomb_oceanicus$recombRate)
mean(Recombination_Oceanicus_merged_df$recombRate)


#one tailed difference - are female response genes under divergent selection (on average).
mean(SympatricFST$avg_wc_fst)
t.test(Recombination_Oceanicus_merged_df$recombRate, mu=0.0000000003202485)
t.test(Recombination_Commodus_merged_df$recombRate, mu=0.0000000004762601)

########

HistogramRecombCommodus<-ggplot(Recomb_commodus, aes(x=recombRate))+
  geom_density()+theme_pubr()+
  labs(x="Recombination rate (rho)
       T. commodus",
       y="count")+
  geom_vline(xintercept = 0.0000000004762601, colour='black', linetype='dashed')+
  geom_vline(xintercept = 4.685747e-10, colour='red', linetype='dashed')+
  xlim(0, 1.5e-9)


HistogramRecombOceanicus<-ggplot(Recomb_oceanicus, aes(x=recombRate))+
  geom_density()+theme_pubr()+
  labs(x="Recombination rate (rho)
       T. oceanicus",
       y="count")+
  geom_vline(xintercept = 0.0000000003202485, colour='black', linetype='dashed')+
  geom_vline(xintercept = 0.0000000003402697, colour='red', linetype='dashed')+
  xlim(0, 1.5e-9)

png("HistogramsRecombinationRates.png", units="in", width=4.5, height=6.0, res=300)
ggarrange(HistogramRecombCommodus, HistogramRecombOceanicus, nrow=2, ncol=1)
dev.off()

draw.pairwise.venn(length(SympatricFST_Merged_Coords_outliers$geneID),
                   length(Merged_Coords$geneID),
                   # Calculate the intersection of the two sets
                   length(intersect(SympatricFST_Merged_Coords_outliers$geneID, Merged_Coords$geneID) ),
                   category = c("Outliers", "T.commodus song"), scaled = F,
                   fill = c("grey", "orange"), alpha = rep(0.5, 2),
                   cat.pos = c(0, 0))



Tcom_DE_gene_coords %>%
  filter(geneID == "TCO.2T.01955")

AdjustedSympatricPlot<-SympatricFSTplot +
  geom_rug(data = Alltogether_ase_genes_coords, aes(x = POS), inherit.aes = F, 
           sides = "top", length = unit(0.10, "npc"))+
  
  
SympatricFST %>%
  filter(chromosome == "13") %>%
  mutate(POS=(window_pos_1+window_pos_2)/2) %>%
  ggplot(aes(x=POS/1000000, y=avg_wc_fst))+
  geom_jitter(size=2.5,alpha=0.7, aes(colour=outlier))+
  scale_colour_manual(values=outlier_colours)+
  geom_smooth(method='loess', alpha=0.6, span=0.1, se=F)+
  labs(y="Sympatric FST")+
  ylim(0,1)+
  facet_grid(cols = vars(as.numeric(chromosome)),
             space = "free_x",
             scales = "free_x",
             switch = "x") +
  labs(x = "Scaffold (MB)")+
  #geom_hline(yintercept = my_threshold, linetype='dashed', colour='red')+
  #scale_colour_viridis(option='D', discrete=T)+
  theme(axis.text=element_text(size=14), axis.title=element_text(size=13,face="bold"))+
  theme_classic()+
  theme(legend.position = 'none')+
  theme(axis.text.y=element_text(size=12))+
  theme(axis.ticks.x = element_blank(),
        axis.text.x = element_blank())+
  scale_y_continuous(breaks = seq(0, 1, by=0.5), limits=c(0,1))+
  theme(strip.text.x = element_text(size = 14))


# Key for interesting genes.

# Number of genes 
lollipop_allopatry<-AllopatricFST_Merged_Coords_outliers %>%
  group_by(seqnames) %>% 
  summarise(GeneCount = n()) %>%
  mutate(seqnames = as.integer(seqnames)) %>% 
  complete(seqnames = 1:14, fill = list(GeneCount = 0)) %>%
  ggplot(aes(x = factor(seqnames), y = GeneCount)) +
  geom_segment(aes(x = factor(seqnames), xend = factor(seqnames), 
                   y = 0, yend = GeneCount), 
               color = "steelblue", size = 1) +
  geom_point(color = "red", size = 7) +
  geom_text(aes(label = GeneCount), vjust = 0.4, size = 4, colour='white', ) +
  labs(title = "Allopatric FST outliers",
       x = "Chromosome",
       y = "Gene Count") +
  theme_pubr()+coord_flip()+
  ylim(0,50)


lollipop_sympatry<-SympatricFST_Merged_Coords_outliers %>%
  group_by(chromosome) %>% 
  summarise(GeneCount = n()) %>%
  mutate(chromosome = as.integer(chromosome)) %>% 
  complete(chromosome = 1:14, fill = list(GeneCount = 0)) %>%
  ggplot(aes(x = factor(chromosome), y = GeneCount)) +
  geom_segment(aes(x = factor(chromosome), xend = factor(chromosome), 
                   y = 0, yend = GeneCount), 
               color = "steelblue", size = 1) +
  geom_point(color = "red", size = 7) +
  geom_text(aes(label = GeneCount), vjust = 0.4, size = 4, colour='white', ) +
  labs(title = "Sympatric FST outliers",
       x = "Chromosome",
       y = "Gene Count") +
  theme_pubr()+coord_flip()+
  ylim(0,50)


png("Lollipop_Plot.png", units="in", width=6.5, height=5.0, res=300)
ggarrange(lollipop_allopatry, lollipop_sympatry, ncol=2, nrow=1)
dev.off()




# correlation between fst and gene count -- female preference genes are on more diverged chromosomes.

lollipop_allopatry_df<-AllopatricFST_Merged_Coords_outliers %>%
  group_by(seqnames) %>% 
  summarise(GeneCount = n()) %>%
  mutate(seqnames = as.integer(seqnames)) %>% 
  complete(seqnames = 1:14, fill = list(GeneCount = 0))

colnames(lollipop_allopatry_df) <- c("chromosome", "GeneCount")

lollipop_sympatry_df<-SympatricFST_Merged_Coords_outliers %>%
  group_by(chromosome) %>% 
  summarise(GeneCount = n()) %>%
  mutate(chromosome = as.integer(chromosome)) %>% 
  complete(chromosome = 1:14, fill = list(GeneCount = 0))

AllopatricFSTmean_df<-AllopatricFST %>%
  group_by(chromosome) %>%
  summarise(FST_mean=mean(avg_wc_fst))

SympatricFSTmean_df<-SympatricFST %>%
  group_by(chromosome) %>%
  summarise(FST_mean=mean(avg_wc_fst))

GeneFlow_mean_df<-GeneFlowDf %>%
  group_by(chromosome) %>%
  summarise(F_D_mean=mean(f_d))

AllopatricFSTmean_df<-AllopatricFSTmean_df %>%
  left_join(lollipop_allopatry_df)

SympatricFSTmean_df<-SympatricFSTmean_df %>%
  left_join(lollipop_sympatry_df)



ggplot(AllopatricFSTmean_df, aes(x=GeneCount, y=FST_mean))+
  geom_point()

ggplot(SympatricFSTmean_df, aes(x=GeneCount, y=FST_mean))+
  geom_point()

AllopatricFSTmean_corr<-ggscatter(AllopatricFSTmean_df, x = "GeneCount", y = "FST_mean",
          color = "black", shape = 21, size = 3, # Points color, shape and size
          add = "reg.line",  # Add regressin line
          add.params = list(color = "blue", fill = "lightgray"), # Customize reg. line
          conf.int = TRUE, # Add confidence interval
          cor.coef = TRUE, # Add correlation coefficient. see ?stat_cor
          ylab = "FST (Allopatric)",
          cor.coeff.args = list(method = "spearman", label.x = 10,label.y=0.2, label.sep = "\n")
)


SympatricFSTmean_corr<-ggscatter(SympatricFSTmean_df, x = "GeneCount", y = "FST_mean",
          color = "black", shape = 21, size = 3, # Points color, shape and size
          add = "reg.line",  # Add regressin line
          add.params = list(color = "blue", fill = "lightgray"), # Customize reg. line
          conf.int = TRUE, # Add confidence interval
          cor.coef = TRUE, # Add correlation coefficient. see ?stat_cor
          ylab = "FST (Sympatric)",
          cor.coeff.args = list(method = "spearman", label.x = 4,label.y=0.2, label.sep = "\n")
)

FSTmean_df<-cbind(AllopatricFSTmean_df, SympatricFSTmean_df)



FSTmean_df <- FSTmean_df %>%
  select(chromosome, FST_mean, FST_mean.1, GeneCount, GeneCount.1)
  rowwise() %>%
  mutate(Gc_value = mean(GeneCount,GeneCount.1)) %>%
  mutate(fst_value = mean(FST_mean,FST_mean.1))
  
mean(FSTmean_df$FST_mean,FSTmean_df$FST_mean.1)
  


png("Correlations_FST_GeneCount.png", units="in", width=6.5, height=4.0, res=300)
ggarrange(AllopatricFSTmean_corr, SympatricFSTmean_corr, nrow=2, ncol=1)
dev.off()



