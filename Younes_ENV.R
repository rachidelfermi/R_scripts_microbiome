library(ggplot2)
library(tidyverse)
library(hrbrthemes)
library(microViz)
library(metacoder)
library(reshape2)
library(tidyr)
library(phyloseq)
library(writexl)
library(microbiome)
library(knitr)
library(picante)
library(gcookbook)
library(ggClusterNet)
library(EasyStat)
library(fs)
library(ggthemes)
library(RColorBrewer)#调色板调用包
library(magrittr)
library(MicrobiotaProcess)
library(ggsignif)
library(ggtree)
library(ggtreeExtra)
library(ggstar)
library(MicrobiotaProcess)
library(ggnewscale)
library(grid)
rm(list=ls())

mytheme1 = ggplot2::theme_bw() + ggplot2::theme(
  panel.background=  ggplot2::element_blank(),
  panel.grid=  ggplot2::element_blank(),
  legend.position="right",
  legend.title =  ggplot2::element_blank(),
  legend.background= ggplot2::element_blank(),
  legend.key= ggplot2::element_blank(),
  plot.title =  ggplot2::element_text(vjust = -8.5,hjust = 0.1),
  axis.title.y =  ggplot2::element_text(colour = "black"),
  axis.title.x = ggplot2::element_text(),
  axis.text =  ggplot2::element_text(),
  axis.text.x =  ggplot2::element_text(),
  axis.text.y =  ggplot2::element_text(),
  legend.text =  ggplot2::element_text()
)


mytheme2 = ggplot2::theme_bw() + ggplot2::theme(
  panel.background=  ggplot2::element_blank(),
  panel.grid=  ggplot2::element_blank(),
  legend.position="right",
  
  legend.title =  ggplot2::element_blank(),
  legend.background=  ggplot2::element_blank(),
  legend.key= ggplot2::element_blank(),
  plot.title =  ggplot2::element_text(vjust = -8.5,hjust = 0.1),
  axis.title.y =  ggplot2::element_text(),
  axis.title.x = ggplot2::element_text(),
  axis.text =  ggplot2::element_text(),
  axis.text.x =  ggplot2::element_text(angle = 90),
  axis.text.y =  ggplot2::element_text(),
  legend.text =  ggplot2::element_text()
)

colset1 <- RColorBrewer::brewer.pal(9,"Set1")
colset2 <- RColorBrewer::brewer.pal(12,"Paired")
colset3 <- c(RColorBrewer::brewer.pal(11,"Set1"),RColorBrewer::brewer.pal(9,"Pastel1"))
colset4 = colset3

path<-"/home/bio/Genomics/dada2_github/Younes" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files(path)
getwd()



asv_data <- read.csv("counttable_515F.csv",sep = "\t", check.names = FALSE)
taxa_data <- read.csv("taxonomy_515F.csv",sep = "\t", check.names = FALSE)
#metadata <-read.delim("metadata.csv")
metadata <-read.csv("metadata.csv",sep = "\t" , check.names = FALSE)
env <-read.csv("env_metadata.csv",sep = "\t" , check.names = FALSE)
data_clean <- env %>%
  dplyr::select(-ASV_ID) %>%
  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
  dplyr::mutate(across(where(is.character), as.numeric))

#metadata$dummy_column <- 1
asv_data <- asv_data %>%tibble::column_to_rownames("otu") 

taxa_data <- taxa_data %>% tibble::column_to_rownames("otu")

metadata <- metadata %>% tibble::column_to_rownames("Days") 

asv_data <- as.matrix(asv_data)
taxa_data <- as.matrix(taxa_data)
# Remove ASVs with NA in the phylum level
non_na_asvs <- !is.na(taxa_data[, "Phylum"])

asv_data_filtered <- asv_data[non_na_asvs, ]
taxa_data_filtered <- taxa_data[non_na_asvs, ]

# Create the phyloseq object
OTU <- otu_table(asv_data_filtered, taxa_are_rows = TRUE)
TAX <- phyloseq::tax_table(taxa_data_filtered)
SAMPLES <- sample_data(metadata)
physeq_obj <- phyloseq(OTU, TAX, SAMPLES)
# Remove samples with zero ASV counts
ps <- prune_samples(sample_sums(physeq_obj) > 0, physeq_obj)

envRDA = env

row.names(envRDA) = env$Days
envRDA$Days = NULL
head(envRDA)
env$Sample_ID <- env$ASV_ID
res1path <- "result_and_plot/Micro_and_other_index_16s/"
dir.create(res1path, recursive = TRUE)
res1path
envRDA <-  envRDA %>% 
  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
  dplyr::mutate(across(where(is.character), as.numeric))

envpath = paste(res1path,"/env_difference_plot/",sep = "")
dir.create(envpath)

map = phyloseq::sample_data(ps)
map$Days <- env$Days
data = map %>% as.tibble()%>% 
  dplyr::select(Days,Group) %>%
  dplyr::inner_join(env) %>%
  as.data.frame() %>%
  dplyr::rename(group = Group)

head(data)
#data_clean <- data %>%
#  dplyr::select(-Sample_ID,-group,-ASV_ID) %>%
#  dplyr::mutate(across(where(is.character), ~ gsub(",", ".", .))) %>%
#  dplyr::mutate(across(where(is.character), as.numeric))

#data_clean <- data %>%
#  dplyr::select(Sample_ID, group) %>%
#  bind_cols(data_clean)

data$group = c("1D" ,"1D" ,"12D", "60D")
result = EasyStat::MuiaovMcomper2(data = data,num = c(3:ncol(data)))

FileName <- paste(envpath,"/env_different_label.csv", sep = "")
write.csv(result,FileName,sep = "")
FileName <- paste(envpath,"/env_group_index.csv", sep = "")
write.csv(data,FileName,sep = "")

result1 = EasyStat::FacetMuiPlotresultBox(data = data_clean,
                                          num = c(3:6),
                                          result = result,
                                          sig_show ="abc",ncol = 5 )
p1_1 = result1[[1]] + 
  mytheme1 +
  ggplot2::guides(fill = guide_legend(title = NULL)) +
  ggplot2::scale_fill_manual(values = colset1)
p1_1

#######################################

p1_1 = result1[[2]] %>% ggplot(aes(x=group , y=dd )) + 
  geom_violin(alpha=1, aes(fill=group)) +
  geom_jitter( aes(color = group),position=position_jitter(0.17), size=3, alpha=0.5)+
  labs(x="", y="")+
  facet_wrap(.~name,scales="free_y",ncol  = 3) +
  # theme_classic()+
  geom_text(aes(x=group , y=y ,label=stat)) +
  # ggplot2::scale_x_discrete(limits = axis_order) + 
  mytheme1 +
  guides(color=guide_legend(title = NULL),
         shape=guide_legend(title = NULL),
         fill = guide_legend(title = NULL)
  ) +
  ggplot2::scale_fill_manual(values = colset1)
p1_1

###################################
res = EasyStat::FacetMuiPlotresultBar(data = data_clean,num = c(3:ncol(data_clean)),result = result,sig_show ="abc",ncol = 5)
p1_2 = res[[1]]+ 
  # scale_x_discrete(limits = axis_order) +
  
  guides(color = FALSE) +
  mytheme1+ 
  guides(fill = guide_legend(title = NULL))+
  scale_fill_manual(values = colset1)
p1_2
#####################################
res = EasyStat::FacetMuiPlotReBoxBar(data = data_clean,num = c(3:ncol(data_clean)),result = result,sig_show ="abc",ncol = 5)
p1_3 = res[[1]]+ 
  # scale_x_discrete(limits = axis_order) + 
  mytheme1 + 
  guides(fill = guide_legend(title = NULL))+
  scale_fill_manual(values = colset1)
p1_3
#########################################################"saving"
gnum = phyloseq::sample_data(ps)$year %>% unique() %>% length()
FileName <- paste(envpath,"env_Facet_box", ".pdf", sep = "")
ggsave(FileName, p1_1, width = ((1 + gnum) * 3), height =4*gnum,limitsize = FALSE)

FileName <- paste(envpath,"env_Facet_bar", ".pdf", sep = "")
ggsave(FileName, p1_2, width = ((1 + gnum) * 3), height = 4*gnum,limitsize = FALSE)

FileName <- paste(envpath,"env_Facet_boxbar", ".pdf", sep = "")
ggsave(FileName, p1_3, width = ((1 + gnum) * 3), height = 4*gnum,limitsize = FALSE)

FileName <- paste(envpath,"env_Facet_box", ".jpg", sep = "")
ggsave(FileName, p1_1, width = ((1 + gnum) * 3), height =4*gnum,limitsize = FALSE)

FileName <- paste(envpath,"env_Facet_bar", ".jpg", sep = "")
ggsave(FileName, p1_2, width = ((1 + gnum) * 3), height = 4*gnum,limitsize = FALSE)

FileName <- paste(envpath,"env_Facet_boxbar", ".jpg", sep = "")
ggsave(FileName, p1_3, width = ((1 + gnum) * 3), height = 4*gnum,limitsize = FALSE)

####################################################environmental factors-correlation analysis

library(igraph)
library(network)
library(sna)

corpath = paste(res1path,"/env_self_cor/",sep = "")
dir.create(corpath)

ps_env = phyloseq::phyloseq(phyloseq::otu_table(as.matrix(envRDA),taxa_are_rows = F),
                            phyloseq::sample_data(ps))


# Convert OTU table to numeric if necessary
otu_table_numeric <- as.data.frame(lapply(otu_table_data, function(x) as.numeric(as.character(x))))

# Ensure that the OTU table in the phyloseq object is updated
otu_table(ps.rn) <- otu_table(otu_table_numeric, taxa_are_rows = TRUE)

result = ggClusterNet::corMicro (ps = ps_env,
                                 N = 0,
                                 r.threshold=0.9,
                                 p.threshold=0.05 )

cor = result[[1]]
dim(cor)
#> [1] 34 34
ps_net = result[[3]]
otu_table = as.data.frame(t(ggClusterNet::vegan_otu(ps_net)))
# tax_table = as.data.frame(ggClusterNet::vegan_tax(ps_net))

netClu  = data.frame(ID = row.names(cor),group = "one")
head(netClu)
########################

netClu$group = "one"
set.seed(12)
result2 = ggClusterNet::PolygonClusterG(cor = cor,node = netClu )
node = result2[[1]]

edge = ggClusterNet::edgeBuild(cor = cor,node =  node)
colnames(edge)[8] = "cor"


p1 <- ggplot() + geom_segment(aes(x = X1, y = Y1, xend = X2, yend = Y2,color = cor ),
                              data = edge, size = 0.5,alpha = 0.6) +
  geom_point(aes(X1, X2),pch = 21, data = node, size = 3,fill = "#9ACD32") +
  ggrepel::geom_text_repel(aes(X1, X2,label = elements),pch = 21,data = node) +
  # geom_text(aes(X1, X2,label = elements),pch = 21, data = nodes) +
  scale_colour_manual(values = c("#377EB8","#E41A1C")) +
  scale_size(range = c(4, 14)) +
  scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
  theme(panel.background = element_blank()) +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
  theme(legend.background = element_rect(colour = NA)) +
  theme(panel.background = element_rect(fill = "white",  colour = NA)) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())
p1
###########################save


FileName <- paste(corpath,"env_self_cor", ".pdf", sep = "")
ggsave(FileName, p1, width = 10, height =9,limitsize = FALSE)

FileName <- paste(corpath,"env_self_cor", ".png", sep = "")
ggsave(FileName, p1, width = 10, height = 9,limitsize = FALSE)
##########################################Microbial and environmental factors - co-ordination_RDA/CCA

RDApath = paste(res1path,"RDA_CCA/",sep = "")
dir.create(RDApath)

source("function/rda-cca.R")

ps.rn = physeq_obj %>% filter_OTU_ps(500)
sample_data(ps.rn)

sample_data_df <- as(sample_data(ps.rn), "data.frame")


sample_data_df <- sample_data_df %>%
  dplyr::select(year,Sample_ID) %>% 
  dplyr::rename(Group = year, ID = Sample_ID, everything())

sample_data(ps.rn) <- sample_data(sample_data_df)
# Remove rows or columns with missing values
otu_clean <- otu_table(ps.rn) %>% as.data.frame() %>% na.omit()
# Ensure no negative values
otu_clean <- otu_clean %>% mutate(across(everything(), ~ ifelse(. < 0, 0, .)))
# Remove rows with NA values
envRDA_clean <- envRDAn %>% na.omit()
# Ensure no negative values
envRDA_clean <- envRDA_clean %>% mutate(across(everything(), ~ ifelse(. < 0, 0, .)))

result = RDA_CCA(ps = ps.rn,
                 env = envRDA_clean,
                 path = RDApath,
                 chose.env = FALSE )

sample_data(ps.r)
sum(is.na(envRDAn))
otu_table(ps.rn) %>% as.data.frame() %>% is.na() %>% sum()
sum(envRDAn < 0)  

otu_table(ps.rn) %>% as.data.frame() %>% function(x) sum(x < 0, na.rm = TRUE)

tab <-microbiome::alpha(ps, index = "all")
kable(head(tab))



sample_data(ps)
############################################################  ############################################################  ############################################################  
############################################################  environnment stat analysis #########################################################
############################################################  ############################################################  ############################################################  
# Calculate Bray-Curtis distances
beta_div <- distance(ps, method = "bray")
sum(is.na(beta_div))

# Calculate Bray-Curtis distances
beta_div <- distance(ps, method = "bray")

# Run PERMANOVA with marginal effects (to get p-values for each factor)
adonis_results_marginal <- adonis2(beta_div ~ Humidity + Argile + Limon + Sable + pH + EC + CaCO3.Total + CaCO3.Actif + MO + P2O5 + K2O + MgO + CaO + Nt + Cu + Fe + Mn + Zn + CEC, 
                                   data = as(sample_data(ps), "data.frame"), by = "margin")

# Extract p-values and R² values from the marginal results
p_values_marginal <- adonis_results_marginal$`Pr(>F)`
r2_values_marginal <- adonis_results_marginal$R2

# Calculate Chi-square percentage (R² in percentage form)
chi_square_percent <- r2_values_marginal * 100

# Define significance levels based on p-values
significance <- ifelse(p_values_marginal < 0.001, "***",
                       ifelse(p_values_marginal < 0.01, "**",
                              ifelse(p_values_marginal < 0.05, "*",
                                     ifelse(p_values_marginal < 0.1, ".", " "))))

# Extract factor names (they are already stored as rownames in adonis2 object)
factors_marginal <- rownames(adonis_results_marginal)

# Create a summary table
results_table_marginal <- data.frame(
  Factor = factors_marginal,
  p_value = p_values_marginal,
  R2 = r2_values_marginal,
  Chi_Square_Percent = chi_square_percent,
  Significance = significance
)

# Display the summary table
print(results_table_marginal)


# Save the results table as a CSV file
write.csv(results_table_marginal, file = "RDA_CCA_results_table.csv", row.names = FALSE)
#############################################################################################################################


# Load required libraries
library(phyloseq)
library(randomForest)
# Aggregate the taxa at the Phylum level
ps_phylum <- tax_glom(ps, taxrank = "Phylum")

# Check for missing Phylum assignments
sum(is.na(phyloseq::tax_table(ps)[, "Phylum"]))
rank.names(ps)
# Check the aggregated taxa
taxa_names(ps_clr_gen)

phyloseq::tax_table(ps)
# Step 1: Reduce dimensionality by filtering low-abundance ASVs
ps_filtered <- prune_taxa(taxa_sums(ps) > 10, ps)

# Extract the filtered ASV table (OTU table)
otu_data <- as(otu_table(ps_filtered), "matrix")

# Extract taxonomic information
taxonomy_data <- as(tax_table(ps_filtered), "matrix")

# Extract sample data (metadata)
sample_data_df <- as(sample_data(ps_filtered), "data.frame")

# Ensure ASVs are in columns and samples are in rows
if (taxa_are_rows(ps_filtered)) {
  otu_data <- t(otu_data)
}

# Normalize the ASV abundances to relative abundances
otu_data_rel_abund <- sweep(otu_data, 1, rowSums(otu_data), FUN = "/")

# Combine ASV table with metadata
rf_data <- cbind(sample_data_df, otu_data_rel_abund)

# Step 2: Train Random Forest Model
rf_model <- randomForest(Group ~ ., data = rf_data, importance = TRUE, ntree = 500)

# Step 3: Extract ASV Importance (Gini index)
importance_values <- importance(rf_model)

# Extract importance scores for ASVs only (MeanDecreaseGini)
asv_importance <- importance_values[, "MeanDecreaseGini"]

# Step 4: Select the Top 20 ASVs Based on Importance
top_asvs <- sort(asv_importance, decreasing = TRUE)[1:20]

# Get ASV IDs
top_asv_ids <- names(top_asvs)

# Step 5: Extract Taxonomic Information for the Top 20 ASVs
taxonomy_info <- taxonomy_data[top_asv_ids, c("Order", "Family", "Genus")]

# Step 6: Calculate the Mean Relative Abundance for Each Top ASV
mean_rel_abund <- colMeans(otu_data_rel_abund[, top_asv_ids])

# Step 7: Combine All Data into One Table
top_asvs_table <- data.frame(
  ASV_ID = top_asv_ids,
  Order = taxonomy_info[, "Order"],
  Family = taxonomy_info[, "Family"],
  Genus = taxonomy_info[, "Genus"],
  Mean_Relative_Abundance = mean_rel_abund,
  Gini_Index = top_asvs
)

# Step 8: Save the Table as a CSV File
write.csv(top_asvs_table, file = "Top_20_ASVs_RandomForest_with_Taxonomy.csv", row.names = FALSE)

# Display the top ASVs table
print(top_asvs_table)

##########################################################################################
##########################################################################################
############################# network analysis ###########################################


netpath = paste(path,"/network2/",sep = "")
dir.create(netpath)

library(igraph)
library(sna)
library(phyloseq)
library(ggClusterNet)

result = ggClusterNet::network.2(ps = ps, 
                                 N = 500,
                                 big = TRUE,
                                 maxnode = 5,
                                 select_layout = TRUE,
                                 layout_net = "model_maptree2",
                                 r.threshold=0.6,
                                 p.threshold=0.05,
                                 label = FALSE,
                                 path = netpath,
                                 zipi = F,
                                 ncol = gnum,
                                 nrow = 1,
                                 # method = "sparcc",
                                 fill = "Phylum"
)
#> [1] "Group1"
#> [1] "cor matrix culculating over"
#> [1] "Group2"
#> [1] "cor matrix culculating over"
#> [1] "Group3"
#> [1] "cor matrix culculating over"

# 全部样本的网络比对
p4_1 = result[[1]] + mytheme1
# 全部样本网络参数比对
data = result[[2]]
plotname1 = paste(netpath,"/network_all.pdf",sep = "")
ggsave(plotname1, p4_1,width = 6*gnum,height = 6,limitsize = FALSE)
# plotname1 = paste(netpath,"/network_all.jpg",sep = "")
# ggsave(plotname1, p4_1,width = 16*gnum,height = 16)
tablename <- paste(netpath,"/co-occurrence_Grobel_net",".csv",sep = "")
write.csv(data,tablename)
# 全部样本的网络比对
p4_2 = result[[3]] + 
  scale_fill_brewer(palette = "Paired") +
  mytheme1
plotname1 = paste(netpath,"/network_all_cover.pdf",sep = "")
ggsave(plotname1, p4_2,width = 10*gnum,height = 10,limitsize = FALSE)



























































































