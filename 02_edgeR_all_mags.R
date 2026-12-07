#### Load required libraries ####
library(tidyverse)
library(edgeR)
library(RColorBrewer)
library(pheatmap)
library(janitor)

#### species association table ####

species_list <- read_tsv("species_list_full.txt")

species_list <- species_list %>%
  mutate(mag = str_extract(`MAG ID`, "MAG[0-9]{2}"))


#### For the general MDS plot combine all mags ####

mags_combined_annotation <- mags_annotation %>% bind_rows( .id = "mag")

nrow(mags_combined_annotation)
nrow(count_mat)

count_mat_combined <- count_mat[rownames(mags_combined_annotation),]

nrow(count_mat_combined)

#### read distribution ####

log10(count_mat_combined+1) %>% hist(., ylim = c(0,10000))


# create edgeR object

dge_obj_all <- DGEList(counts = count_mat_combined,
                             group = c(rep("dial", 3), rep("dust", 3)),
                             genes = mags_combined_annotation)

keep <- filterByExpr(dge_obj_all,
                     min.count = 2, 
                     min.total.count = 15)

dge_obj_all_filt <-dge_obj_all[keep, , keep.lib.sizes=FALSE]

log10(dge_obj_all_filt$counts+1) %>% hist()

pdf("MDS_top3000_full.pdf", width = 5, height = 5)
plotMDS(dge_obj_all_filt, pch = 19, cex = 2, top = 3000, col = c(rep("steelblue", 3), rep("brown", 3)), main = "all")
dev.off()

plotMDS(dge_obj_all_filt, top = 500)

#### create edgeR Object ####
# take care of meaningful group names
# all factors that can be compared should be included (e.g. oxygen, light)
# names should never start with a number or special character

# Take care that genes are the same, annotation filtered by CDS

dge_obj_list <- list()

for(i in 1:length(count_list)) {
  
  dge_obj_list[[i]] <- DGEList(counts = count_list[[i]][rownames(mags_annotation[[i]]),],
                               group = c(rep("dial", 3), rep("dust", 3)),
                               genes = mags_annotation[[i]])
  # dge_obj_list[[i]]$samples$lib.size <- colSums(count_list[[i]][rownames(mags_annotation[[i]]),]
  
}
  
names(dge_obj_list) <- names(mags_annotation)


plotMDS(dge_obj_list[["MAG10"]])

# remove all genes with zero reads for the statistics

dge_obj_filt <- list()

for(i in 1:length(dge_obj_list)) {
  
  keep <- filterByExpr(dge_obj_list[[i]],
                       min.count = 2, 
                       min.total.count = 8, large.n = 10, min.prop = 0.7)
  
  dge_obj_filt[[i]] <- dge_obj_list[[i]][keep, , keep.lib.sizes=FALSE]
  
}

rm(keep)

names(dge_obj_filt) <- names(mags_annotation)

sapply(dge_obj_filt, nrow) > 500

# MAG02 + 13 are missing from the species

names(dge_obj_filt) %in% species_list$mag

dge_obj_filt <- dge_obj_filt[-c(2,13)]

# add read counts to species table

species_list <- species_list %>% arrange(mag)
species_list$mag
names(dge_obj_filt)

species_list <- species_list %>%
  mutate(detected_genes = sapply(dge_obj_filt, function(x) nrow(x$counts)))

species_list <- bind_cols(species_list, sapply(dge_obj_filt, function(x) colSums(x$counts)) %>% t())

#### Select only MAGS of interest ####

selspecs <- species_list %>% 
  filter(mag %in% c("MAG10", "MAG52") | Family == "Rhodobacteraceae")
dge_obj_filt <- dge_obj_filt[selspecs$mag]

# normalize the data

for(i in 1:length(dge_obj_filt)) {
  
  dge_obj_filt[[i]] <- calcNormFactors(dge_obj_filt[[i]])
  
}

# create table of cpm values 

cpm_list <- list()

for(i in 1:length(dge_obj_filt)) {
  
  cpm_list[[i]] <- cpm(dge_obj_filt[[i]], 
                       normalized.lib.sizes = TRUE,
                       log = TRUE)
  
}

names(cpm_list) <- names(dge_obj_filt)

# design is the same for all mags

design <- list()

for(i in 1:8) {
  design[[i]] <- model.matrix(~0+group, data = dge_obj_filt[[i]]$samples)
  colnames(design[[i]]) <- gsub("group", "", colnames(design[[i]]))
}

# estimate dispersion.

for(i in 1:length(dge_obj_filt)) {
  dge_obj_filt[[i]] <- estimateDisp(dge_obj_filt[[i]], design = design[[i]], robust = TRUE)
}

for(i in 1:length(dge_obj_filt)) {
  pdf(paste0(selspecs$Designation[i],".pdf"), width = 5, height = 5)
  plotMDS(dge_obj_filt[[i]],
          pch = 20,
          cex = 2.5,
          col = c(rep("brown", 3), rep("steelblue", 3)),
          main = selspecs$Designation[i])
  dev.off()
}

plotMDS(dge_obj_filt[["MAG52"]])

#### compare timepoints dialysis vs dust ####
lfc_comparisons <- makeContrasts(
  dust-dial,
  levels=design[[1]])

#### calculate lfc ####

# fit model 

dge_fit <- list()

for(i in 1:length(dge_obj_filt)) {
  
  dge_fit[[i]] <- glmFit(dge_obj_filt[[i]], design[[i]])
  
}

names(dge_fit) <- selspecs$mag

dge_fit[4]

# write results

results <- list()

for(i in 1:length(dge_fit)) {
  
  lfc_matA <- matrix(NA, nrow(dge_fit[[i]]$genes), ncol(lfc_comparisons))
  fdr_matA <- matrix(NA, nrow(dge_fit[[i]]$genes), ncol(lfc_comparisons))
  
  colnames(lfc_matA) <- paste("lfc", colnames(lfc_comparisons), sep = "_")
  colnames(fdr_matA) <- paste("fdr", colnames(lfc_comparisons), sep = "_")
  
  for(j in 1:ncol(lfc_comparisons)) {
    treat_intermediate <- glmTreat(dge_fit[[i]], contrast = lfc_comparisons[,j], lfc = log2(1.1))
    lfc_matA[,j] <- treat_intermediate$table$logFC
    fdr_matA[,j] <- p.adjust(treat_intermediate$table$PValue, method = "BH")
  }
  
  results[[i]] <- cbind(dge_fit[[i]]$genes,
                        log_cpm = dge_fit[[i]]$AveLogCPM,
                        lfc_matA, fdr_matA)
  
}

result_tables <- list()

for(i in 1:length(dge_obj_filt)) {
  result_tables[[i]] <- bind_cols(dge_obj_filt[[i]]$genes, as.data.frame(dge_obj_filt[[i]]$counts))
  result_tables[[i]] <- left_join(result_tables[[i]], results[[i]])
}

names(result_tables) <- names(dge_obj_filt)

for(i in 1:length(result_tables)) {
  
  write.table(result_tables[[i]], file = paste0(names(result_tables)[i], "_result.txt"),
              sep = "\t", row.names = FALSE)
  
}

result_tables[["MAG10"]] %>% head()
mags_annotation_new[["MAG10"]] %>% head()
