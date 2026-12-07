#### Load libraries ####

library(tidyverse)
library(edgeR)
library(RColorBrewer)
library(pheatmap)
library(janitor)

#### load annotations ####

gff_dat <- read.table("./metagenome/FICUS1_2019spring_cleaned.gff",
                      comment.char = "#",
                      quote = "",
                      sep = "\t",
                      header = FALSE)  

gff_dat <- gff_dat %>%
  mutate(mag = str_remove(V1, "_[0-9]+$"))

mag_ids <- gff_dat$mag %>% unique()

mags_annotation <- list()

for (i in 1:length(mag_ids)) {
  
  tmp_mag <- gff_dat %>%
    filter(V3 == "CDS" & mag == mag_ids[i])

  mags_annotation[[i]] <- data.frame(contig = tmp_mag$V1,
                                   start = tmp_mag$V4,
                                   end = tmp_mag$V5,
                                   strand = tmp_mag$V7,
                                   type = tmp_mag$V3,
                                   locus_tag = strsplit(tmp_mag$V9, split = ";") %>% 
                                     sapply(., function(x) x[grep("^ID=", x)]) %>%
                                     gsub("ID=", "", .),
                                   name = strsplit(tmp_mag$V9, split = ";") %>% 
                                     sapply(., function(x) x[grep("^Name=", x)]) %>%
                                     gsub("Name=", "", .),
                                   product = strsplit(tmp_mag$V9, split = ";") %>% 
                                     sapply(., function(x) x[grep("^product=", x)]) %>%
                                     gsub("Name=", "", .),
                                   ec_number = strsplit(tmp_mag$V9, split = ";") %>% 
                                     sapply(., function(x) x[grep("^eC_number=", x)]) %>%
                                     gsub("eC_number=", "", .),
                                   stringsAsFactors = FALSE)

  mags_annotation[[i]][mags_annotation[[i]] == "character(0)"] <- NA

  rownames(mags_annotation[[i]]) <- mags_annotation[[i]]$locus_tag

}

sapply(mags_annotation, nrow)

names(mags_annotation) <- mag_ids

#### first load the newly annotated MAG .gff files to get the new id ####

#### load annotations ####

gff_files <- list.files("../new_mags/",
                        full.names = TRUE,
                        recursive = TRUE) %>%
  grep("gff$", ., value = TRUE)

gff_files <- gff_files[-9]

genome_names <- tibble(file = gff_files) %>%
  mutate(
    name = file %>%
      str_remove("\\.gff$") %>%                 # remove file ending
      str_remove("^\\.\\./new_mags/") %>%       # remove path
      str_remove(".*;g_"))


gff_dat_new <- list()

for (i in 1:length(gff_files)) {
  
  gff_dat_new[[i]] <- read.table(gff_files[i],
                             comment.char = "#",
                             quote = "",
                             sep = "\t",
                             header = FALSE)
  
}

mags_annotation_new <- list()

for (i in 1:length(gff_files)) {
  
  mags_annotation_new[[i]] <- data.frame(contig = gff_dat_new[[i]]$V1,
                                     start = gff_dat_new[[i]]$V4,
                                     end = gff_dat_new[[i]]$V5,
                                     strand = gff_dat_new[[i]]$V7,
                                     type = gff_dat_new[[i]]$V3,
                                     id = strsplit(gff_dat_new[[i]]$V9, split = ";") %>% 
                                       sapply(., function(x) x[grep("^ID=", x)]) %>%
                                       gsub("ID=", "", .),
                                     name = strsplit(gff_dat_new[[i]]$V9, split = ";") %>% 
                                       sapply(., function(x) x[grep("^Name=", x)]) %>%
                                       gsub("Name=", "", .),
                                     stringsAsFactors = FALSE)
  
  mags_annotation_new[[i]][mags_annotation_new[[i]] == "character(0)"] <- NA
  
  mags_annotation_new[[i]] <-  mags_annotation_new[[i]] %>% filter(type == "CDS")
  
  mags_annotation_new[[i]]$mag <- mags_annotation_new[[i]]$contig %>% str_remove("_.*$")
  
  rownames(mags_annotation_new[[i]]) <- mags_annotation_new[[i]]$id
  
}

names(mags_annotation_new) <- sapply(mags_annotation_new, function(x) unique(x$mag))

sapply(mags_annotation_new, nrow)
sapply(mags_annotation, nrow)

#### load countfiles ####

# get file names (we select only the second run, because of the weak coverage of the first)
countfiles <- list.files("./processed_filtered/", full.names = TRUE, recursive = TRUE) %>%
  grep("counts.txt$", ., value = TRUE)

# load first file to get the annotation
gene_annot <-  read.table(countfiles[1], header = T, sep = "\t", stringsAsFactors = F, comment.char = "#")[,-7]
rownames(gene_annot) <- gene_annot$Geneid

# create matrix
count_mat <- matrix(NA, nrow = nrow(gene_annot), ncol = length(countfiles))
rownames(count_mat) <- rownames(gene_annot)

colnames(count_mat) <- countfiles %>% 
  gsub("(./processed_filtered/FICUS1_2019spring/half-FICUS2_MetaT_)(.*)(metaT_FD_counts.txt)", "\\2", .)

# load count data
for (i in 1:length(countfiles)) {
  count_mat[,i] <- read.table(countfiles[i], header = TRUE, sep = "\t")[,7]
}

count_mat <- count_mat %>% round()

plotMDS(count_mat)
colnames(count_mat)

count_mat <- count_mat[,c(1,3,5,2,4,6)]

# separate count data by mag

count_list <- list()

for(i in 1:length(mags_annotation)) {
  
  count_list[[i]] <- count_mat[rownames(mags_annotation[[i]]),]
  
}
  
names(count_list) <- names(mags_annotation)  
  
count_statistics <- list(counts = sapply(count_list, colSums) %>% t(),
                         percentage = (sapply(count_list, colSums)/bowtie2_summary$input_reads*100) %>% t())

colnames(count_statistics$counts) <- paste0(colnames(count_statistics$counts), "_counts")

colnames(count_statistics$percentage) <- paste0(colnames(count_statistics$percentage), "_perc")
count_statistics <- bind_cols(as.data.frame(count_statistics$counts), as.data.frame(count_statistics$percentage))

df <- count_statistics$counts %>%
  as.data.frame() %>%
  rownames_to_column("mag") %>%
  pivot_longer(
    cols = -mag,
    names_to = "sample",
    values_to = "count"
  ) %>%
  left_join(
    count_statistics$percentage %>%
      as.data.frame() %>%
      rownames_to_column("mag") %>%
      pivot_longer(
        cols = -mag,
        names_to = "sample",
        values_to = "percentage"
      ),
    by = c("mag", "sample")
  )

write.table(count_statistics, file = "all_data_count_statistics.txt", sep = "\t")

#rm(gene_annot, tmp_count, gff_dat,i,j, gff_files,countfiles)
