#DEPM homework stuff


library(DESeq2)
library(data.table)
library(ggplot2)
library(pheatmap)

#-------inpout 

#RNAseq read
setwd("C:/Users/admin/Downloads/LUAD data")
RNAseq = fread("LUAD_RNASEQ.cct", sep = "\t", data.table = FALSE)
rownames(RNAseq) = RNAseq[[1]]; RNAseq[[1]] <- NULL          # genes x samples
RNAseq = as.matrix(RNAseq)

#Pathology info -  we need this to label patients that hafve cancer and ones that dont
pathologyInfo = fread("pathology_detail.tsv", sep = "\t", data.table = FALSE,
              colClasses = "character")


#the names of in one file are divided by "." and the other by "-", tbhey always do this shit. So:
colnames(RNAseq) = gsub(".", "-", colnames(RNAseq), fixed = TRUE)
pathologyInfo$sample_id = pathologyInfo$cases.submitter_id


#-------------Preprocessing
#now dealing with zero/NA values. 
#pathology table is particularly messy. Many columns are completely missing (i probably could have downloaded the file in a smarter way)
#first we address all the "--" or empty cells as NA, then delete the columns made of NAs: 
pathologyInfo[pathologyInfo == "'--" | pathologyInfo == "--" | pathologyInfo == "" | pathologyInfo == "Not Reported"] <- NA
pathologyInfo <- pathologyInfo[, colSums(!is.na(pathologyInfo)) > 0, drop = FALSE] #only 9 columns remain, lol

#we can drop some more columns, there are many that are just codes for patients or other stuff, completely irrelevant for us

pathologyInfo_clean <- subset(pathologyInfo, select = -c(project.project_id, cases.case_id, diagnoses.diagnosis_id, pathology_details.pathology_detail_id, diagnoses.submitter_id, pathology_details.submitter_id  ))

#maybe not the cleanest way to do this, but ok
rm(pathologyInfo) #get rid of un-cleaned data, takes memory
 
#now "match" the two files, meaning to put them in the same order
common <- intersect(colnames(RNAseq), pathologyInfo_clean$sample_id)
cat("expression:", ncol(RNAseq), "| pathology:", nrow(pathologyInfo_clean),
    "| in RNAseq:", length(common), "\n")
RNAseq <- RNAseq[, common]
pathologyInfo_clean <- pathologyInfo_clean[match(common, pathologyInfo_clean$sample_id), ]
rownames(pathologyInfo_clean) <- pathologyInfo_clean$sample_id
stopifnot(identical(colnames(RNAseq), rownames(pathologyInfo_clean)))     # same order!

#-----
#now "actual" preprocessing. Most of these stuff come from a tool called "SWIMmeR", that does things similar to ours. github repo: (https://github.com/sportingCode/SWIMmeR)
#there's also some documentation there, for theory

#hyperparamteres
thr_prc_iqr   = 0.09   # genes with IQR below this QUANTILE of all IQRs are removed
thr_perc_zero = 75     # genes with MORE than this % of zeros are removed
thr_fc        = 1.2    # |FC| >= 1.2 
thr_pval      = 0.05   # FDR-adjusted p-value
adj_method    = "fdr"  # Benjamini-Hochberg  

IQRs       <- apply(RNAseq, 1, IQR, type = 5)
perc_zeros <- apply(RNAseq, 1, function(x) sum(x == 0) / length(x) * 100)

#GRAPHS HAVE BEEN MADE BY CLAUDE - im really shit at it
thr_iqr <- as.numeric(quantile(IQRs, thr_prc_iqr))
keep    <- (IQRs > thr_iqr) & (perc_zeros <= thr_perc_zero)
cat("Genes before:", nrow(RNAseq), "| kept:", sum(keep),
    "| removed:", sum(!keep), "\n")
# IQR histogram (grey = discarded, red = retained)
legend_iqr <- ifelse(keep, "accept", "delete")
print(ggplot(data.frame(IQR = IQRs, legend = legend_iqr), aes(IQR, fill = legend)) +
        geom_histogram(binwidth = (max(IQRs) - min(IQRs)) / 100, colour = "black") +
        scale_fill_manual(values = c(delete = "darkgrey", accept = "red")) +
        theme_classic() + labs(title = "RNA - IQR distribution"))
#by looking at the graph, we can even discard a biut less genes, so I move from .10 iqr to 0.09

# Scatter: % non-zero values vs IQR
print(ggplot(data.frame(IQR = IQRs, nonzero = 100 - perc_zeros, legend = legend_iqr),
             aes(IQR, nonzero, colour = legend)) + geom_point(size = 0.6) +
        scale_colour_manual(values = c(delete = "darkgrey", accept = "red")) +
        geom_hline(yintercept = 100 - thr_perc_zero, linetype = "dashed") +
        geom_vline(xintercept = thr_iqr, linetype = "dashed") +
        theme_classic() + labs(title = "RNA", y = "% of non-zero elements"))

RNAseq_f = RNAseq[keep, ]



#now we gotta divide the data, splitting patients to ones with cancer, and ones that dont
#this part was also done by claude as it's a bit of a pain
grp <- pathologyInfo_clean$pathology_details.consistent_pathology_review
case_ids    <- colnames(RNAseq_f)[which(grp == "No")]    # cases
control_ids <- colnames(RNAseq_f)[which(grp == "Yes")]   # controls
cat("cases:", length(case_ids), "| controls:", length(control_ids), "\n")  #14 cases(no cancer) and 467 controls (yes cancer)


# i split the dataframe in 2, then put it back together. so i have all 3 the dataframes i need and in order
data_case    = RNAseq_f[, case_ids]
data_control = RNAseq_f[, control_ids]
data = cbind(data_case, data_control)
N = ncol(data_case); M <- ncol(data)



#now, to conclude task number 2 of the homework, actually retrieving DEGs in our dataset-----------------------------------
logFC = rowMeans(data_case) - rowMeans(data_control)   # data already log2
pval  = apply(data, 1, function(x) t.test(x[1:N], x[(N + 1):M])$p.value)
padj  = p.adjust(pval, method = adj_method)

lfc_cut = log2(thr_fc) # this is just the lfc cut, the hyperparam we set earlier


stat = data.frame(gene = rownames(data), logFC, pval, padj)
stat$regulation <- ifelse(stat$pval <= thr_pval & stat$logFC >=  lfc_cut, "up",
                          ifelse(stat$pval <= thr_pval & stat$logFC <= -lfc_cut, "down",
                                 "delete"))
print(table(stat$regulation))
degs = stat[stat$regulation != "delete", ]
degs = degs[order(degs$pval), ]


stat$fc_class <- ifelse(abs(stat$logFC) >= lfc_cut, "accept", "delete")
print(ggplot(stat, aes(logFC, fill = fc_class)) +
        geom_histogram(binwidth = 0.05, colour = "black") +
        scale_fill_manual(values = c(delete = "darkgrey", accept = "red"), name = "legend") +
        geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
        coord_cartesian(xlim = c(-2, 2)) +
        theme_classic() + labs(title = "RNA - FC distribution", x = "Log2 Fold-change (FC)",
                               y = "count"))




# Volcano plot
print(ggplot(stat, aes(logFC, -log10(pval), colour = regulation)) +
        geom_point(size = 0.7) +
        scale_colour_manual(values = c(delete = "darkgrey", up = "gold", down = "blue")) +
        geom_hline(yintercept = -log10(thr_pval), linetype = "dashed") +
        geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
        theme_classic() + labs(title = "RNA", x = "Log2 Fold-change (FC)",
                               y = "-Log10(p-value)"))


#we obtain 1432 degs, wihch is an ok and "reasonable" amount (10% of original genes)


annotation <- data.frame(SampleType = rep(c("case", "control"), c(N, M - N)),
                         row.names = colnames(data))


