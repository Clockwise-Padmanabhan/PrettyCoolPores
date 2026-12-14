library(patchwork)
library(ggplot2)
library(clusterProfiler)
library(tidyverse)
library(betareg)
library(multidplyr)
library(lmtest)
library(stageR)
library(msigdbr)
library(circular)
library(rtracklayer)
library(GenomicFeatures)
library(ggthemes)
library(ggtranscript)


fdr_cutoff <- 0.05
base_size <- 9

# expressed_transcripts <- read_csv("../results/expressed_transcripts.csv") %>% 
#                     pull(transcript_stable_id) %>%
#                     gsub("\\.\\d+$","", .)

# tx_gr <- import("../data/transcriptome_ext.gtf")
# txdb <- makeTxDbFromGRanges(tx_gr) %>%
#   transcripts(columns=columns(.), filter = list(tx_name = expressed_transcripts))

gene_annot <- read.table("../data/input_files/biomart_annotation_98bis2.txt", sep = "\t", header=TRUE) %>%
  rename_with(~ tolower(gsub(".", "_", .x, fixed = TRUE))) %>% 
  relocate(gene_stable_id, mgi_symbol, ncbi_gene_id) %>%
  distinct(gene_stable_id, .keep_all = TRUE) %>%
  dplyr::rename(geneID=gene_stable_id) %>% 
  dplyr::select(geneID, mgi_symbol, ncbi_gene_id)

suppa_files <- c(A3 = "../data/input_files/Fig1-2/Suppa Annotation/transcriptome_ext_suppa_A3_strict.ioe",
                 A5 = "../data/input_files/Fig1-2/Suppa Annotation/transcriptome_ext_suppa_A5_strict.ioe",
                 AF = "../data/input_files/Fig1-2/Suppa Annotation/transcriptome_ext_suppa_AF_strict.ioe",
                 AL = "../data/input_files/Fig1-2/Suppa Annotation/transcriptome_ext_suppa_AL_strict.ioe",
                 MX = "../data/input_files/Fig1-2/Suppa Annotation/transcriptome_ext_suppa_MX_strict.ioe",
                 RI = "../data/input_files/Fig1-2/Suppa Annotation/transcriptome_ext_suppa_RI_strict.ioe",
                 ES = "../data/input_files/Fig1-2/Suppa Annotation/transcriptome_ext_suppa_SE_strict.ioe")

suppa_annot <- map(suppa_files, read_tsv) %>% 
  bind_rows %>% dplyr::select(-seqname, -gene_id) %>% 
  separate_wider_delim(event_id, ";", names = c("geneID","eventID"))
  

files <- list.files(path = "../data/input_files/Fig3", pattern = ".psi", full.names = TRUE, include.dirs = TRUE, no.. = TRUE)

psi_data <- map(files, function(f) read.delim(f, row.names = 1) %>% rownames_to_column(var = "eventID")) %>%
  bind_rows %>%
  filter(if_all(starts_with("CT"), ~ !is.na(.))) %>%
  pivot_longer(starts_with("CT"), names_to = "time", values_to = "psi") %>%
  mutate(time = as.numeric(str_extract(time, "^CT(\\d+)_", group=1)),
         inphase = cos(2*pi*time/24),
         outphase = sin(2*pi*time/24)) %>%
  separate_wider_delim(eventID, names = c("geneID","eventID"), delim = ";")

beta_fit <- function(data, ...){
  if (any(data$psi == 0) | any(data$psi == 1)) {
    n <- nrow(data)
    data$psi <- data$psi * (n - 1)/n + 0.5/n
  }
  success <- try({
    fit1 <- betareg(psi~inphase + outphase, data = data, ...)
    fit0 <- betareg(psi~1, data = datafit, ...)
    1
  })
  if (success == 1){
    coefs <- coef(fit1)
    p_val <- lrtest(fit1, fit0)[5][2,]
  }
  else {
    coefs <- rep(NA, 4)
    p_val <- NA
  }
  names(p_val) <- "p_value"
  return(as_tibble_row(c(coefs, p_val)))
}

beta_omnibus_fit <- function(data, ...){
  if (any(data$psi == 0) || any(data$psi == 1)) {
    n <- nrow(data)
    data$psi <- (data$psi * (n - 1) + 0.5)/n
  }
  success <- try({
    if (length(unique(data$eventID))>1){
      fit1 <- betareg(psi~eventID*(inphase + eventID:outphase), data = data, ...)
      fit0 <- betareg(psi~eventID, data = data, ...)
    } else {
      fit1 <- betareg(psi~inphase + outphase, data = data, ...)
      fit0 <- betareg(psi~1, data = data, ...)
    }
    1
  })
  if (success == 1){
    p_val <- lrtest(fit1, fit0)[5][2,]
  }
  else {
    p_val <- NA
  }
  names(p_val) <- "p_value_omni"
  return(p_val)
}

quasibinom_fit <- function(data, ...){
  success <- try({
    fit1 <- glm(psi~inphase + outphase, data = data, family = quasibinomial(link = "logit"))
    fit0 <- glm(psi~1, data = data, family = quasibinomial(link = "logit"))
    1
  })
  if (success == 1){
    coefs <- coef(fit1)
    p_val <- anova(fit1, fit0, test = "LRT")[2,5]
  }
  else {
    coefs <- rep(NA, 4)
    p_val <- NA
  }
  names(p_val) <- "p_value"
  return(as_tibble_row(c(coefs, p_val)))
}

quasibinom_omnibus_fit <- function(data, ...){

  success <- try({
    if (length(unique(data$eventID))>1){
      fit1 <- glm(psi~eventID*(inphase + outphase), data = data, family = quasibinomial(link = "logit"))
      fit0 <- glm(psi~eventID, data = data, family = quasibinomial(link = "logit"))
    } else {
      fit1 <- glm(psi~inphase + outphase, data = data, family = quasibinomial(link = "logit"))
      fit0 <- glm(psi~1, data = data, family = quasibinomial(link = "logit"))
    }
    1
  })
  if (success == 1){
    p_val <- anova(fit1, fit0, test = "LRT")[2,5]
  }
  else {
    p_val <- NA
  }
  names(p_val) <- "p_value_omni"
  return(p_val)
}

test <- psi_data %>% nest_by(geneID) %>% {.[1:500,]} %>% unnest(c(data)) %>% ungroup

cluster <- new_cluster(6)
cluster_library(cluster, c("tidyverse","betareg", "lmtest"))
cluster_copy(cluster, c("quasibinom_fit", "quasibinom_omnibus_fit"))

fits <- psi_data %>%
  nest_by(geneID, eventID) %>%
  filter(max(data$psi)>0.01 & min(data$psi)<0.99) %>%
  partition(cluster) %>%
  mutate(fit = list(quasibinom_fit(data))) %>%
  collect() %>%
  unnest(c(data)) %>%
  ungroup %>%
  nest_by(geneID) %>%
  partition(cluster) %>%
  mutate(p_value_omni = quasibinom_omnibus_fit(data)) %>%
  collect() %>%
  unnest(c(data)) %>%
  group_by(geneID, eventID) %>% 
  slice_head(n=1) %>% 
  dplyr::select(-time, -inphase, -outphase, -psi) %>% 
  unnest(c(fit)) %>%
  mutate(type = str_extract(eventID, "\\w{2}"), 
         geneID = gsub(":","_",geneID), 
         eventID=gsub(":","_",eventID),
         phase = (atan2(outphase, inphase) %% (2*pi)) * 12/pi) %>%
  dplyr::select(-inphase, -outphase, -`(Intercept)`) %>%
  filter(!is.na(p_value) & !is.na(p_value_omni))

saveRDS(fits, file = "../results/fits.RDS")

pScreen <- fits$p_value_omni
names(pScreen) <- fits$geneID

pConfirmation <- matrix(fits$p_value, ncol = 1)
dimnames(pConfirmation) <- list(fits$eventID,c("transcript"))

event2gene <- data.frame(fits$eventID, fits$geneID)

stageRObj <- stageRTx(pScreen=pScreen, pConfirmation=pConfirmation, pScreenAdjusted=FALSE, tx2gene=event2gene)
stageRObj <- stageWiseAdjustment(object=stageRObj, method="dte", alpha=fdr_cutoff)

rhy_event_analysis <- getAdjustedPValues(stageRObj, order=TRUE, onlySignificantGenes=FALSE) %>%
                  mutate(type = str_extract(txID, "\\w{2}")) %>%
                  dplyr::rename(eventID = txID, event=transcript) %>%
                  left_join(fits) %>%
                  dplyr::select(-p_value, -p_value_omni) %>%
                  left_join(gene_annot) %>%
                  mutate(eventID = gsub("_", ":", eventID)) %>%
                  left_join(suppa_annot) %T>% write_excel_csv(file = "../results/circadian_events.csv") %>%
                  rowwise() %>% 
                  mutate(alternative_transcripts = str_split(alternative_transcripts, ","), 
                        total_transcripts = str_split(total_transcripts, ","), 
                        primary_transcripts = list(setdiff(total_transcripts, alternative_transcripts)), 
                        novel = !any(grepl("^ENSMUST", alternative_transcripts)) & !any(grepl("^ENSMUST", primary_transcripts)))


anno_bed <- read.table("../data/input_files/Fig1-2/produ.txt", stringsAsFactors = FALSE, header = FALSE, sep="\t", strip.white=FALSE)
colnames(anno_bed) <- c("chrom", "chromStart", "chromEnd", "tx_name", "score", "strand", "thickStart", "thickEnd", "itemRgb", "exons_nb", "exons_size", "exons_start", "productivity", "gene_name")


 GO_enrich <- enrichGO(
  filter(rhy_event_analysis, gene< fdr_cutoff) %>% pull(geneID) %>% unique(),
  "org.Mm.eg.db",
  ont = "BP",
  keyType = 'ENSEMBL',
  universe = rhy_event_analysis %>% pull(geneID) %>% unique(),
  readable = TRUE,
  qvalueCutoff = fdr_cutoff
)

type_choice <- "AL"
GO_enrich <- enrichKEGG(
   filter(rhy_event_analysis, gene< fdr_cutoff, type== !!type_choice) %>% pull(ncbi_gene_id) %>% as.character(),
   organism = "mmu",
   keyType = 'ncbi-geneid',
   universe = rhy_event_analysis %>% filter(type== !!type_choice) %>% pull(ncbi_gene_id) %>% as.character(),
   qvalueCutoff = fdr_cutoff
 )
head(GO_enrich)

m_df <- msigdbr(species = "Mus musculus", category = "C3", subcategory = "MIR:MIRDB")
m_t2g_C2 <- m_df %>% dplyr::distinct(gs_name, gene_symbol) %>% as.data.frame()

msig_C2 <- enricher(rhy_event_analysis %>% filter(gene< fdr_cutoff) %>% pull(mgi_symbol) %>% unique(),
                     universe = rhy_event_analysis %>% pull(mgi_symbol) %>% unique(),
                     TERM2GENE = m_t2g_C2) #, qvalueCutoff = 1, pvalueCutoff = 1)

rhy_event_analysis %>% 
  filter(event<fdr_cutoff) %>% 
  group_by(geneID) %>% 
  summarize(s = var(circular(phase*pi/12, modulo = "2pi"))) %>% 
  pull(s) %>% qplot(bins=50)

df <- rhy_event_analysis %>% 
          filter(event<fdr_cutoff) %>% 
          mutate(phase_int = (ceiling(phase/2)*2) %% 24) %>% 
          group_by(type, phase_int) %>% summarize(counts = n()) %>% 
          mutate(ncounts = counts/sum(counts))

##--------For PSEA-----------------------##


ggplot(df) +
  geom_tile(aes(x=phase_int, y=type, fill=ncounts), color="white", linewidth=1.0) + 
  geom_text(aes(x=24, y=type, label=totals), data = df %>% summarize(totals = sum(counts)), hjust=0.75, size=3) +
  geom_text(aes(x=phase_int, y=8, label=totals), 
            data = df %>% group_by(phase_int) %>% summarize(totals = sum(counts)), vjust=1, size=3) +
  scale_fill_fermenter(na.value=0, direction = 1, name="", label=scales::percent) + theme_classic(base_size = base_size) + 
  theme(aspect.ratio = 0.5, legend.position = "top") + 
  scale_x_continuous(breaks = seq(0, 20, 4), expand = expansion(add = c(0.2,0.4)), name = "event phase (h)") +
  scale_y_discrete(expand = expansion(add=c(0.4, 0.4)), name = "")

genes_rhy_AS <- rhy_event_analysis %>% filter(gene<fdr_cutoff) %>% distinct(geneID) %>% pull(geneID)

rhy_padj <- read_rds("../results/rhy_padj.rds")
dtu_padj <- read_rds("../results/dtu_padj.rds")

genes_rhy <- rhy_padj %>% distinct(gene_stable_id) %>% pull(gene_stable_id)

rhy_event_analysis %>% filter(geneID %in% intersect(genes_rhy, genes_rhy_AS)) %>% distinct(mgi_symbol) %>% pull(mgi_symbol)


##----------Plotting Isoforms Structures-------------------##

gtf <- rtracklayer::import("../data/transcriptome_ext.gtf") %>% sortSeqlevels %>% sort %>% dplyr::as_tibble()

gene_structure <- function(gene_name,...){
  gene_annotation_from_gtf <- gtf %>% 
    filter(gene_id == !!gene_name) %>%  
    dplyr::select(seqnames, start, end, strand, type, gene_id, transcript_id, source, transcript_source)
  gene_rescaled <- shorten_gaps(
    exons = filter(gene_annotation_from_gtf, type == "exon"), 
    introns = to_intron(filter(gene_annotation_from_gtf, type == "exon"), "transcript_id"), 
    group_var = "transcript_id"
  )
  gene_rescaled_exons <- gene_rescaled %>% dplyr::filter(type == "exon") 
  gene_rescaled_introns <- gene_rescaled %>% dplyr::filter(type == "intron") 
  ggplot(gene_rescaled_exons, aes(xstart = start, xend = end, y = transcript_id)) +
    geom_range(aes(fill=(source=="FLAIR")), height=0.5) +
    geom_intron(data = gene_rescaled_introns, aes(strand=strand), 
                arrow=grid::arrow(ends = "last", length = grid::unit(0.075, "inches")),
                color="gray20",
                arrow.min.intron.length=2) +
    theme_void(base_size = base_size) +
    theme(legend.position = "none", aspect.ratio = 0.2,...) +
    scale_fill_colorblind() + scale_color_brewer()
}

gene_structure("ENSMUSG00000055866")
 
# #### Functions ####
# 
# heatmapF <- function(inputD, minfold=0.75, maxfold=1.33) {
#     ## set column names for the inputD
#     colnames(inputD) <- c("CycID", "Pva", "Pha", paste("sample", 1:(ncol(inputD) -3), sep=""))
#     ## arrange the input data by phase information
#     inputD <- dplyr::arrange(inputD, Pha)
#     ## median normalization of the expression profiles
#     figM <- as.matrix(inputD[, -(1:3)])
#     fig_median <- apply(figM, 1, median)
#     figM <- figM / fig_median
#     figM[figM < minfold] <- minfold
#     figM[figM > maxfold] <- maxfold
#     figD <- as.data.frame(figM)
#     ## prepare the data frame for heatmap
#     id_order <- as.character(inputD$CycID)
#     id_factor <- as.factor(length(id_order):1)
#     figD <- dplyr::mutate(figD, id_factor = id_factor)
#     cnum <- ncol(figD)
#     figD <- figD[,c(cnum, 1:(cnum - 1))]
#     figD.m <- melt(figD)
#     ## draw the heatmap
#     p <- ggplot(figD.m, aes(variable, id_factor)) + geom_tile(aes(fill = value)) +
#     scale_fill_gradient2(name="Exp/Med", low = "red", mid="black", high = "green", midpoint=1, space="Lab")
#     heat.plot <- p + labs(title="", x="", y="") + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
#     theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line=element_blank(), axis.ticks = element_blank(), axis.text = element_blank(), legend.position="none", panel.background = element_rect(fill = "black", colour="black", color="black"))
#     heat.out <- ggdraw() + draw_plot(heat.plot)
#     return(heat.out)
# }
# #### This is the phase distribution function
# phaseHist <- function(inputD, binvalue=seq(0,24,by=1), histcol = "blue")  {
#     ## set column names for the inputD
#     colnames(inputD) <- c("CycID", "Pva", "Pha", paste("sample", 1:(ncol(inputD) -3), sep=""))
#     figD <- dplyr::select(inputD, CycID, Pha)
#     p <- ggplot(figD) +
#     geom_vline(aes(xintercept = x), data.frame(x = seq(4)*(nrow(cirD)/12)), color = "lightgrey", size=0.5) +
#     geom_vline(aes(xintercept = nrow(cirD)/5))+
#     geom_hline(aes(yintercept = y), data.frame(y = seq(0,24,2)), color="lightgrey", size=0.5) +
#     geom_histogram(aes(y=Pha), fill="grey20", binwidth = 1, center=0.5, color="white") +
#     coord_polar(theta="y", start=0) +
#     scale_y_continuous(breaks = seq(0,24,2), limits = c(0,24)) +
#     theme(axis.ticks = element_blank(), axis.text.y = element_blank(), aspect.ratio = 1, axis.line = element_blank(),
#     axis.title.x = element_blank(), panel.grid = element_blank(), panel.grid.major = element_blank(),
#     axis.title.y = element_text(vjust=0)) + xlab("") + theme_void() + theme(axis.text.x = element_text(face="bold")) + xlim(0, (nrow(cirD)/5))
#     phase.out <- ggdraw() + draw_plot(p)
#     return(phase.out)
# }
# 
# #### Get the data-frame with unique gene names if multiple rows with the same gene name
# uniF <- function(inputD)  {
#     ## set row and column names for the inputD
#     dimnames(inputD) <- list( "r"=1:nrow(inputD), "c"=c("Sym", "BHQ", "Pha") )
#     ## get the gene names with unique or multiple rows
#     gname <- inputD$Sym
#     gnamef <- as.factor(gname)
#     gname_sum <- table(gnamef)
#     uni_gname <- names(gname_sum[gname_sum == 1])
#     multi_gname <- names(gname_sum[gname_sum > 1])
#     ## select rows with the unique gene name
#     uni_index <- dplyr::match(uni_gname, gname)
#     outD <- inputD[uni_index,]
#     if (nrow(outD) < nrow(inputD)) {
#         ## select one row with smallest BHQ value for those multiple rows with same gene names
#         multiD <- inputD[-uni_index,]
#         rownames(multiD) <- 1:nrow(multiD)
#         uni_index2 <- NULL
#         for (i in 1:length(multi_gname))  {
#             tepname <- multi_gname[i]
#             tep_index <- which(multiD$Sym == tepname)
#             tepD <- multiD[tep_index,]
#             qva <- tepD$BHQ
#             names(qva) <- tep_index
#             ## get the row index with smallest BHQ value
#             min_index <- names(sort(qva))[1]
#             uni_index2 <- c(uni_index2, as.numeric(min_index))
#         }
#         outD <- rbind(outD, multiD[uni_index2,])
#     }
#     rownames(outD) <- 1:nrow(outD)
#     colnames(outD) <- c("SYMBOL", "meta2d_BH.Q", "meta2d_phase")
#     return(outD)
# }
# ### Plot Heatmaps, Polar and GO plots for each events ###
# 
# hub <- AnnotationHub()
# q <- query(hub, "org.Mm.eg.db")
# id <- q$ah_id[length(q)]
# org.Mm.eg.db <- hub[[id]]
# 
# files <- list.files(path = "./", pattern = "meta2d_", full.names = TRUE, include.dirs = TRUE, no.. = TRUE)
# files <- files[-8]
# names(files) <- str_extract(files, "_.*") %>% gsub("_", "", .) %>% gsub(".txt", "", .)
# 
# for (i in files) {
#     event <- str_extract(i, "_.*") %>% gsub("_", "", .) %>% gsub(".txt", "", .)
#     dataD <- read.table(i, stringsAsFactors = FALSE, header = TRUE)
#     dataD[is.na(dataD)] <- 0
#     cirD <- dplyr::filter(dataD, JTK_pvalue < 0.05)
#     assign(paste("nb", event, sep = "_"), nrow(cirD))
#     figureD <- dplyr::select(cirD, CycID, JTK_period, JTK_adjphase, X0, X4, X8, X12, X16, X20, X0.1, X4.1, X8.1, X12.1, X16.1, X20.1)
#     heatmap <- heatmapF(inputD = figureD)
#     phase_distribution <- phaseHist(inputD = figureD)
#     assign(paste("heatmap", event, sep = "_"), heatmap)
#     assign(paste("phase_distribution", event, sep = "_"), phase_distribution)
#     list_day <- dplyr::filter(dataD, JTK_pvalue < 0.05 & JTK_adjphase < 12.5) %>% dplyr::select(CycID) %>% separate(col = 1, sep = ";", into = "geneID")
#     list_night <- dplyr::filter(dataD, JTK_pvalue < 0.05 & JTK_adjphase > 12.5) %>% dplyr::select(CycID) %>% separate(col = 1, sep = ";", into = "geneID")
#     list_all <- dataD %>% dplyr::select(CycID) %>% separate(col = 1, sep = ";", into = "geneID")
#     ego_day <- enrichGO(gene = list_day$geneID, universe = list_all$geneID, keyType = 'ENSEMBL', OrgDb = org.Mm.eg.db, ont = "ALL", pAdjustMethod = "none", pvalueCutoff  = 1, qvalueCutoff = 1, readable = TRUE)
#     ego_night <- enrichGO(gene = list_night$geneID, universe = list_all$geneID, keyType = 'ENSEMBL', OrgDb = org.Mm.eg.db, ont = "ALL", pAdjustMethod = "none", pvalueCutoff  = 1, qvalueCutoff = 1, readable = TRUE)
#     GO_day <- dotplot(ego_day, color = "pvalue", showCategory = 5) + theme(legend.position="none", axis.text.y=element_text(size = 5), axis.text.x=element_text(size = 8), axis.title.x = element_blank()) + scale_y_discrete(labels = function(y) str_wrap(y, width = 30)) + scale_x_continuous(limits = c(0,0.25), n.breaks=3) + scale_color_gradient2(low="orange", high="green", mid="blue", midpoint=0.01, name = "pvalue", guide=guide_colorbar(reverse=TRUE), limits=c(0.0000005, 0.03)) + scale_size(range=c(3, 8), limits=c(2,70))
#     GO_night <- dotplot(ego_night, color = "pvalue", showCategory = 5) + scale_y_discrete(position = "right", labels = function(y) str_wrap(y, width = 30)) + theme(legend.position="none", axis.text.y.right=element_text(size = 5), panel.background = element_rect(fill = "grey75"), axis.text.x=element_text(size = 8), axis.title.x = element_blank())  + scale_x_continuous(limits = c(0,0.25), n.breaks=3) + scale_color_gradient2(low="orange", high="green", mid="blue", midpoint=0.01, name = "pvalue", guide=guide_colorbar(reverse=TRUE), limits=c(0.0000005, 0.03)) + scale_size(range=c(3, 8), limits=c(2,70))
#     assign(paste("GO_day", event, sep = "_"), GO_day)
#     assign(paste("GO_night", event, sep = "_"), GO_night)
# }
# Fig3 <- plot_grid(
# plot_grid(heatmap_SE, phase_distribution_SE, GO_day_SE, GO_night_SE, nrow=1),
# plot_grid(heatmap_MX, phase_distribution_MX, GO_day_MX, GO_night_MX, nrow=1),
# plot_grid(heatmap_A5, phase_distribution_A5, GO_day_A5, GO_night_A5, nrow=1),
# plot_grid(heatmap_A3, phase_distribution_A3, GO_day_A3, GO_night_A3, nrow=1),
# plot_grid(heatmap_RI, phase_distribution_RI, GO_day_RI, GO_night_RI, nrow=1),
# plot_grid(heatmap_AF, phase_distribution_AF, GO_day_AF, GO_night_AF, nrow=1),
# plot_grid(heatmap_AL, phase_distribution_AL, GO_day_AL, GO_night_AL, nrow=1),
# nrow=7)
# # svg("../../Manuscript_Draft/Fig3/panels.svg", width=7, height=11,5)
# # Fig3
# # dev.off()
