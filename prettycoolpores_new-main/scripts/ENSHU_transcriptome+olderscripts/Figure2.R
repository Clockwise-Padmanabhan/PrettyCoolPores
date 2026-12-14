library(magrittr)
library(tximport)
library(DESeq2)
library(stageR)
library(ggnewscale)
library(DEXSeq)
library(viridis)
library(GenomicFeatures)
library(DRIMSeq)
library(scales)
library(reshape2)
library(patchwork)
library(ggmosaic)
library(tidyverse)

fdr_cutoff <- 0.05
count_threshold <- 5
base_size <- 9
retrieve_from_biomart <- FALSE
class_names <- c("Annotated", "Novel-Annotated", "Novel-Novel")

##-------------Functions-----------------------------------------------##
perGeneQValueHack <- function(object, p = "pvalue", method = perGeneQValueExact) {
  wTest <- which( !is.na( object$padj ) )
  ## use only those exons that were testable
  pvals     = object[[p]][wTest]
  ## 'factor' removes ununsed levels
  geneID    = factor(object[["groupID"]][wTest])
  geneSplit = split(seq(along=geneID), geneID)
  
  ## summarise p-values of exons for one gene: take the minimum
  pGene = sapply(geneSplit, function(i) min(pvals[i]))
  stopifnot(all(is.finite(pGene)))
  
  ## Determine the thetas to be used
  theta = unique(sort(pGene))
  
  ## compute q-values associated with each theta
  q = method(pGene, theta, geneSplit)
  
  ## return a named vector of q-values per gene
  res        = rep(NA_real_, length(pGene))
  res        = q[match(pGene, theta)]
  res = pmin(1, res)
  names(res) = names(geneSplit)
  stopifnot(!any(is.na(res)))
  return(res)
}

perGeneQValueExact = function(pGene, theta, geneSplit) {
  stopifnot(length(pGene)==length(geneSplit))
  
  ## Compute the numerator \sum_{i=1}^M 1-(1-theta)^{n_i}
  ## Below we first identify the summands which are the same
  ## (because they have the same n_i), then do the sum via the
  ## mapply
  numExons     = listLen(geneSplit)
  tab          = tabulate(numExons)
  notZero      = (tab>0)
  numerator    = mapply(function(m, n) m * (1 - (1-theta)^n),
                        m = tab[notZero],
                        n = which(notZero))
  numerator    = rowSums(numerator)
  
  ## Compute the denominator: for each value of theta, the number
  ## of genes with pGene <= theta[i].
  ## Note that in cut(..., right=TRUE), the intervals are
  ## right-closed (left open) intervals.
  bins   = cut(pGene, breaks=c(-Inf, as.vector(theta)), right = TRUE, include.lowest = TRUE)
  counts = tabulate(bins, nbins = nlevels(bins))
  denom  = cumsum(counts)
  stopifnot(denom[length(denom)]==length(pGene))
  
  return(numerator/denom)
}

txdb <- makeTxDbFromGFF("../results/flair_2022-01-05/transcriptome_ext.gtf", format = "gtf")

annotation <- transcripts(txdb, column = c("gene_id", "tx_name")) %>%
  mcols %>%
  as.data.frame %>%
  dplyr::rename(transcript_id="tx_name") %>%
  mutate(gene_id = unlist(gene_id))

if (retrieve_from_biomart) {
  ensembl <- useMart("ensembl", "mmusculus_gene_ensembl", host = "https://sep2019.archive.ensembl.org")
  filters <- listFilters(ensembl)
  attribs <- listAttributes(ensembl)
  
  mart <- getBM(filters = "ensembl_transcript_id",
                attributes = c("ensembl_transcript_id", "ensembl_gene_id", "mgi_symbol", "transcript_biotype"),
                values = annotation$transcript_id,
                mart = ensembl)
  
  colnames(mart) <- sub("^ensembl_","", colnames(mart))
  mart %<>% distinct(transcript_id, .keep_all = TRUE)
  write_rds(mart, paste0("../results/biomart_annotation_", format(Sys.time(), "%Y-%m-%d.rds")), compress="bz2")
} else {
  mart <- read_rds("../results/biomart_annotation_2023-02-17.rds")
}

annotation %<>% left_join(mart) %>%
  mutate(class=case_when(grepl("^ENS", transcript_id) ~ "Annotated", 
                         grepl("ENS", gene_id) ~ "Novel-Annotated", 
                         .default = "Novel-Novel"))

rownames(annotation) <- annotation$transcript_id

##-------------Loading Salmon data-------------------------------------##

files <- list.files(path = "../results/salmon_2023-02-16/", pattern = "quant_CT", 
                    full.names = TRUE, include.dirs = FALSE, no.. = TRUE, recursive = TRUE)
names(files) <- str_extract(files, "(CT\\d+_\\d)(\\.sf)$", group = 1)

txi_nanopore_wt <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no", ignoreTxVersion = TRUE)

exp_design <- data.frame(batch = factor(str_extract(colnames(txi_nanopore_wt$abundance), "(?<=_)\\d")),
                         time = as.numeric(str_extract(colnames(txi_nanopore_wt$abundance), "\\d+")),
                         sample_id = colnames(txi_nanopore_wt$abundance)) %>%
                mutate(inphase = cos(2*pi*time/24),
                       outphase = sin(2*pi*time/24))
rownames(exp_design) <- exp_design$sample_id


counts <- magrittr::set_colnames(txi_nanopore_wt$counts, exp_design$sample_id)
if (tx_names_with_version){
  rownames(counts) <- str_extract(rownames(counts), "([A-Za-z0-9-]+)")
}
mode(counts) <- "integer"

##---------Circadian analysis of transcriptome--------------------##

circadian_dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = exp_design,
                              design= ~ batch + inphase + outphase)

rowData(circadian_dds) <- annotation[rownames(circadian_dds),]

keep <- rowSums(counts > count_threshold) >= ncol(counts(circadian_dds))/2

circadian_dds <- circadian_dds[keep, ]

circadian_dds <- DESeq(circadian_dds, reduced = ~batch, test = "LRT", fitType = "local")

res <- DESeq2::results(circadian_dds, independentFiltering = TRUE, alpha = fdr_cutoff, tidy = TRUE)

res$groupID <- rowData(circadian_dds)$gene_id

res <- cbind(res, coef(circadian_dds))

pScreen <- perGeneQValueHack(res)
pConfirmation <- matrix(res$pvalue, ncol = 1)

dimnames(pConfirmation) <- list(res$row, "transcript")

stageRObj <- stageRTx(pScreen=pScreen, pConfirmation=pConfirmation,
                      pScreenAdjusted=TRUE, tx2gene=annotation[c("transcript_id", "gene_id")])

stageRObj <- stageWiseAdjustment(stageRObj, method="dte", alpha=fdr_cutoff, allowNA=TRUE)

suppressWarnings({
  circadian_analysis <- getAdjustedPValues(stageRObj, order=FALSE, onlySignificantGenes=FALSE)
})

anno_bed <- read.table("../data/input_files/Fig1-2/produ.txt", stringsAsFactors = FALSE, header = FALSE, sep="\t", strip.white=FALSE)
colnames(anno_bed) <- c("chrom", "chromStart", "chromEnd", "tx_name", "score", "strand", "thickStart", "thickEnd", "itemRgb", "exons_nb", "exons_size", "exons_start", "productivity", "gene_name")

circadian_analysis %<>% cbind(coef(circadian_dds)) %>%
  cbind(rowData(circadian_dds)[,1:6]) %>%
  dplyr::select(-geneID, -txID) %>%
  filter(gene < fdr_cutoff) %>%
  mutate(phase = 12/pi * (atan2(outphase, inphase) %% (2*pi)),
         amp = sqrt(inphase^2 + outphase^2)) %>%
  relocate(transcript_stable_id, gene_stable_id) %>%
  group_by(gene_stable_id) %>%
  mutate(n_tx = n(),
         tx_name = sub("\\.\\d+","", transcript_stable_id)) %>%
  left_join(anno_bed[c("tx_name","productivity")])

mosaic_annotation <- ggplot(data = circadian_analysis %>% mutate(rhythmic = ifelse(transcript< fdr_cutoff, "rhythmic", "not rhythmic"), 
                                  annot = factor(ifelse(grepl("^ENS", transcript_stable_id), "annotated", "novel"), levels = c("annotated", "novel")))) + 
  geom_mosaic(aes(x=product(rhythmic, annot), fill=annot), offset = 0.05) + 
  scale_fill_manual(values = c("#66c2a5","grey20")) + xlab("") + ylab("") + theme_classic(base_size = base_size) +
  theme(legend.position = "none", aspect.ratio = 1) + guides(x=guide_axis(n.dodge = 2))

mosaic_prod <- ggplot(data = circadian_analysis %>% mutate(rhythmic = ifelse(transcript< fdr_cutoff, "rhythmic", "not rhythmic"), 
                                  prod = factor(ifelse(grepl("PRO", productivity), "productive", "non-productive"), levels = c("productive", "non-productive")))) + 
  geom_mosaic(aes(x=product(rhythmic, prod), fill=prod), offset = 0.05) + 
  scale_fill_colorblind() + xlab("") + ylab("") + theme_classic(base_size = base_size) +
  theme(legend.position = "none", aspect.ratio = 1) + guides(x=guide_axis(n.dodge = 2))
  

xtabs(~ (transcript<fdr_cutoff) + (grepl("^ENS", transcript_stable_id)), data=circadian_analysis, n_tx>1) %>% chisq.test()

xtabs(~ (transcript<fdr_cutoff) + (grepl("PRO", productivity)), data=circadian_analysis, n_tx>1) %>% chisq.test()

abundance = varianceStabilizingTransformation(circadian_dds, fitType = "local")
abundance_no_batch_effect <- limma::removeBatchEffect(assay(abundance),
                                                      batch = colData(circadian_dds)$batch,
                                                      design = model.matrix(~inphase + outphase, data = colData(circadian_dds)))

# jtk_analysis <- meta2d("NA", outdir = "../results/metaout/", "csv", colData(dds)$time, cycMethod = "JTK",
#                        analysisStrategy = "auto", outputFile = FALSE, minper = 24, maxper = 24,
#                        inDF = abundance_no_batch_effect %>% as.data.frame %>% rownames_to_column(var="txID"))
# 
# res_jtk <- jtk_analysis$meta %>% 
#               dplyr::rename(pvalue = JTK_pvalue, padj = JTK_BH.Q, transcript_stable_id = CycID) %>% 
#               left_join(tx2gene) %>% dplyr::rename(groupID=gene_stable_id)
# 
# pScreen <- perGeneQValueHack(res_jtk)
# pConfirmation <- matrix(res_jtk$pvalue, ncol = 1)
# 
# dimnames(pConfirmation) <- list(res_jtk$transcript_stable_id, "transcript")
# 
# stageRObj <- stageRTx(pScreen=pScreen, pConfirmation=pConfirmation,
#                       pScreenAdjusted=TRUE, tx2gene=tx2gene[c("transcript_stable_id","gene_stable_id")])
# 
# stageRObj <- stageWiseAdjustment(stageRObj, method="dte", alpha=fdr_cutoff, allowNA=TRUE)
# 
# suppressWarnings({
#   circadian_analysis <- getAdjustedPValues(stageRObj, order=FALSE, onlySignificantGenes=FALSE)
# })

##-----------Acrophase distribution of rhythmic transcripts--------------------##

phase_distribution <- ggplot(circadian_analysis %>% filter(n_tx>1 & transcript < fdr_cutoff) %>% 
                               mutate(fill = ifelse(productivity=="PRO", "Productive", "Non-productive"),
                                      fill = factor(fill, levels=c("Productive", "Non-productive"))) %>%
                               filter(!is.na(fill))) +
  geom_vline(aes(xintercept = x), data.frame(x = seq(3)*12), color = "lightgrey", linewidth=0.5) +
  geom_vline(aes(xintercept = 48)) +
  geom_hline(aes(yintercept = y), data.frame(y = seq(0,24,2)), color="lightgrey", linewidth=0.5) +
  geom_histogram(aes(y=phase, fill=fill), binwidth = 1, center=0.5, color="white", position="dodge") +
  coord_polar(theta="y", start=0) + 
  scale_y_continuous(breaks = seq(0,24,2), limits = c(0,24), expand = expansion()) + 
  facet_wrap(~fill, ncol=1) +
  scale_fill_colorblind(breaks=c("Productive", "Non-productive"), name = "") + 
  theme_void(base_size = base_size) +
  theme(axis.text.x = element_text(face="plain", size=rel(0.7)), legend.position = "none", aspect.ratio = 1) + scale_x_continuous(expand = expansion(), limits = c(0,48))
                                                                                

##---------------Heat maps of cycling transcripts-------------------------##

phase_sorted_tx <- circadian_analysis %>% 
  subset(gene < fdr_cutoff) %>%
  group_by(gene_stable_id) %>%
  mutate(med_phase = median(phase),
         n_tx = n()) %>%
  filter(n_tx > 1) %>%
  arrange(desc(med_phase), desc(phase)) %>% 
  pull(transcript_stable_id)

df_1 <- abundance_no_batch_effect %>% 
  as.data.frame %>% rownames_to_column(var = "transcript_stable_id") %>%
  filter(transcript_stable_id %in% phase_sorted_tx) %>%
  pivot_longer(-transcript_stable_id, names_to = c("sample","rep"), names_sep="_", values_to = "tx_exp") %>%
  separate(sample, c("cond","time"), convert = TRUE, sep = 2) %>%
  group_by(transcript_stable_id) %>%
  dplyr::select(-cond) %>%
  left_join(tx2gene) %>%
  group_by(gene_stable_id, time, rep) %>%
  mutate(gene_exp = mean(tx_exp)) %>%
  group_by(gene_stable_id) %>%
  mutate(gene_exp = scale(gene_exp)) %>%
  group_by(transcript_stable_id) %>%
  mutate(tx_exp = scale(tx_exp)) %>%
  mutate(transcript_stable_id = factor(transcript_stable_id, levels = phase_sorted_tx, ordered = TRUE),
         time = factor(time, levels = seq(0, 20, 4), ordered = TRUE)) %>%
  arrange(transcript_stable_id)

n_transcripts_rhy <- length(phase_sorted_tx)

LD_bars <- data.frame(xmin = c(rep(c(0.5, 3.5),2)),
                      xmax = c(rep(c(3.5, 6.5),2)),
                      col = c("grey50", "black"),
                      rep = c(1, 1, 2, 2))

n_genes <- circadian_analysis %>% group_by(gene_stable_id) %>% mutate(n_tx = n()) %>% filter(n_tx>1 & gene<fdr_cutoff) %>% pull(gene_stable_id) %>% unique %>% length()
n_tx <- circadian_analysis %>% group_by(gene_stable_id) %>% mutate(n_tx = n()) %>% filter(n_tx>1 & transcript<fdr_cutoff) %>% pull(transcript_stable_id) %>% length()

heatmap_tx <- ggplot(df_1) + 
  geom_tile(aes(y=transcript_stable_id, x=time, fill=tx_exp), width=1) +
  facet_wrap(~rep, nrow = 1) + 
  scale_fill_gradient2_tableau(name="Exp/Med", limits = c(-2.5,2.5), palette = "Classic Red-White-Green")  +
  new_scale_fill() +
  geom_rect(aes(xmin=xmin, xmax=xmax, ymin=n_transcripts_rhy, ymax=n_transcripts_rhy + 35, fill = col), data = LD_bars) +
  scale_fill_manual(values = c("black","grey80")) +
  ylab(sprintf("%d rhythmic isoforms with %d co-expressed AS isoforms", n_tx, n_transcripts_rhy - n_tx)) + 
  xlab("circadian time") + theme_minimal(base_size = base_size) +
  scale_x_discrete(expand=expansion()) + scale_y_discrete(expand=expansion()) +
  theme(axis.text.y = element_blank(), axis.line = element_blank(), aspect.ratio = 4,
        axis.ticks.y = element_blank(), panel.spacing.x = unit(0.2, "lines"), 
        legend.position = "none", panel.grid = element_blank(), panel.grid.major = element_blank())

heatmap_gene <- ggplot(df_1 %>% group_by(gene_stable_id, time, rep) %>% filter(row_number()==1)) + 
  geom_tile(aes(y=transcript_stable_id, x=time, fill=gene_exp), width=1) +
  facet_wrap(~rep, nrow=1) + 
  scale_fill_gradient2_tableau(name="Exp/Med", limits = c(-2.5,2.5), palette = "Classic Red-White-Green")  +
  scale_x_discrete(expand=expansion()) + scale_y_discrete(expand=expansion()) +
  new_scale_fill() +
  geom_rect(aes(xmin=xmin, xmax=xmax, ymin=n_genes, ymax=n_genes + 35, fill = col), data = LD_bars) +
  scale_fill_manual(values = c("black","grey80")) +
  ylab(sprintf("%d genes with AS and\n >= 1 rhythmic isoform", n_genes)) + 
  xlab("circadian time") + theme_minimal(base_size = base_size) +
  theme(axis.text.y = element_blank(), axis.line = element_blank(), aspect.ratio = 
          4*n_genes/n_transcripts_rhy,
        axis.ticks.y = element_blank(), panel.spacing.x = unit(0.2, "lines"), 
        legend.position = "none", panel.grid = element_blank(), panel.grid.major = element_blank(), 
        panel.background = element_rect(fill = "black", colour="black", color="black"))


##-----------Differential transcript circadian usage analysis----------------##

cts <- data.frame(gene_id = rowData(circadian_dds)$gene_stable_id,
                  feature_id = rowData(circadian_dds)$transcript_stable_id,
                  counts(circadian_dds), check.names = FALSE)
d <- DRIMSeq::dmDSdata(counts = cts, samples = exp_design[exp_design$cond=="WT", ])

n <- 12
n.small <- 4
d <- DRIMSeq::dmFilter(d,
                       min_samps_feature_expr=n.small, min_feature_expr=10,
                       min_samps_feature_prop=n.small, min_feature_prop=0.1,
                       min_samps_gene_expr=n-n.small, min_gene_expr=10)


dxd <- DEXSeqDataSet(countData = as.matrix(counts(d)[,-c(1,2)]),
                     sampleData = DRIMSeq::samples(d),
                     design =~sample_id + exon + batch:exon + inphase*exon + outphase*exon,
                     featureID = counts(d)$feature_id,
                     groupID = counts(d)$gene_id)

BPPARAM <-  BiocParallel::MulticoreParam(2)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd, quiet=TRUE, fitType = 'local', BPPARAM=BPPARAM)
dxd <- testForDEU(dxd, reducedModel=~sample_id + exon + batch:exon + inphase + outphase, BPPARAM=BPPARAM)

dxr <- DEXSeqResults(dxd, independentFiltering=TRUE)
qval <- DEXSeq::perGeneQValue(dxr)

pScreen <- qval

pConfirmation <- matrix(dxr$pvalue, ncol = 1)
dimnames(pConfirmation) <- list(dxr$featureID, "transcript")

stageRObj <- stageRTx(pScreen=pScreen, pConfirmation=pConfirmation,
                      pScreenAdjusted=TRUE, tx2gene=tx2gene)
stageRObj <- stageWiseAdjustment(stageRObj, method="dtu", alpha=0.1, allowNA=TRUE)
suppressWarnings({
  dtu_padj <- getAdjustedPValues(stageRObj, order=FALSE,
                                 onlySignificantGenes=TRUE)
})

dtu_padj %<>%
  merge(tx2gene, by.x = "txID", by.y = "transcript_stable_id") %>%
  arrange(gene)

write_rds(dtu_padj, "../results/dtu_padj.rds", compress = "bz2")

dtu_padj %>% dplyr::select(txID, gene, geneID, transcript) %>%
  filter(gene<fdr_cutoff) %>%
  write_excel_csv(file = "DTU_genes.csv")

clock_genes <- c("Arntl", "Per1", "Dbp", "Rorc", "Clock", "Hlf", "Bhlhe40", "Nr1d2", "Cry1", "Cry2", "Nr1d1", "Per2", "Noct", "Bhlhe40", "Arntl2", "Nampt", "Ciart")
dtu_genes <- c("Hjv", "Insig2","Ddo", "Ak6", "Rpp21", "Slc1a2", "Pxmp4", "Atp5g1", "Mzt2","Cadm1", "Ctsc", "Lrp10", "Tmem259", "Rrbp1", "Fgg")

##--------Examples of genes with multiple isoforms in-phase and out-of-phase--------##

df_3 <- abundance_no_batch_effect %>% 
  as.data.frame %>% rownames_to_column(var = "transcript_stable_id") %>%
  filter(transcript_stable_id %in% rownames(circadian_dds)) %>%
  pivot_longer(-transcript_stable_id, names_to = c("sample","rep"), names_sep="_") %>%
  separate(sample, c("cond","time"), convert = TRUE, sep = 2) %>%
  merge(tx2gene, by = "transcript_stable_id") %>%
  mutate(productivity = fct_relevel(fct_recode(productivity, "Non productive" = "ncRNA"), "Productive")) %>% 
  group_by(mgi_symbol) %>%
  mutate(tx_seq = as.numeric(factor(transcript_stable_id)))

##------------ WT timecourse-------------------##

clock_tx <- rowData(circadian_dds) %>% as.data.frame %>%
  filter(mgi_symbol %in% clock_genes) %$%
  transcript_stable_id

time_course_plots_WT <- ggplot(data = filter(df_3, transcript_stable_id %in% clock_tx)) + 
  geom_point(aes(x=time, y=value, color = productivity), size=0.4) + 
  geom_smooth(aes(x=time, y=value, group= transcript_stable_id, color = productivity), size = 0.7, formula = "y ~ x", method = "loess", se=FALSE) +
  facet_rep_wrap(~mgi_symbol, scales = "free_y", nrow = 3) + 
  theme(legend.position = "right") + scale_x_continuous(breaks = seq(0, 20, 4)) + 
  xlab("circadian time") +   scale_y_continuous(breaks = scales::extended_breaks(n=4)) + 
  ylab(bquote("log"[2]~"isoform expression")) + theme_classic(base_size = base_size) + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
        legend.position = "top", legend.title=element_blank(), strip.background = element_blank(),
        aspect.ratio = 1) + 
  scale_color_colorblind()

##------------Figure Splicing DTU WT timecourse-------------------##

dtu_tx <- dtu_padj %>%
  filter(mgi_symbol %in% dtu_genes) %$%
  txID

time_course_plots_DTU <- ggplot(data = filter(df_3, transcript_stable_id %in% dtu_tx)) +
  geom_point(aes(x=time, y=value, color = productivity), size=0.4) +
  geom_smooth(aes(x=time, y=value, group= transcript_stable_id, color = productivity), size = 0.7, formula = "y ~ x", method = "loess", se=FALSE) +
  facet_rep_wrap(~mgi_symbol, scales = "free_y", nrow = 3) +
  scale_y_continuous(breaks = scales::extended_breaks(n=3)) + 
  scale_x_continuous(breaks = seq(0, 20, 4)) + xlab("circadian time") +
  ylab(bquote("log"[2]~"isoform expression")) + theme_classic(base_size = base_size) + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
        legend.position = "none", 
        legend.title=element_blank(), strip.background = element_blank(), aspect.ratio = 0.9) + 
  scale_color_colorblind()


##----------WT DTU qPCR validation-------------------##

#add qPCR values
Fgg_1 <- c(1, 1.88, 2.15, 0.92, 1, 1.26)
Fgg_2 <- c(1, 1.14, 1.06, 0.64, 0.83, 0.74)
Rrbp1_1 <- c(1, 1.64, 1.28, 0.92, 1.08, 1.64)
Rrbp1_2 <- c(1, 1.06, 0.84, 0.71, 0.9, 0.91)
Pxmp4_1 <- c(1, 1.09, 1.02, 0.64, 0.99, 0.98)
Pxmp4_2 <- c(1, 0.51, 0.36, 0.31, 0.47, 0.99)
O610031O16Rik_1 <- c(1, 0.65, 0.42, 0.66, 0.58, 0.6)
O610031O16Rik_2 <- c(1, 0.28, 1.72, 0.23, 0.21, 0.94)

PCR <- as.data.frame(Fgg_1)
PCR$Fgg_2 <- Fgg_2
PCR$Rrbp1_1 <- Rrbp1_1
PCR$Rrbp1_2 <- Rrbp1_2
PCR$Pxmp4_1 <- Pxmp4_1
PCR$Pxmp4_2 <- Pxmp4_2
PCR$O610031O16Rik_1 <- O610031O16Rik_1
PCR$O610031O16Rik_2 <- O610031O16Rik_2
PCR$Time <- c(0, 4, 8, 12, 16, 20)

PCR <- PCR %>% pivot_longer(!Time, names_to = "Isoform", values_to = "value")
PCR <-  PCR %>% separate(Isoform, c("Gene","Iso"), convert = TRUE, sep = "_")
PCR$Time <- factor(PCR$Time, levels=c(0, 4, 8, 12, 16, 20))
PCR$Time <- as.numeric(PCR$Time)
PCR$Iso <- as.character(PCR$Iso)

qPCR_val_DTU <- ggplot(PCR, aes(x=Time, y=value, fill=Iso, color=Iso), width=0.75) + 
  geom_point() + geom_smooth(aes(x=Time, y=value, color=Iso), formula = "y ~ x", method = "loess", se=FALSE, span=0.8) + 
  ylim(0,2.5) + facet_wrap(~Gene, scales = "free_y", ncol=4) + 
  theme(text = element_text(size=100), axis.text.x = element_text(size=40), 
        axis.text.y = element_text(size=40), axis.title.x = element_text(size=40), 
        axis.title.y = element_text(size=40), legend.position = "none") + 
  scale_x_continuous(breaks=c(1,2,3,4,5,6), labels=c("0", "4", "8", "12", "16", "20")) + 
  xlab("Time (in CT)") + ylab("Fold Change") + theme_classic(base_size = base_size) + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), 
        axis.line=element_line(linewidth = 0.5, colour = "black"), legend.position="none",
        aspect.ratio = 1, strip.background = element_blank()) + 
  scale_color_manual(values = c("#d0ecb6", "#d5e6ff"))

#jpeg("../Figures/qPCR_validation_plot.jpg", width = 1800, height = 900, units = "px")
#qPCR_val_DTU
#dev.off()



##----------Plotting Isoforms Structures-------------------##

# gtf <- rtracklayer::import("/Users/Lies/Documents/Nanopore_project/quant_files_ext_txome_15-02-2022/transcriptome_ext.gtf") %>% dplyr::as_tibble()
# 
# gene_of_interest <- c("ENSMUSG00000027422")
# 
# gene_annotation_from_gtf <- gtf %>% filter(!is.na(gene_id), gene_id == gene_of_interest) %>%  dplyr::select(seqnames, start, end, strand, type, gene_id, transcript_id)
# 
# gene_exons <- filter(gene_annotation_from_gtf, type == "exon")
# 
# transcript_list <- c("ENSMUST00000016072", "ENSMUST00000037875")
# 
# Rrbp1_structure <-  ggplot(filter(gene_exons, transcript_id %in% transcript_list), aes(xstart = start, xend = end, y = transcript_id, fill = transcript_id)) +
#   geom_range() +
#   geom_intron(data = to_intron(filter(gene_exons, transcript_id %in% transcript_list), "transcript_id"), aes(strand = strand)) + scale_fill_manual(values = c("#d0ecb6", "#d5e6ff")) + theme_minimal() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position="none", text=element_blank())

#same for other genes
# Fgg: ENSMUST00000048486 & ENSMUST00000194175 - ENSMUSG00000033860
# Pxmp4 : ENSMUST00000000896 & ENSMUST00000109703 - ENSMUSG00000000876
# 0610031O16Rik : ENSMUST00000185046 & ENSMUST00000185122 - ENSMUSG00000099146
# Rrbp1 : ENSMUST00000016072 & ENSMUST00000037875 - ENSMUSG00000027422

### Gathering

# qPCR validation of new clock gene isoforms
# heatmap_plot
# phase_distribution
# time_course_plots_WT
# time_course_plots_DTU
# qPCR_val_DTU
# iso structures: Fgg_structure Rik_structure Pxmp4_structure Rrbp1_structure

# Full TE dynamics

list_full_TE_circ <- c("16loc84745000", "4loc78513000", "4loc49376000", "19loc3084000", "6loc18847000", "11loc86811000", "ENSMUSG00000099291", "5loc16729000", "9loc56223000")

labels <- c("ERV3","ERV2","L1","ERV1","ERV1","ERV1","snRNA","ERV2","rRNA")
names(labels) <- list_full_TE_circ

full_TE_timecourse <- ggplot(data = filter(df_3, gene_stable_id %in% list_full_TE_circ)) + 
  geom_point(aes(x=time, y=value, color = "black"), size=0.3) + 
  geom_smooth(aes(x=time, y=value, group= transcript_stable_id, color = productivity), size = 0.5, formula = "y ~ x", method = "loess", se=FALSE) + 
  scale_x_continuous(breaks = seq(0, 20, 4)) + xlab("circadian time") + 
  scale_y_continuous(breaks = scales::breaks_extended(n=4)) + 
  ylab(bquote("log"[2]~"isoform expression")) + theme_classic(base_size = base_size) + 
  theme(panel.grid.major = element_blank(), strip.background = element_blank(),
        panel.grid.minor = element_blank(), legend.position = "none", 
        legend.title=element_blank(), aspect.ratio = 0.75) + 
  scale_color_manual(values=c("black", "black")) + 
  facet_rep_wrap(~ gene_stable_id, scales = "free_y", nrow = 2, labeller=labeller(gene_stable_id = labels))


layout <- c(area(1,1), area(1,2,2,2), area(2,1), area(1,3,2,3), area(3,1,3,2), area(3,3))

f2 <-  heatmap_gene  + heatmap_tx + wrap_elements(plot=phase_distribution) + time_course_plots_WT + time_course_plots_DTU + ((mosaic_annotation + mosaic_prod)/full_TE_timecourse + plot_layout(heights = c(1,2))) + plot_layout(design = layout, heights=c(0.22,1,1.22), widths = c(0.4,0.4,1))

ggsave("../results/figure2.pdf", plot=f2, width=10, height = 8)

#rescaled exons/intron for plotting isoform structures#

#gene_of_interest <- c("ENSMUSG00000000876")
#transcript_list <- c("ENSMUST00000000896", "ENSMUST00000109703")

#gene_annotation_from_gtf <- gtf %>% filter(!is.na(gene_id), gene_id == gene_of_interest) %>%  dplyr::select(seqnames, start, end, strand, type, gene_id, transcript_id)

#gene_exons <- filter(gene_annotation_from_gtf, type == "exon")

#genes_rescaled <- shorten_gaps(exons = gene_exons, introns = to_intron(gene_exons, "transcript_id"), group_var = "transcript_id")

#rescaled_exons <- genes_rescaled %>% dplyr::filter(type == "exon")
#rescaled_introns <- genes_rescaled %>% dplyr::filter(type == "intron")


#Pxmp4_rescaled_structure <-  ggplot(filter(rescaled_exons, transcript_id %in% transcript_list), aes(xstart = start, xend = end, y = transcript_id, fill = transcript_id)) + geom_range(height = 0.25) + geom_intron(data = filter(rescaled_introns, transcript_id %in% transcript_list), aes(strand = strand), arrow.min.intron.length = 500) + scale_fill_manual(values = c("#d0ecb6", "#d5e6ff")) + theme_minimal() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position="none", text=element_blank())

#svg("../Manuscript_Draft/Fig2/Pxmp4.svg", width=3, height=3)
#Pxmp4_rescaled_structure
#dev.off()

#to inverse the 2 isforms : Csnk1d_rescaled_structure + scale_y_discrete(limits = rev)


