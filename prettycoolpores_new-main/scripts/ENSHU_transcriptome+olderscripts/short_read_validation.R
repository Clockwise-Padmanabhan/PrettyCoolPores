library(tximport)
library(GenomicFeatures)
library(GenomicRanges)
library(DESeq2)
library(DRIMSeq)
library(DEXSeq)
library(tidyverse)

frac_threshold <- 0.1 # What fraction of gene expression is considered significant
base_size <- 9
fdr_cutoff <- 0.05
count_threshold <- 5

txdb <- makeTxDbFromGFF("../results/flair_2022-01-05/transcriptome_ext.gtf", format = "gtf")

annotation <- transcripts(txdb, columns=c("gene_id", "tx_name")) %>% 
  mcols() %>%
  as.data.frame %>% 
  dplyr::rename(transcript_id="tx_name") %>%
  mutate(gene_id = unlist(gene_id)) %>%
  magrittr::set_rownames(.$transcript_id)

files <- list.files(path = "../results/SRP060296_salmon_2023-02-16", pattern = "*.sf", full.names = TRUE, include.dirs = TRUE, no.. = TRUE, recursive = TRUE)
names(files) <- str_extract(files, "SRR\\d+")

txi_SRP060296 <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no", ignoreTxVersion = TRUE)

meta_data_SRP060296 <- read_csv("../meta/SRP060296_SraRunTable.txt") %>% 
              dplyr::select(!!!c("Run", "sex", "sample_collection_time")) %>% 
              filter(Run %in% colnames(txi_SRP060296$abundance)) %>% 
              mutate(time = as.numeric(sub("^ZT","", sample_collection_time)))

# Expression of novel transcripts vs rank
txi_SRP060296$abundance %>% data.frame %>%
  rownames_to_column(var = "transcript_id") %>%
  as_tibble() %>%
  inner_join(annotation, by="transcript_id") %>% 
  pivot_longer(-c(gene_id, transcript_id), names_to = "samples",values_to = "tpm") %>%
  group_by(gene_id, transcript_id) %>%
  summarize(tpm = median(tpm)) %>%
  ungroup() %>%
  filter(tpm>0) %>%
  mutate(rank = rank(tpm),
         class=case_when(grepl("^ENS", transcript_id) ~ "Annotated", 
                        grepl("ENS", gene_id) ~ "Novel-Annotated", 
                        .default = "Novel-Novel")) %>%
  ggplot(aes(x=rank, y=log2(tpm), color=class)) + geom_point(size=0.025) +
  facet_wrap(~class, nrow=1) + 
  theme_classic(base_size = base_size) + 
  scale_color_brewer(palette = "Set2", name="") +
  theme(legend.position = "none", strip.background = element_blank()) +
  xlab("transcript expression rank") + ylab(bquote(transcript~expression~(log[2]~TPM)))

# Novel transcripts that contribute >= <frac_threshold> of the expression in TPM
# in half the samples
# Single transcript genes are excluded as they will always have frac expression = 1
suff_expr_novel_tx <- txi_SRP060296$abundance %>% data.frame %>%
  rownames_to_column(var = "transcript_id") %>%
  as_tibble() %>%
  inner_join(annotation, by="transcript_id") %>% 
  pivot_longer(-c(gene_id, transcript_id), names_to = "samples",values_to = "tpm") %>%
  group_by(samples, gene_id) %>%
  mutate(frac = tpm/sum(tpm)) %>%
  group_by(gene_id, transcript_id) %>%
  summarize(frac = median(frac)) %>%
  drop_na %>%
  filter(frac>=frac_threshold) %>%
  group_by(gene_id) %>%
  mutate(n_isoforms = dplyr::n()) %>% 
  filter(!grepl("^ENSMUST", transcript_id))

introns <- intronsByTranscript(txdb, use.names=TRUE) %>%
           subset(elementNROWS(.)>0) %>%
           as.data.frame %>%
           dplyr::select(-group, -width) %>%
           filter(!grepl("^ENSMUST", group_name))

sj_out_tab <- read_tsv("../results/SRP060296_star_2023-02-16/combined_SJ.out.tab", 
                       col_names = FALSE, col_types = "ciiiiiiii", col_select = c(1:7)) %>%
             magrittr::set_colnames(c("seqnames", "start","end","strand","junc_type", "annotated","reads")) %>%
             mutate(strand = ifelse(strand==1, "+", "-")) %>%
             group_by(seqnames, start, end, strand, junc_type, annotated) %>%
             summarize(reads = sum(reads))

validated_junctions_novel_tx <- left_join(introns, sj_out_tab) %>% 
    dplyr::rename(transcript_id="group_name") %>%
    group_by(transcript_id) %>%
    summarize(min_support = min(reads)) %>%
    drop_na() %>%
    filter(min_support>20)

expr_validation_novel_tx <- suff_expr_novel_tx %>%
                full_join(validated_junctions_novel_tx)

##---------Expression levels in circadian transcriptome--------------------##
counts <- txi_SRP060296$counts
mode(counts) <- "integer"
exp_design <- meta_data_SRP060296 %>%
             mutate(inphase = cos(2*pi*time/24),
                    outphase = sin(2*pi*time/24))
circadian_dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = exp_design,
                              design= ~ sex + inphase + outphase)

rowData(circadian_dds) <- annotation[rownames(circadian_dds),]

keep <- rowSums(counts >= count_threshold) >= ncol(counts(circadian_dds))/2

circadian_dds <- circadian_dds[keep, ]

circadian_dds <- DESeq(circadian_dds, fitType = "local")

circadian_res <- DESeq2::results(circadian_dds, c("sex", "male", "female"), independentFiltering = TRUE, alpha = fdr_cutoff)
circadian_res <- lfcShrink(circadian_dds, coef="sex_male_vs_female", type = "apeglm", res = circadian_res)

## --------Sex differences in expression of some of the novel transcripts-----##
sex_diff_expr <- circadian_res %>% as.data.frame() %>% 
  filter(padj<fdr_cutoff, abs(log2FoldChange)>1) %>% 
  rownames_to_column(var = "transcript_id") %>% 
  mutate(novel = !grepl("^ENS", transcript_id))

##---------Analysis of the SRSF1 KO------------------------------------------##
files <- list.files(path = "../results/SRP252896_salmon_2023-02-16/", 
                    pattern = "*.sf", full.names = TRUE, include.dirs = TRUE, no.. = TRUE, recursive = TRUE)
names(files) <- str_extract(files, "SRR\\d+")

txi_SRP252896 <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no", ignoreTxVersion = TRUE)

meta_data_SRP252896 <- read_csv("../meta/SRP252896_SraRunTable.txt") %>% 
  dplyr::select(!!!c("Run", "Genotype")) %>% 
  dplyr::mutate(Genotype = ifelse(grepl("^srsf1", Genotype), "SRSF1KO", "WT"),
                Genotype = fct(Genotype, levels=c("WT", "SRSF1KO"))) %>%
  filter(Run %in% colnames(txi_SRP252896$abundance))

counts <- txi_SRP252896$counts
mode(counts) <- "integer"

srsf1_dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = meta_data_SRP252896,
                              design= ~ Genotype)

rowData(srsf1_dds) <- annotation[rownames(srsf1_dds),]

keep <- rowSums(counts >= count_threshold) >= ncol(counts(srsf1_dds))

srsf1_dds <- srsf1_dds[keep, ]

srsf1_dds <- DESeq(srsf1_dds, fitType = "local")

srsf1_res <- DESeq2::results(srsf1_dds, c("Genotype", "SRSF1KO", "WT"), independentFiltering = TRUE, alpha = fdr_cutoff)
srsf1_res <- lfcShrink(srsf1_dds, coef="Genotype_SRSF1KO_vs_WT", res = srsf1_res,type = "apeglm")

results_SRSF1K0 <- srsf1_res %>% as.data.frame() %>%
  filter(!is.na(padj)) %>%
  rownames_to_column(var="transcript_id") %>%
  dplyr::select(c("transcript_id", "log2FoldChange", "padj")) %>%
  dplyr::rename(padj_srsf1ko = "padj", log2FC_srsf1ko = "log2FoldChange")


##---------Analysis of the SRSF3 KO------------------------------------------##
files <- list.files(path = "../results/SRP212166_salmon_2023-02-17/", 
                    pattern = "*.sf", full.names = TRUE, include.dirs = TRUE, no.. = TRUE, recursive = TRUE)
names(files) <- str_extract(files, "SRR\\d+")

txi_SRP212166 <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no", ignoreTxVersion = TRUE)

meta_data_SRP212166 <- read_csv("../meta/SRP212166_SraRunTable.txt") %>% 
  dplyr::select(!!!c("Run", "Genotype")) %>% 
  dplyr::mutate(Genotype = ifelse(grepl("KO", Genotype), "SRSF3KO", "WT"),
                Genotype = fct(Genotype, levels=c("WT", "SRSF3KO"))) %>%
  filter(Run %in% colnames(txi_SRP212166$abundance))

counts <- txi_SRP212166$counts
mode(counts) <- "integer"

srsf3_dds <- DESeqDataSetFromMatrix(countData = counts,
                                    colData = meta_data_SRP212166,
                                    design= ~ Genotype)

rowData(srsf3_dds) <- annotation[rownames(srsf3_dds),]

keep <- rowSums(counts >= count_threshold) >= ncol(counts(srsf3_dds))/2

srsf3_dds <- srsf3_dds[keep, ]

srsf3_dds <- DESeq(srsf3_dds, fitType = "local")

srsf3_res <- DESeq2::results(srsf3_dds, c("Genotype", "SRSF3KO", "WT"), independentFiltering = TRUE, alpha = fdr_cutoff)
srsf3_res <- lfcShrink(srsf3_dds, coef="Genotype_SRSF3KO_vs_WT", res = srsf3_res,type = "apeglm")

results_SRSF3KO <- srsf3_res %>% as.data.frame() %>%
  filter(!is.na(padj)) %>%
  rownames_to_column(var="transcript_id") %>%
  dplyr::select(c("transcript_id", "log2FoldChange", "padj")) %>%
  dplyr::rename(padj_srsf3ko = "padj", log2FC_srsf3ko = "log2FoldChange")

mart <- read_rds("../results/biomart_annotation_2023-02-17.rds")

results_SRSF <- inner_join(results_SRSF1K0, results_SRSF3KO) %>%
                left_join(annotation) %>%
                left_join(mart)

ggplot(results_SRSF) + 
  geom_point(aes(x=log2FC_srsf1ko, y=log2FC_srsf3ko, alpha=abs(log2FC_srsf1ko)>1 | abs(log2FC_srsf3ko)>1), size=0.5) + 
  theme_classic(base_size = base_size)

##-------------SRSF1 DTU--------------------------------------------------##
cts <- data.frame(gene_id = rowData(srsf1_dds)$gene_id,
                  feature_id = rowData(srsf1_dds)$transcript_id,
                  counts(srsf1_dds), check.names = FALSE)
exp_design_SRP252896 <- meta_data_SRP252896 %>% 
                      as.data.frame %>%
                      dplyr::rename(sample_id = "Run", group = "Genotype")
d <- DRIMSeq::dmDSdata(counts = cts, samples = exp_design_SRP252896)

d <- DRIMSeq::dmFilter(d,
                       min_samps_feature_expr = 4,
                       min_feature_expr=count_threshold,
                       min_feature_prop=0.1,
                       min_gene_expr=2*count_threshold)


dxd <- DEXSeqDataSet(countData = as.matrix(counts(d)[,-c(1,2)]),
                     sampleData = DRIMSeq::samples(d),
                     design =~sample_id + exon + group:exon,
                     featureID = counts(d)$feature_id,
                     groupID = counts(d)$gene_id)

BPPARAM <-  BiocParallel::MulticoreParam(6)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd, quiet=TRUE, fitType = 'local', BPPARAM=BPPARAM)
dxd <- testForDEU(dxd, reducedModel=~sample_id + exon, BPPARAM=BPPARAM)

dxr <- DEXSeqResults(dxd, independentFiltering=TRUE)

