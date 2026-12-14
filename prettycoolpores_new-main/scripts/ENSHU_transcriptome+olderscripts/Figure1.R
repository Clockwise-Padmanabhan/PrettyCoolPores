library(UpSetR)
library(magrittr)
library(tximport)
library(DESeq2)
library(stageR)
library(RColorBrewer)
library(ggthemes)
library(ggh4x)
library(ggnewscale)
library(biomaRt)
library(sjmisc)
library(viridis)
library(GenomicFeatures)
library(scales)
library(patchwork)
library(ggridges)
library(clusterProfiler)
library(tidyverse)

fdr_cutoff <- 0.05
count_threshold <- 5
base_size<-9
retrieve_from_biomart <- FALSE
tx_names_with_version <- TRUE
class_names <- c("Annotated", "Novel-Annotated", "Novel-Novel")

##-------------Functions-----------------------------------------------##

txdb <- makeTxDbFromGFF("../results/flair_2022-01-05/transcriptome_ext.gtf", format = "gtf")

annotation <- transcriptLengths(txdb, with.cds_len = TRUE, 
                                with.utr3_len = TRUE, with.utr5_len = TRUE) %>%
              dplyr::select(-tx_id) %>%
              dplyr::rename(transcript_id="tx_name")

if (retrieve_from_biomart) {
  ensembl <- useMart("ensembl", "mmusculus_gene_ensembl", host = "https://sep2019.archive.ensembl.org")
  filters <- listFilters(ensembl)
  attribs <- listAttributes(ensembl)
  
  mart <- getBM(filters = "ensembl_transcript_id",
                attributes = c("ensembl_transcript_id", "ensembl_gene_id", "mgi_symbol", "entrezgene_id", "transcript_biotype"),
                values = annotation$transcript_id,
                mart = ensembl)
  
  colnames(mart) <- sub("^ensembl_","", colnames(mart))
  mart %<>% distinct(transcript_id, .keep_all = TRUE)
  write_rds(mart, paste0("../results/biomart_annotation_", format(Sys.time(), "%Y-%m-%d.rds")), compress="bz2")
} else {
  mart <- read_rds("../results/biomart_annotation_2023-02-21.rds")
}

annotation %<>% left_join(mart) %>%
  mutate(class=case_when(grepl("^ENS", transcript_id) ~ "Annotated", 
                         grepl("ENS", gene_id) ~ "Novel-Annotated", 
                         .default = "Novel-Novel")) %>%
  group_by(gene_id) %>% 
  mutate(mgi_symbol = ifelse(grepl("^ENS", gene_id), 
                             unique(na.omit(mgi_symbol)), mgi_symbol)) %>%
  as.data.frame

rownames(annotation) <- annotation$transcript_id

files <- list.files(path = "../results/salmon_2023-02-16/", pattern = "quant_CT", 
                    full.names = TRUE, include.dirs = FALSE, no.. = TRUE, recursive = TRUE)
names(files) <- str_extract(files, "(CT\\d+_\\d)(\\.sf)$", group = 1)

txi.salmon <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no", ignoreTxVersion = TRUE)

exp_design <- data.frame(batch = factor(str_extract(colnames(txi.salmon$abundance), "(?<=_)\\d")),
                         time = as.numeric(str_extract(colnames(txi.salmon$abundance), "\\d+")),
                         sample_id= colnames(txi.salmon$abundance))
rownames(exp_design) <- exp_design$sample_id


counts <- magrittr::set_colnames(txi.salmon$counts, exp_design$sample_id)
if (tx_names_with_version){
  rownames(counts) <- str_extract(rownames(counts), "([A-Za-z0-9-]+)")
  }
mode(counts) <- "integer"

##---------Expression levels in  transcriptome--------------------##
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = exp_design,
                              design= ~ batch)

rowData(dds) <- annotation[rownames(dds),]

keep <- rowSums(counts > count_threshold) >= ncol(counts(dds))/2

dds <- dds[keep, ]

abundance_no_batch_effect <- txi.salmon$abundance %>% data.frame %>%
        magrittr::set_rownames(str_extract(rownames(.), "([A-Za-z0-9-]+)")) %>% 
        {log2(. + 0.001)} %>%
  {limma::removeBatchEffect(.[rownames(dds), ], batch = colData(dds)$batch)}

rowData(dds) %>% as_tibble() %>% 
  group_by(gene_id) %>% 
  mutate(mgi_symbol = ifelse(grepl("^ENS", gene_id), 
                             unique(na.omit(mgi_symbol)), mgi_symbol)) %>%
  write_excel_csv(file = "../results/expr_tx_list.csv")

new_tx_GO <- enrichGO(
  rowData(dds) %>% as.data.frame %>% filter(!grepl("^ENS", transcript_id)) %>% distinct(gene_id, use.names=FALSE) %>% pull(gene_id),
  "org.Mm.eg.db",
  ont = "BP",
  keyType = 'ENSEMBL',
  universe = rowData(dds) %>% as.data.frame %>% distinct(gene_id, use.names=FALSE) %>% pull(gene_id),
  readable = TRUE,
  qvalueCutoff = fdr_cutoff
)

##------------------------Productivity from flair----------------------##

# productivity <- rtracklayer::import.bed("../results/flair_2022-01-05/productivity_22-02-2022.bed") %>% mcols() %>% 
#               as_tibble() %>%
#               dplyr::select(name) %>%
#               separate_wider_delim(name, "_", names = c("transcript_stable_id", "productivity_flair", "gene_stable_id")) %>%
#               mutate(class=case_when(grepl("^ENS", transcript_stable_id) ~ "Annotated", 
#                            grepl("ENS", gene_stable_id) ~ "Novel-Annotated", 
#                            .default = "Novel-Novel"),
#                      productivity_flair = fct_relevel(productivity_flair, c("PRO","PTC","NGO","NST")),
#                      productivity_flair = fct_recode(productivity_flair, 
#                                                      !!!c("productive" = "PRO",
#                                                           "premature termination codon" = "PTC",
#                                                           "no start codon" = "NGO",
#                                                           "has start but no stop codon" = "NST"))) 
# 
# df_plot <- productivity %>% 
#   group_by(class, productivity_flair) %>% 
#   summarize(number = dplyr::n()) %>%
#   mutate(fraction = number/sum(number),
#          ymax = cumsum(fraction),
#          ymin = c(0, head(ymax, n=-1)),
#          labelpos = 0.5*(ymax + ymin))
# 
# df_annot <- productivity %>% group_by(class) %>% 
#               summarize(genes = n_distinct(gene_stable_id), 
#                         tx = n_distinct(transcript_stable_id)) %>% 
#               mutate(lab = paste(tx, "Tx\n", genes, "genes"))
# 
# productivity_plot <- ggplot(df_plot) +
#   geom_rect(aes(xmin=3, xmax=4, ymin=ymin, ymax=ymax, alpha = fct_inorder(productivity_flair), fill=class), color="grey30") +
#   geom_text(aes(x = 3.5, y = labelpos, label = number), nudge_x = 1.0, size=7/.pt) + 
#   coord_polar(theta = "y") + xlim(c(1.5,4.5)) +
#   geom_text(aes(x=1.5, y=0, label=lab), data=df_annot, size=8/.pt) + 
#   facet_wrap(~class, nrow=1) + 
#   theme_void(base_size = base_size) + guides(fill = "none") + 
#   scale_fill_brewer(palette="Set2") + #scale_fill_manual(values = c("#8da0cb", "#66c2a5", "#fc8d62")) +
#   scale_alpha_manual(values = c(0.05, 0.4, 0.7, 1.0), name="") +
#   theme(legend.position = "right", strip.placement = "inside", strip.text = element_text(face="bold",size = 10))

nb_exons_plot <- ggplot(annotation[rownames(dds), ], 
                        aes(group=class, y=nexon, fill=class)) + 
  geom_histogram(binwidth=1, center=0, position="dodge") + 
  scale_fill_brewer(palette="Set2", name="")  + theme_classic(base_size = base_size) + 
  ylab("number of exons") + xlab("number of isoforms") +
  theme(legend.position=c(0.7, 0.85), aspect.ratio = 1.0, legend.key.size = unit(15,"pt")) + 
  scale_y_continuous(limits=c(1,24), expand=expansion(), breaks = c(1,seq(4,24,4))) +
  scale_x_continuous(expand = expansion(mult = 0.01))

tx_length_plot <- ggplot(annotation[rownames(dds), ]) + 
  geom_density_ridges(aes(y=class, x=tx_len/1000, fill=class), scale=1.6) + 
  scale_fill_brewer(palette="Set2") + theme_ridges() + xlim(c(0,8)) + 
  theme_classic(base_size = base_size) + scale_y_discrete(expand = expansion(mult = 0.05)) +
  xlab("transcript length (knt)") + ylab("density") + theme(aspect.ratio = 1.0, legend.position = "none", axis.text.y = element_blank())

##----------read distribution of the samples-------------------##

abundance_by_class <- abundance_no_batch_effect %>% 
                  rowMeans() %>% 
                  data.frame(value = .) %>% 
                  rownames_to_column(var="transcript_id") %>% 
                  left_join(annotation[c("transcript_id", "class")]) %>%
                  mutate(class = factor(class, levels = class_names)) %>%
                  filter(!is.na(class))     # 300 tx have a tx_id but no information on ensembl, so filtered out

abundance_by_class_plot <- ggplot(abundance_by_class, aes(y=value, x=class, fill=class)) +
  geom_violin() + scale_fill_brewer(palette = "Set2") +  ylim(c(0, 15)) + 
  theme_classic(base_size = base_size) + ylab(bquote(transcript~expression~(log[2]~TPM))) + 
  xlab("") + theme(legend.position = "none", axis.ticks.x = element_blank(), axis.text.x = element_blank(), aspect.ratio = 1.0)

abundance_by_class_plot_supp <- ggplot(abundance_by_class, aes(y=2^value, x= cond, fill=class), stat=unique, alpha = 0.6) + geom_boxplot(outlier.shape=NA, show.legend = FALSE, alpha = 0.6) + scale_fill_manual(values = c("#b9d5ff", "#b1e086", "#fd9997")) + ylim(0,50) + theme_classic() + ylab("Transcript Expression (CPM)") + scale_x_discrete(labels=c("CT"="WT")) + xlab("")

##----------read dsitribution per class-------------------##

number_reads <- counts(dds) %>% rowSums() %>% aggregate(by=list(annotation[rownames(dds), "class"]), sum)
names(number_reads) <- c("class", "number_reads")

nb_of_reads_per_class <- number_reads %>%
                         mutate(fraction=number_reads/sum(number_reads),
                                ymax = cumsum(fraction),
                                ymin = c(0, head(ymax, n=-1)),
                                labelpos=0.5*(ymax + ymin),
                                class = factor(class, levels = class_names))


nb_of_reads_per_class_plot <- ggplot(nb_of_reads_per_class, aes(xmin=3, xmax=4, ymin=ymin, ymax=ymax)) + 
  geom_rect(aes(fill=class), color="grey30") +
  geom_text(x=3.5, aes(y=labelpos, label=sprintf("%1.0f%%", fraction*100)), color="white", size=7/.pt, fontface="bold") + 
  scale_fill_brewer(palette = "Set2", name="") + 
  geom_text(x=1, y=0, label="Reads mapped\n to each class", size=8/.pt) + 
  coord_polar(theta="y") + xlim(c(1,4)) +
  theme_void(base_size = base_size) + xlab("") + ylab("") + 
  theme(legend.position = "none")


###---------- Repeat content ----------###

# repeat_table <- read.table("../data/input_files/Fig1-2/transcriptome_ext.shortened.fa.out", stringsAsFactors = FALSE, header = TRUE, sep="\t", strip.white=FALSE)
# 
# repeat_table <- repeat_table %>%
#   mutate(sequence = gsub("\\.\\d+", "", sequence)) %>%
#   dplyr::rename(transcript_id=sequence) %>%
#   mutate(length = (end_in_query-begin_in_query)) %>%
#   group_by(transcript_id) %>%
#   mutate(sum_repeats = sum(length)) %>%
#   ungroup() %>%
#   left_join(., annotation, by = "transcript_id")
# 
# repeat_table$class <- factor(repeat_table$class, levels = c("Annotation", "Novel_Transcript", "Novel_gene"))
# repeat_plot <- ggplot(repeat_table, 
#                       aes(x=(sum_repeats/tx_len)*100,
#                           color=class, y=1-after_stat(y))) + 
#   stat_ecdf(geom = "step", linewidth=1) + scale_x_continuous(limits = c(0,100), expand = expansion()) + 
#   scale_y_continuous(expand = expansion()) +
#   scale_color_brewer(palette = "Set2") + ylab("isoforms with > 'x' repeat content") + 
#   theme_classic(base_size = base_size) + xlab("repeat content (%)") + 
#   theme(legend.position = "none", plot.margin = margin(r=10))
# 
# ###---------- Full TE detected ----------###
# 
# full_TE_counts <- read.table("../data/input_files/Fig1-2/full_TE_counts.txt", header = TRUE) %>% 
#   pivot_longer(!family, names_to = "class", values_to = "count") %>% 
#   group_by(family) %>% dplyr::mutate(tot_class=sum(count)) %>% ungroup() %>% 
#   dplyr::mutate(family=fct_reorder(family, dplyr::desc(tot_class))) %>%
#   mutate(family = fct_recode(family, "Long Terminal Repeat Element"="Long_Terminal_Repeat_Element"))
# 
# full_TE_counts_plot <- ggplot(full_TE_counts, aes(x=count, y=family, fill=class)) + 
#   geom_bar(stat='identity', col="black", width=.7) + 
#   geom_text(aes(x=tot_class, label=family), nudge_x = 2, size=7/.pt, hjust=0.0, vjust=0.5) + 
#   scale_fill_brewer(palette = "Set2") + theme_classic(base_size = base_size) + 
#   theme(legend.position = "none", axis.text.y = element_blank(), plot.margin = margin(r=10)) + ylab("") + 
#   xlab("number of expressed full TEs") + scale_x_continuous(expand = expansion(), limits = c(0,100)) + 
#   scale_y_discrete(labels=c("Long_Terminal_Repeat_Element"="Long Terminal \nRepeat Element"))

# Nanopore <- read.csv("../data/input_files/Fig1-2/Upset_input.csv", header=T, sep = ";")
# colnames(Nanopore) <- c("Transcript_ID", "exon skipping", "intron retention", "alt. first exon", "alt. last exon", "exon 3' end", "exon 5' end", "mut. excl. exons", "Source", "AvgExpression", "Misregulation", "Circadian")

# modify upset script to add black lines around the plots:
# trace(UpSetR:::Make_main_bar,edit=TRUE) #add in line 63, 100, 105 & 110: ', col = "black"' and change in line 74 'colour = Main_bar_data$color' into 'colour = "black"'
# trace(UpSetR:::Make_size_plot,edit=TRUE) #change in line 30 : 'colour = sbar_color' into 'colour = "black"'

suppa_files <- c("AS3" = "../results/suppa_2023-02-12/transcriptome_ext_A3_strict.ioe",
                 "AS5" = "../results/suppa_2023-02-12/transcriptome_ext_A5_strict.ioe",
                 AF = "../results/suppa_2023-02-12/transcriptome_ext_AF_strict.ioe",
                 AL = "../results/suppa_2023-02-12/transcriptome_ext_AL_strict.ioe",
                 MX = "../results/suppa_2023-02-12/transcriptome_ext_MX_strict.ioe",
                 RI = "../results/suppa_2023-02-12/transcriptome_ext_RI_strict.ioe",
                 ES = "../results/suppa_2023-02-12/transcriptome_ext_SE_strict.ioe")

expr_tx_list <- rownames(abundance_no_batch_effect)

suppa_data <- imap(suppa_files, function(f, x) {
                    read_tsv(f) %>% rowwise() %>%
                             mutate(total_transcripts = strsplit(as.character(total_transcripts), ","),
                                    alternative_transcripts = strsplit(as.character(alternative_transcripts), ","),
                                    complement = list(setdiff(unlist(total_transcripts), unlist(alternative_transcripts))),
                                    in_tx_list = any(unlist(complement) %in% expr_tx_list) & any(unlist(alternative_transcripts) %in% expr_tx_list),
                                    novel_event = ((length(complement)==1) & all(!grepl("^ENSMUST", unlist(complement)))) | ((length(alternative_transcripts) == 1) & all(!grepl("^ENSMUST", unlist(alternative_transcripts))))) %>% 
                             filter(in_tx_list) %>%
                             mutate(event_type = x,
                                    list_transcripts = case_when(
                               event_type == "MX" ~ list(total_transcripts),
                               event_type == "ES" ~ list(complement),
                               TRUE ~ list(alternative_transcripts)
                             )) %>%
                             dplyr::select(-alternative_transcripts, -complement, -total_transcripts) %>% 
                             unnest(cols=c(list_transcripts)) %>%
                             dplyr::rename(tx_id = list_transcripts) %>% 
                             mutate(event_type = x)}) %>%
              bind_rows() %>%
              dplyr::select(-seqname) %>%
              filter(tx_id %in% expr_tx_list)

summarise(suppa_data, total_genes = n_distinct(gene_id), total_tx = n_distinct(tx_id), total_events = n_distinct(event_id))

suppa_data %>% group_by(event_type) %>% summarize(event_by_type = n_distinct(event_id))

upset_data <- suppa_data %>% dplyr::select(-event_id) %>%  
              mutate(value=1) %>% 
              pivot_wider(id_cols = tx_id, names_from = event_type, values_from = value, values_fn = function(x) as.integer(length(x)>0), values_fill = 0)

suppa_data$event_type <- factor(suppa_data$event_type, levels = colnames(upset_data[,-1])[order(colSums(upset_data[,-1]))])

upset_data %>% mutate(n_tx = rowSums(across(where(is.numeric))))

Upset_plot <- upset(as.data.frame(upset_data), main.bar.color = "grey30", sets.x.label = "total number of isoforms", 
                    mainbar.y.label = "number of isoforms", text.scale = 1.1, 
                    query.legend = "top", nsets = 7, sets.bar.color = "grey50", empty.intersections = "off",
                    show.numbers = "no", point.size = 2.5, line.size = 0.9, 
                    queries = list(list(query = function(row) grepl("^ENSMUST", row["tx_id"]), 
                                        color = "#66c2a5", active = T)))

novel_event_plot <- ggplot(suppa_data %>% distinct(event_id, .keep_all = TRUE)) + 
                        stat_count(aes(x=factor(event_type), fill=novel_event), width = 0.5) + 
                        scale_fill_colorblind(name = "", breaks = c(TRUE), labels = "novel events") + 
                        theme_classic(base_size = base_size) + 
                        theme(legend.position = c(0.5, 1.0), axis.text.x = element_text(margin = margin(t=10)), 
                              axis.line.x = element_blank(), axis.ticks.x = element_blank(), 
                              aspect.ratio = 1.15, axis.title.y.right = element_text(margin = margin(l=10)), 
                              legend.key.size = unit(10, "pt")) + xlab("") +
                        ylab("number of unique AS events") + scale_y_continuous(expand = expansion(), position = "right")

unique_event_plot <- ggplot(suppa_data %>% group_by(gene_id) %>% summarize(n_unique = n_distinct(event_id))) + 
                        stat_count(aes(x=n_unique), width = 0.5) + 
                        theme_classic(base_size = base_size) + scale_x_continuous(limits = c(0.2,20), expand = expansion()) +
                        xlab("number of unique AS events") + ylab("number of genes")

sizes_plot <- ggplot(data.frame(event_type = colnames(upset_data[,-1]), counts = colSums(upset_data[,-1])) %>% mutate(event_type = factor(event_type, levels = levels(suppa_data$event_type)))) +
              geom_col(aes(x=event_type, y = counts), fill = "gray50", width = 0.5) + 
              theme_classic(base_size = base_size) + 
              scale_y_reverse(position = "right", expand=expansion()) + xlab("") + 
              ylab("number of isoforms") + 
              theme(axis.line.x = element_blank(), axis.text.x = element_blank(), 
                    axis.ticks.x = element_blank(), axis.title.y.right = element_text(margin = margin(l=10)),
                    plot.margin = margin(b=5), aspect.ratio = 1.15)



upset_plot_grob <- ((wrap_ggplot_grob(Upset_plot$Main_bar) + inset_element(unique_event_plot, 0.25, 0.4, 0.95, 0.95, ignore_tag = TRUE)) + wrap_ggplot_grob(Upset_plot$Matrix) + (novel_event_plot/sizes_plot) + 
                      plot_layout(heights = c(1,0.4), widths = c(1.0, 0.4), 
                                  design = c(area(1,1),area(2,1), area(1,2,2,2))))


##------------------------Productivity from flair colored----------------------##




### Gathering ###

# A: pipeline
# B: productivity_plot
# C: nb_of_reads_per_class_plot
# D: nb_exons_plot
# E: gene_length_plot
# F: abundance_by_class_plot
# G: repeat_plot
# H: full_TE_counts_plot
# I: Upset_plot

layout <- c(area(1,5), area(2,3,2,5), area(3, 1, 3, 5), area(4,1,5,1), area(4,2,5,5))

f1 <- wrap_elements(panel=nb_of_reads_per_class_plot) + (nb_exons_plot | tx_length_plot | abundance_by_class_plot) + 
  plot_spacer() + plot_spacer() + upset_plot_grob + #+ ((repeat_plot/full_TE_counts_plot)) wrap_elements(plot = productivity_plot) + 
  plot_layout(design = layout, widths = c(1,0.25,1,1,1), heights = c(1,0.8,1,0.8,1.0), ncol=5, nrow=5)

ggsave("../results/Figure1.pdf", plot=f1, width=10, height = 12.5)


#Fig1 <- plot_grid(NULL, NULL, NULL, nb_of_reads_per_class_plot, NULL, productivity_plot, plot_grid(nb_of_reads_per_class_plot, nb_exons_plot, gene_length_plot, labels = c('C', 'D', 'E'), ncol = 4, align = "h"), plot_grid(read_distribution_plot, repeat_plot, full_TE_counts_plot, labels = c('', 'G', 'H'), ncol = 3, align = "h"), nrow = 5, labels = c('B', '', ''))

# svg("../Manuscript_Draft/Fig1/panels.svg", width=8.5, height=7)
# Fig1
# dev.off()
