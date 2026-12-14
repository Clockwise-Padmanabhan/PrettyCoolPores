library(tidyverse)
library(circular)

setwd("C:/Users/kmamgain/prettycoolPores_new/scripts")
fig_dir <- paste(getwd(), "/../Manuscript_figures_revision",Sys.Date(), sep="") #Path of directory where we want to save all the extra figures
list_dir<- "../results/lists"

fdr_cutoff <- 0.05
base_size<-8
retrieve_from_biomart <- FALSE

# Load the table of circadian analyis of transcripts 
circadian_analysis<-read.table(paste(list_dir, "/circadian_analysis.txt", sep=""), header=TRUE)

# keep genes with atleast one transcript circadian 
circadian_analysis <- circadian_analysis %>% 
  filter(gene < fdr_cutoff)

#print(nrow(circadian_analysis))
#print(unique(circadian_analysis$gene_id) %>% nrow())
#print(unique(circadian_analysis$transcript_id)) %>% nrow()


#n_gene_total<- circadian_analysis %>% group_by(gene_id) %>% mutate(n_tx = n()) %>% filter(gene<fdr_cutoff) %>% pull(gene_id) %>% unique %>% length()
#n_tx <- circadian_analysis %>% group_by(gene_id) %>% mutate(n_tx = n()) %>% filter(transcript<fdr_cutoff) %>% pull(transcript_id) %>% length()
#n_tx_all_genes <- circadian_analysis %>% group_by(gene_id) %>% mutate(n_tx = n()) %>% filter(gene<fdr_cutoff) %>% pull(transcript_id) %>% length()
#n_tx_all_genes <- circadian_analysis %>% group_by(gene_id) %>% mutate(n_tx = n()) %>% filter(transcript<fdr_cutoff) %>% pull(transcript_id) %>% length()

# summarise by gene_id to see number of transcripts, number of sig
gene_summary <- circadian_analysis %>%
  mutate(sig = transcript < fdr_cutoff) %>%
  group_by(gene_id) %>%
  summarise(
    n_tx = n(), # total transcripts
    n_sig = sum(sig), #total number of significant transcripts
    all_sig = all(sig),
    sd_phase = sd(phase, na.rm = TRUE), # normal standard deviation
    sd_cir = as.numeric(sd.circular(circular(phase, units="hours"))), # Standard deviation for circular
    sd_amp = sd(amp, na.rm = TRUE), # normal standard deviation
    ) 

# 
gene_summary <- gene_summary %>% filter(n_sig > 0)

# Plot histogram of number of transcripts  per gene
Plot1<-ggplot(gene_summary, aes(x = n_tx)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black") +
  theme_classic() +
  xlab("# transcripts per gene") +
  ylab("# of genes") #+
  
  #xlim(c(0,max(gene_summary$n_tx)))

# Take only the genes with more than one transcript
gene_summary_mt1<- gene_summary %>% 
  filter(n_tx >1)


plot_df <- gene_summary_mt1 %>%
  dplyr::count(all_sig)

# Plot showing genes that have more than 1 tx with all transcript rhythmic vs not all transcripts rhythmic 
plot_2<- ggplot(plot_df, aes(x = all_sig, y = n, fill = all_sig)) +
  geom_bar(stat = "identity") +
  theme_classic() +
  xlab("tx sig") +
  ylab("# genes") +
  scale_x_discrete(labels = c("FALSE" = "Not all sig", "TRUE" = "All sig")) +
  guides(fill = "none")

# filter genes with not all transcripts sig
not_all_sig<- gene_summary_mt1 %>% filter(all_sig == FALSE)

  
plot_3_linear_sd<-ggplot(not_all_sig %>%
         filter(is.finite(sd_phase)), aes(x = sd_phase)) +
  geom_histogram(bins = 40) + 
  theme_classic()+
  xlab("phase sd")+
  xlim(c(0,20))

# circular standard deviation of phase
plot4_circular_sd_notall<-ggplot(not_all_sig %>%
         filter(is.finite(sd_cir)), aes(x = sd_cir)) + 
  geom_histogram(bins= 500) + 
  theme_classic() +
  xlab("phase sd circular")+
  xlim(c(0,20))

# circular standard deviation of phase no limit
plot4_circular_sd_free_notall<-ggplot(not_all_sig %>%
                            filter(is.finite(sd_cir)), aes(x = sd_cir)) + 
  geom_histogram() + 
  theme_classic() +
  xlab("phase sd circular")


## for the amplitude
plot_sd_amp_not_all_sig<-ggplot(not_all_sig %>%
                            filter(is.finite(sd_amp)), aes(x = sd_amp)) + 
  geom_histogram(bins= 40) + 
  #xlim(0,20)+
  theme_classic() +
  xlab("amp sd") 

# For the genes for which all transcripts are cycling
all_sig<- gene_summary_mt1 %>% 
  filter(all_sig == TRUE) # filter the ones where all are significant.

plot_5_linear_sd<-ggplot(all_sig %>%
                           filter(is.finite(sd_phase)), aes(x = sd_phase)) +
  geom_histogram(bins = 40) + 
  theme_classic()+
  xlab("phase sd")+
  xlim(c(0,20))

# circular standard deviation
plot6_circular_sd_all<-ggplot(all_sig %>%
                            filter(is.finite(sd_cir)), aes(x = sd_cir)) + 
  geom_histogram(bins=500) + 
  theme_classic() +
  xlab("phase sd circular") +
  xlim(c(0,20))

# circular standard deviation
plot6_circular_sd_all_free<-ggplot(all_sig %>%
                              filter(is.finite(sd_cir)), aes(x = sd_cir)) + 
  geom_histogram() + 
  theme_classic() +
  xlab("phase sd circular") #+
  #xlim(c(0,20))  
  
#circular standard deviation of amplitude  
plot_sd_amp_all_sig<-ggplot(all_sig %>%
                            filter(is.finite(sd_amp)), aes(x = sd_amp)) + 
  geom_histogram(bins= 40) + 
  #xlim(0,20)+
  theme_classic() +
  xlab("amp sd") 

ggsave(paste(fig_dir, "/circ_plot1.svg", sep=""), plot=Plot1, width=2, height = 2)
ggsave(paste(fig_dir, "/circ_plot2.svg", sep=""), plot=plot_2, width=2, height = 2)
ggsave(paste(fig_dir, "/circ_plot3.svg", sep=""), plot=plot_3_linear_sd, width=2, height = 2)
ggsave(paste(fig_dir, "/circ_plot4_notall.svg", sep=""), plot=plot4_circular_sd_notall, width=2, height = 2)
ggsave(paste(fig_dir, "/circ_plot5.svg", sep=""), plot=plot_5_linear_sd, width=2, height = 2)
ggsave(paste(fig_dir, "/circ_plot6_all_sd.svg", sep=""), plot=plot6_circular_sd_all, width=2, height = 2)
ggsave(paste(fig_dir, "/circ_plot_Notall_free.svg", sep=""), plot=plot4_circular_sd_free_notall, width=2, height = 2)
ggsave(paste(fig_dir, "/circ_plot6_all_sd_Free.svg", sep=""), plot=plot6_circular_sd_all_free, width=2, height = 2)

#circadian_analysis %>% 
#  filter(gene_id %in% gene_summary_mt1$gene_id &&
#           gene_id %in% (gene_summary %>% filter(all_sig)== FALSE %>% pull(gene_id)) ) %>%
#  group_by(gene_id) %>% 
#  summarise(
#    sd_phase = sd(phase, na.rm = TRUE), # normal standard deviation
#    sd_cir = as.numeric(sd.circular(circular(phase, units="hours"))) # Standard deviation for circular
#  )
#sd <- diff %>%
#filter(gene < fdr_cutoff) %>%   # Filter genes that have atelast one transcript significantly rhythmic
#  group_by(gene_id) %>% 
#  summarise(
#    sd_phase = sd(phase, na.rm = TRUE), # normal standard deviation
#    sd_cir = as.numeric(sd.circular(circular(phase, units="hours"))) # Standard deviation for circular
#  )
