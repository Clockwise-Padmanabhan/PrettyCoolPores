library(tidyverse)
library(GenomicFeatures)
library(ggtranscript)

setwd("C:/Users/kmamgain/prettycoolPores_new/scripts")
fig_dir <- paste(getwd(), "/../Manuscript_figures_revision",Sys.Date(), sep="") #Path of directory where we want to save all the extra figures

gtf<-paste(getwd(),"/../results/FLAIR_2024-09-11/transcriptome_productivity.sorted.gtf", sep="")

table<-""

# Load list of expressed transcripts to filter later. 
expressed_list<- read.csv("../results/expr_tx_list.csv") %>% 
  pull(transcript_id) %>% 
  unique()

# ROI<-read.table(opt$input, header=TRUE) 
gtf_gr <- rtracklayer::import(gtf) %>% 
  sortSeqlevels %>% 
  sort %>% 
  dplyr::as_tibble() 


#Serpinh
GeneName="Serpinh1"
start=99001031
end=99001074
start2=99002089
end2=99002172
tx_in="ENSMUST00000207849"   
tx_all=c("ENSMUST00000207849",
         "ENSMUST00000208119")
strand="-"

gtf<- gtf_gr %>% 
  filter(gene_name %in% GeneName & 
           transcript_id %in% tx_all) # Filter for all the gene names in ROI table

plot_transcripts<-  filter(gtf, gene_name %in% GeneName
                           & transcript_id %in% tx_all)

transcript_list<- plot_transcripts$transcript_id %>% unique()

gene_annotation_from_gtf <- gtf %>% 
  filter(!is.na(gene_name)) %>%
  dplyr::select(seqnames, start, end, strand, type, gene_id, transcript_id,gene_name)


gene_exons <- filter(gene_annotation_from_gtf,
                     type == "exon" & gene_name %in% GeneName & 
                       transcript_id %in% transcript_list)

transcript_mod<- data.frame(seqnames=gene_exons$seqnames %>% unique(),
                            start= c(start, start2), 
                            end=c(end, end2),
                            strand= strand,
                            gene_id=gene_exons$gene_id %>% unique(), 
                            gene_name=GeneName %>% unique()
)

transcript_mod_expanded<-merge(transcript_mod, 
                               data.frame(transcript_id = unique(gene_exons$transcript_id)))

gene_annotation<- gene_annotation_from_gtf %>% 
  filter(!is.na(gene_id), gene_name %in% GeneName) %>%
  dplyr::select(seqnames, start, end, strand, type, gene_id, transcript_id,gene_name)

# Ensure transcripts are factors with your custom order
# Gene_exons <- gene_exons %>%
# Mutate(transcript_id = factor(transcript_id, levels = custom_order))
# Label positions: compute midpoints or start positions per transcript

label_positions <- gene_exons %>%
  group_by(transcript_id, gene_name) %>%
  summarise(
    x = mean(c(min(start), max(end))) ,  # or: x = 
    y = unique(transcript_id)
  )


# if the strand is positive, searh for the first (minimum) start and then substract between the two
if (unique(gene_exons$strand) == "+") {
  
  first_exon <- gene_exons %>%
    group_by(transcript_id) %>%
    slice_min(start, n = 1) %>%
    ungroup()
  
  exon_starts <- gene_exons %>%
    group_by(transcript_id) %>%
    slice_min(start, n = 1) %>%
    ungroup()
  
  delta_nt <- abs(diff(exon_starts$start[1:2]))
  x_mid <- mean(exon_starts$start[1:2])
  
  
# for negative strand take the largest end (as i will be the first for negative)
} else {
  
  first_exon <- gene_exons %>%
    group_by(transcript_id) %>%
    slice_max(end, n = 1) %>%
    ungroup()
  
  exon_starts <- gene_exons %>%
    group_by(transcript_id) %>%
    slice_max(end, n = 1) %>%
    ungroup()
  
  delta_nt <- abs(diff(exon_starts$end[1:2]))
  x_mid <- mean(exon_starts$end[1:2])
}

x_min <- min(first_exon$start) - 100
x_max <- max(first_exon$end) + 100

y_pos <- max(as.numeric(factor(exon_starts$transcript_id))) + 0.5



# Plot with custom order and colors
structure <- ggplot(gene_exons, 
                    aes(xstart = start, xend = end, y = transcript_id)) +
  geom_half_range(height = 0.1,fill="grey", range.orientation = "bottom")  +
  geom_half_range(data = transcript_mod_expanded ,
                  height = 0.1, 
                  color = "#6B0099",
                  range.orientation = "top",aes(y= transcript_id)) +
  # Uncomment below if you want to add CDS as black blocks
  geom_half_range(data = filter(gene_annotation, type == "CDS"), 
                  height = 0.1, fill = "#E8EDFF",range.orientation = "bottom" ) +
  geom_intron(data = to_intron(gene_exons, "transcript_id") ,
              aes(strand = strand), 
              arrow.min.intron.length = 3000,
              size = 0.05) +
  geom_text(
    data = label_positions,
    aes(x = x, y = y, label = transcript_id),
    vjust = -2,
    hjust=0.2,
    size = 2,
    inherit.aes = FALSE
  ) +
  theme_minimal() +
  #theme_void() +
  theme(
    text= element_text(size=4),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    legend.position = "none"
  ) + 
  ggtitle(label_positions$gene_name) 

zoom<-structure +
  coord_cartesian(xlim = c(x_min, x_max)) + annotate(
    "text",
    x = x_mid,
    y = y_pos,
    label = paste0(delta_nt, " nt"),
    size = 3,
    color = "black"
  )

ggsave(paste(fig_dir,"/", GeneName, "_gene.png",sep=""), 
       plot=structure, width=5, height = 2)
ggsave(paste(fig_dir,"/", GeneName, "_gene_zoom.png",sep=""), 
       plot=zoom, width=3, height = 2)


######
GeneName="Acot3"
start=99001031
end=99001074
tx_in="ENSMUST00000021653"   
tx_all=c("ENSMUST00000021653",
         "ENSMUST00000120927")
strand="+"





######
plot_gene_transcripts <- function(
    gtf_gr,
    GeneName,
    start,
    end,
    start2 = NULL,
    end2 = NULL,
    tx_all,
    strand,
    fig_dir
) {
  
  library(dplyr)
  library(ggplot2)
  
  # -----------------------
  # Filter GTF
  # -----------------------
  gtf <- gtf_gr %>%
    filter(gene_name %in% GeneName &
             transcript_id %in% tx_all)
  
  gene_annotation_from_gtf <- gtf %>%
    filter(!is.na(gene_name)) %>%
    dplyr::select(seqnames, start, end, strand, type,
                  gene_id, transcript_id, gene_name)
  
  gene_exons <- gene_annotation_from_gtf %>%
    filter(type == "exon",
           gene_name %in% GeneName,
           transcript_id %in% tx_all)
  
  # -----------------------
  # Optional custom block
  # -----------------------
  has_custom_block <- !is.null(start2) && !is.null(end2) &&
    !is.na(start2) && !is.na(end2)
  
  if (has_custom_block) {
    transcript_mod <- data.frame(
      seqnames = unique(gene_exons$seqnames),
      start = c(start, start2),
      end   = c(end, end2),
      strand = strand,
      gene_id = unique(gene_exons$gene_id),
      gene_name = GeneName
    )
    
    transcript_mod_expanded <- merge(
      transcript_mod,
      data.frame(transcript_id = unique(gene_exons$transcript_id))
    )
  } else {
    transcript_mod_expanded <- NULL
  }
  
  # -----------------------
  # CDS / gene annotation
  # -----------------------
  gene_annotation <- gene_annotation_from_gtf %>%
    filter(!is.na(gene_id), gene_name %in% GeneName) %>%
    dplyr::select(seqnames, start, end, strand, type,
                  gene_id, transcript_id, gene_name)
  
  # -----------------------
  # Label positions
  # -----------------------
  label_positions <- gene_exons %>%
    group_by(transcript_id, gene_name) %>%
    summarise(
      x = mean(c(min(start), max(end))),
      y = as.character(transcript_id),
      .groups = "drop"
    )
  
  # -----------------------
  # Strand logic
  # -----------------------
  if (strand == "+") {
    
    exon_anchor <- gene_exons %>%
      group_by(transcript_id) %>%
      slice_min(start, n = 1) %>%
      ungroup()
    
    delta_nt <- abs(diff(exon_anchor$start[1:2]))
    x_mid <- mean(exon_anchor$start[1:2])
    
  } else {
    
    exon_anchor <- gene_exons %>%
      group_by(transcript_id) %>%
      slice_max(end, n = 1) %>%
      ungroup()
    
    delta_nt <- abs(diff(exon_anchor$end[1:2]))
    x_mid <- mean(exon_anchor$end[1:2])
  }
  
  x_min <- min(exon_anchor$start) - 100
  x_max <- max(exon_anchor$end) + 100
  
  y_pos <- max(as.numeric(factor(exon_anchor$transcript_id))) + 0.5
  
  # -----------------------
  # Base plot
  # -----------------------
  p <- ggplot(
    gene_exons,
    aes(xstart = start, xend = end, y = transcript_id)
  ) +
    geom_half_range(
      height = 0.1,
      fill = "grey",
      range.orientation = "bottom"
    ) +
    
    # optional custom block
    {
      if (!is.null(transcript_mod_expanded)) {
        geom_half_range(
          data = transcript_mod_expanded,
          height = 0.1,
          color = "#6B0099",
          range.orientation = "top",
          aes(y = transcript_id)
        )
      }
    } +
    
    # CDS
    geom_half_range(
      data = filter(gene_annotation, type == "CDS"),
      height = 0.1,
      fill = "#E8EDFF",
      range.orientation = "bottom"
    ) +
    
    geom_intron(
      data = to_intron(gene_exons, "transcript_id"),
      aes(strand = strand),
      arrow.min.intron.length = 3000,
      size = 0.05
    ) +
    
    geom_text(
      data = label_positions,
      aes(x = x, y = y, label = transcript_id),
      vjust = -2,
      hjust = 0.2,
      size = 2,
      inherit.aes = FALSE
    ) +
    
    theme_minimal() +
    theme(
      text = element_text(size = 4),
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      legend.position = "none"
    ) +
    ggtitle(GeneName)
  
  # -----------------------
  # Zoom plot
  # -----------------------
  zoom <- p +
    coord_cartesian(xlim = c(x_min, x_max)) +
    annotate(
      "text",
      x = x_mid,
      y = y_pos,
      label = paste0(delta_nt, " nt"),
      size = 3,
      color = "black"
    )
  
  # -----------------------
  # Save
  # -----------------------
  ggsave(
    file.path(fig_dir, paste0(GeneName, "_gene.png")),
    plot = p,
    width = 5,
    height = 2
  )
  
  ggsave(
    file.path(fig_dir, paste0(GeneName, "_gene_zoom.png")),
    plot = zoom,
    width = 3,
    height = 2
  )
  
  return(list(
    plot = p,
    zoom = zoom,
    exons = gene_exons
  ))
}



plot_gene_transcripts(
  gtf_gr = gtf_gr,
  GeneName = "Serpinh1",
  start = 99001031,
  end = 99001074,
  start2 = 99002089,
  end2 = 99002172,
  tx_all = c("ENSMUST00000207849",
             "ENSMUST00000208119"),
  strand = "-",
  fig_dir = fig_dir
)


plot_gene_transcripts(
  gtf_gr = gtf_gr,
  GeneName = "Acot3",
  start = 84099500,
  end = 84100247,
  tx_all = c("ENSMUST00000021653",
             "ENSMUST00000120927"),
  strand = "+",
  fig_dir = fig_dir
)
