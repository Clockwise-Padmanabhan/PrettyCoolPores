


bed_on_rhythmic<-read.table(paste(dir, "/results/lists/rhy_",mod,".bed", sep=""))
On_rhy<-read.table(paste(dir, "/results/lists/on_rhy",mod,".tsv", sep=""))

gtf <- rtracklayer::import(paste(flair_path,"/transcriptome_productivity.gtf", sep="")) %>% 
  sortSeqlevels %>% sort %>% dplyr::as_tibble()

##------------ structure of gene -------------------##
interesting_transcript<- c(
 #"ENSMUST00000059115"
  #"ENSMUST00000093534"
  "ENSMUST00000118835" 
 )
gene_id<-"ENSMUSG00000045636"

position_annotation_from_dorado_on_rhy <- res_t_g_rhy %>% 
                                   dplyr::select(seqnames,start,end, strand, tx_id) 
position_annotation_from_dorado_on_dmr<- res_t_g %>% 
  dplyr::select(seqnames,start,end, strand, tx_id) 


colnames(position_annotation_from_dorado_on_rhy) <- c("seqnames","start","end", "strand","transcript_id")
colnames(position_annotation_from_dorado_on_dmr) <- c("seqnames","start","end", "strand","transcript_id")

#for (i in list){
#  print(i)
 # gene<-i
  
  transcript_list <- interesting_transcript
  
  gene_annotation_from_gtf <- gtf %>% 
    filter(!is.na(gene_id),transcript_id %in% transcript_list) %>% 
    dplyr::select(seqnames, start, end, strand, type, gene_id,gene_name , transcript_id)
  
  gene_exons <- filter(gene_annotation_from_gtf,
                       type == "exon" & transcript_id %in% transcript_list)
  
  # Ensure transcripts are factors with your custom order
  # Gene_exons <- gene_exons %>%
  # Mutate(transcript_id = factor(transcript_id, levels = custom_order))
  # Label positions: compute midpoints or start positions per transcript
  label_positions <- gene_exons %>%
    group_by(transcript_id) %>%
    summarise(
      x = mean(c(min(start), max(end))) ,  # or: x = 
      y = unique(gene_name )
    )
  
  # Plot with custom order and colors
  structure <- ggplot(gene_exons, 
                      aes(xstart = start, xend = end, y = transcript_id)) +
    geom_rangeX(height = 0.5,fill ="#887B9C") +
    # Uncomment below if you want to add CDS as black blocks
    geom_rangeX(data = filter(gene_annotation_from_gtf, type == "CDS"), height = 0.5, fill = "#CFC7C6") +
    geom_rangeX(data = position_annotation_from_dorado_on_dmr %>%
                                dplyr::filter(transcript_id %in% interesting_transcript)
                              , height = 0.8, color = "black") +
    geom_intron(data = to_intron(gene_exons, "transcript_id"),
                aes(strand = strand), 
                arrow.min.intron.length = 3000,
                size = 0.1,
    ) +
    geom_text(
      data = label_positions,
      aes(x = x, y = y, label = paste(y, ":", transcript_id, sep=" ")),
      vjust = -1,
      size = 2,
      inherit.aes = FALSE
    ) +
    # scale_y_discrete(limits = rev(custom_order)) +  # reverse so top transcript is first in custom_order
    #scale_fill_manual(values = c("PRO"= "black", NGO="#E69F00","PTC" ="#E69F00","NST"="#E69F00")) +    # Use your specific colors
    theme_minimal() +
    theme(
      text= element_text(size=8),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      legend.position = "none"
    )
  
  ggsave(paste(dir, "/results/Rplots/tx_Structures_mtus14",".png", sep=""), plot = structure, height=0.8, width=3)
}




interest<- On_rhy %>% filter(tx_name %in% interesting_transcript)


interest[is.na(interest)] <- 0

# Define a color palette (e.g., using colorRampPalette)
my_palette <- colorRampPalette(c("white", "#3B888F"))(100)

# Create breaks from 0 to 100
my_breaks <- seq(0, 100, length.out = 101)

# Plot the heatmap
p<- pheatmap::pheatmap(interest[3:8],
                   cluster_rows = FALSE,
                   cluster_cols = FALSE,
                   cellwidth = 7,
                   cellheight = 9,
                   fontsize = 10,
                   name = "Z-score",
                   #scale="row",
                   color = my_palette,
                   breaks = my_breaks)


ggsave(paste(dir, "/results/Rplots/heatmap_modified_dbp",".png", sep=""), plot = p, height=4, width=4)
