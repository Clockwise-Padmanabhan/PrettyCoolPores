# Scripts without relying on biomart and downloading data from ENSEMBL 108 archive ###

options(timeout = 3600)
cache_dir <- "../data/ensembl108"
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
rds <- file.path(cache_dir, "biomart_annotation_ensembl108.rds")
base_url <- "https://ftp.ensembl.org/pub/release-108/mysql/ensembl_mart_108"

read_dump <- function(table, width, columns) {
  file <- paste0("mmusculus_gene_ensembl__", table, ".txt.gz")
  path <- file.path(cache_dir, file)
  if (!file.exists(path)) {
    tmp <- tempfile(tmpdir = cache_dir)
    on.exit(unlink(tmp), add = TRUE)
    status <- download.file(paste0(base_url, "/", file), tmp, mode = "wb")
    if (status != 0L || !file.rename(tmp, path)) stop("Download failed: ", file)
  }

  types <- rep("NULL", width)
  types[columns] <- "character"
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  x <- read.delim(
    con, header = FALSE, quote = "", fill = FALSE,
    na.strings = c("", "\\N"), colClasses = types
  )
  names(x) <- names(columns)
  x
}

if (!file.exists(rds)) {
  tx <- read_dump("transcript__main", 280, c(
    gene_key = 1, transcript_biotype = 7, gene_id = 10, transcript_id = 33
  ))
  mgi <- read_dump("ox_mgi__dm", 4, c(gene_key = 1, mgi_symbol = 3))
  eg <- read_dump("ox_entrezgene__dm", 4, c(gene_key = 1, entrezgene_id = 4))

  mgi <- mgi[!is.na(mgi$mgi_symbol), ]
  eg <- eg[!is.na(eg$entrezgene_id), ]
  
  mart <- data.frame(
    transcript_id = tx$transcript_id,
    gene_id = tx$gene_id,
    mgi_symbol = mgi$mgi_symbol[match(tx$gene_key, mgi$gene_key)],
    entrezgene_id = as.integer(eg$entrezgene_id[match(tx$gene_key, eg$gene_key)]),
    transcript_biotype = tx$transcript_biotype
  )
  stopifnot(nrow(mart) == 149482L, !anyNA(mart$transcript_id),
            !anyDuplicated(mart$transcript_id))
  saveRDS(mart, rds, compress = "bzip2")
} else {
  mart <- readRDS(rds)
}

stable_id <- function(x) sub("^(ENSMUS[GT][0-9]+)\\.[0-9]+$", "\\1", x)
tx_row <- match(stable_id(annotation$transcript_id), mart$transcript_id)
ref_gene <- mart$gene_id[tx_row]
missing_gene <- is.na(annotation$gene_id) | annotation$gene_id %in% c("", "character(0)")
annotation$gene_id[missing_gene] <- ref_gene[missing_gene]

gene_key <- stable_id(annotation$gene_id)
conflict <- !is.na(ref_gene) & !is.na(gene_key) & gene_key != ref_gene
if (any(conflict)) warning(sum(conflict), " transcript rows have a different FLAIR gene ID.")
tx_row[conflict] <- NA_integer_

annotation$transcript_biotype <- mart$transcript_biotype[tx_row]
annotation$entrezgene_id <- mart$entrezgene_id[tx_row]
has_symbol <- which(!is.na(mart$mgi_symbol) & nzchar(mart$mgi_symbol))
annotation$mgi_symbol <- mart$mgi_symbol[has_symbol][
  match(gene_key, mart$gene_id[has_symbol])
]
annotation$class <- ifelse(
  grepl("^ENS", annotation$transcript_id), "Annotated",
  ifelse(grepl("ENS", annotation$gene_id), "Novel-Annotated", "Novel-Novel")
)

gene_annot <- unique(data.frame(
  geneID = annotation$gene_id,
  mgi_symbol = annotation$mgi_symbol
))

go_rds <- file.path(cache_dir, "go_ensembl108.rds")
go_columns <- c("go_id", "go_term", "go_namespace", "go_evidence")

if (file.exists(go_rds)) {
  go_reference <- readRDS(go_rds)
} else {
  tx_keys <- read_dump("transcript__main", 280, c(
    gene_id = 10, transcript_key = 13, transcript_id = 33
  ))
  go <- read_dump("ontology_go__dm", 7, c(
    go_namespace = 2, go_evidence = 4, go_term = 5,
    transcript_key = 6, go_id = 7
  ))
  go <- go[grepl("^GO:[0-9]{7}$", go$go_id), ]
  idx <- match(go$transcript_key, tx_keys$transcript_key)
  stopifnot(nrow(go) > 0L, !anyNA(idx))
  
  go_reference <- unique(data.frame(
    transcript_id = tx_keys$transcript_id[idx],
    gene_id = tx_keys$gene_id[idx],
    go[go_columns]
  ))
  saveRDS(go_reference, go_rds)
}

transcript_go <- merge(
  unique(data.frame(
    transcript_id = annotation$transcript_id,
    ensembl_id = stable_id(annotation$transcript_id)
  )),
  go_reference[c("transcript_id", go_columns)],
  by.x = "ensembl_id", by.y = "transcript_id", sort = FALSE
)
transcript_go <- transcript_go[c("transcript_id", go_columns)]

gene_go <- merge(
  unique(data.frame(
    gene_id = annotation$gene_id,
    ensembl_id = stable_id(annotation$gene_id)
  )),
  unique(go_reference[c("gene_id", go_columns)]),
  by.x = "ensembl_id", by.y = "gene_id", sort = FALSE
)
gene_go <- gene_go[c("gene_id", go_columns)]