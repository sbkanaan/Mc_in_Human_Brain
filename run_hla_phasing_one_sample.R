
project_root <- paste0(
  "/fh/fast/nelson_l/Brain_SeqData/",
  "Weinstein_Nelson_BrainMMc/",
  "Hum_Prefrontal_gest_adult_cellector"
)

manifest_file <- file.path(
  project_root,
  "split_bams",
  "Mc_positive_samples_manifest.tsv"
)

manifest <- data.table::fread(
  manifest_file,
  data.table = TRUE
)

### Haplotype phasing HLA from BAMs:
suppressPackageStartupMessages({
  library(Rsamtools)
  library(rtracklayer)
  library(GenomicRanges)
  library(Biostrings)
  library(DECIPHER)
  library(igraph)
  library(GenomicAlignments)
  library(IRanges)
  library(cluster)
})

# # locate the gtf we are going to use, do this once:
# # first in bash do this: sort -k1,1 -k4,4n gencode.v36.annotation.gtf > gencode.v36.annotation.sorted.gtf
# gtf_in <- "/fh/fast/furlan_s/grp/refs/GRCh38/gencode.v36.annotation.sorted.gtf"
# gtf_gz <- sub("\\.gtf$", ".gtf.gz", gtf_in)
# 
# if (!file.exists(gtf_gz)) {
#   Rsamtools::bgzip(gtf_in, dest = gtf_gz, overwrite = FALSE)
# }
# if (!file.exists(paste0(gtf_gz, ".tbi"))) {
#   Rsamtools::indexTabix(gtf_gz, format = "gff")
# }

gtf <- paste0("/fh/fast/furlan_s/grp/refs/GRCh38/", "gencode.v36.annotation.sorted.gtf.gz")
hla_region <- GenomicRanges::GRanges(
  seqnames = "chr6",
  ranges = IRanges::IRanges(
    start = 20e6,
    end   = 40e6
  )
)

hla_ann <- rtracklayer::import(
  gtf,
  which = hla_region
)

unique(hla_ann$gene_name)[
  grepl(
    "HLA|MICA|MICB|TAP|HFE",
    unique(hla_ann$gene_name)
  )
]

#### Select one manifest row from the SLURM array task ####

args <- commandArgs(trailingOnly = TRUE)
task_id_text <- if (length(args)) args[[1]] else Sys.getenv("SLURM_ARRAY_TASK_ID")
task_id <- suppressWarnings(as.integer(task_id_text))

if (is.na(task_id) || task_id < 1L || task_id > nrow(manifest)) {
  stop(
    "Invalid task ID: ", task_id_text,
    ". Expected an integer from 1 to ", nrow(manifest), "."
  )
}

specimen_row <- manifest[task_id]
samp <- specimen_row$xref[[1]]
bam_host <- specimen_row$host_bam[[1]]
bam_mc <- specimen_row$Mc_bam[[1]]

if (!file.exists(bam_host)) {
  stop("Host BAM not found: ", bam_host)
}

if (!file.exists(bam_mc)) {
  stop("Mc BAM not found: ", bam_mc)
}

output_dir <- file.path(project_root, "hla_haplo_phasing")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

rds_file <- file.path(
  output_dir,
  paste0(samp, "_hla_haplo_phasing_attempt.RDS")
)

summary_file <- file.path(
  output_dir,
  paste0(samp, "_hla_haplo_phasing_summary.tsv")
)

overwrite <- identical(Sys.getenv("OVERWRITE"), "1")

if (file.exists(rds_file) && !overwrite) {
  message("Output already exists; skipping ", samp, ": ", rds_file)
  quit(save = "no", status = 0)
}

message("============================================================")
message("Task ID  : ", task_id)
message("Sample   : ", samp)
message("Host BAM : ", bam_host)
message("Mc BAM   : ", bam_mc)
message("Output   : ", rds_file)
message("============================================================")


#### Run the haplotype phasing algorithm ####

phase_hla_haplotypes <- function(
  genes = NULL, ann, bam_host, bam_mc, hla_gene_map = NULL,
  window_size = 300L, step_size = 150L, exonic_only = FALSE,
  min_host_reads = 5L, min_Mc_reads = 1L, top_n = 10L,
  host_k_max = 6L, Mc_k_max = 6L,     # max number of haplotypes to try
  host_min_cov = 5L, Mc_min_cov = 2L, # for informative positions, a pos must be covered by at least this many reads
  host_min_maf = 0, Mc_min_maf = 0,   # minor AF thershold for choosing informative pos
  min_overlap = 5L,  #min number of informative SNPs a read must overlap to be used
  n_start = 30L,     #random restarts for clustering (different initial seed reads), higher=more stable but slower
  max_iter = 50L,
  host_min_reads_frac = 0.10, Mc_min_reads_frac = 0.10, # Remove haplotypes with support below that threshold 
  host_top_n = 2L, Mc_top_n = 2L,
  require_clean_comparison = FALSE, verbose = TRUE
) {
  #### Setup and small utilities ####
  start_time <- Sys.time()
  req <- c("data.table","Rsamtools","GenomicRanges","IRanges","GenomeInfoDb","S4Vectors","GenomicAlignments")
  miss <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("Missing packages: ", paste(miss, collapse = ", "))
  if (is.null(hla_gene_map)) {
    hla_gene_map <- c(HFE="HFE", F="HLA-F", G="HLA-G", H="HLA-H", A="HLA-A", Y="HLA-Y", E="HLA-E", C="HLA-C", B="HLA-B",
                      MICA="MICA", MICB="MICB", DRA="HLA-DRA", DRB9="HLA-DRB9", DRB3="HLA-DRB3", DRB4="HLA-DRB4",
                      DRB5="HLA-DRB5", DRB1="HLA-DRB1", DQA1="HLA-DQA1", DQB1="HLA-DQB1", DQA2="HLA-DQA2",
                      DQB2="HLA-DQB2", DOB="HLA-DOB", TAP2="TAP2", TAP1="TAP1", Z="HLA-Z", DMB="HLA-DMB",
                      DMA="HLA-DMA", DOA="HLA-DOA", DPA1="HLA-DPA1", DPB1="HLA-DPB1", DPA2="HLA-DPA2", DPB2="HLA-DPB2")
  }
  if (is.null(genes)) genes <- names(hla_gene_map)
  msg <- function(...) if (isTRUE(verbose)) message(...)
  `%||%` <- function(a, b) if (is.null(a)) b else a
  # to create a correctly structured empty read/base table
  empty_long <- function() data.table::data.table(read_id = character(), pos = numeric(), base = character())
  # Create a correctly structured empty haplotype-comparison table
  empty_cmp <- function() data.table::data.table(
    Mc_hap=character(), 
    host_hap=character(), 
    n_shared_sites=integer(), 
    n_mismatch=integer(), 
    mismatch_rate=numeric()
  )
  # Harmonize chromosome names such as "6" versus "chr6"
  pick_chr_style <- function(chr, seqlevs) {if (chr %in% seqlevs) return(chr)
    if (paste0("chr", chr) %in% seqlevs) return(paste0("chr", chr))
    chr2 <- sub("^chr", "", chr)
    if (chr2 %in% seqlevs) return(chr2)
    chr}
  #### Transcript scanning and BAM extraction ####
  #Divide a transcript’s genomic span into overlapping windows, including a final window covering the transcript end
  make_sliding_windows <- function(span_start, span_end, window_size = 300L, step_size = 150L) {
    span_start <- as.integer(span_start)
    span_end <- as.integer(span_end)
    window_size <- as.integer(window_size)
    step_size <- as.integer(step_size)
    if (span_end < span_start) stop("span_end must be >= span_start.")
    if (window_size < 1L) stop("window_size must be >= 1.")
    if (step_size < 1L) stop("step_size must be >= 1.")
    if ((span_end - span_start + 1L) <= window_size) {
      return(data.table::data.table(window_id=1L, start=span_start, end=span_end))
    }
    last_full_start <- span_end - window_size + 1L
    starts <- seq.int(span_start, last_full_start, by = step_size)
    if (utils::tail(starts, 1L) != last_full_start) starts <- c(starts, last_full_start)
    starts <- sort(unique(starts))
    data.table::data.table(window_id=seq_along(starts), start=starts, end=pmin(starts + window_size - 1L, span_end))
  }
  # Optionally remove aligned bases that fall outside the chosen transcript’s exons:
  filter_long_to_exons <- function(long_df, chr, exons_gr) {
    if (!nrow(long_df)) return(long_df)
    qgr <- GenomicRanges::GRanges(seqnames = chr, ranges = IRanges::IRanges(floor(long_df$pos), floor(long_df$pos)))
    long_df[GenomicRanges::countOverlaps(qgr, exons_gr) > 0, , drop = FALSE]
  }
  # Convert one-base-per-row data into a read-by-genomic-position sequence matrix:
  long_to_wide <- function(long_df) {
    if (!nrow(long_df)) return(data.frame())
    reads <- unique(long_df$read_id)
    pos <- sort(unique(long_df$pos))
    pos_lab <- ifelse(
      abs(pos - round(pos)) < 1e-9, 
      as.character(as.integer(pos)), 
      sprintf("%d.%03d", floor(pos), round((pos - floor(pos)) * 1000))
    )
    m <- matrix(NA_character_, nrow=length(reads), ncol=length(pos), dimnames=list(reads, pos_lab))
    m[cbind(match(long_df$read_id, reads), match(long_df$pos, pos))] <- long_df$base
    as.data.frame(m, stringsAsFactors = FALSE)
  }
  # Parse BAM alignments and CIGAR strings into aligned bases, deletions, and optionally insertions at ref coordinates
  bam_to_long_bases <- function(bam, param, win_start, win_end, include_insertions = TRUE, deletion_char = "-") {
    sb <- Rsamtools::scanBam(bam, param = param)[[1]]
    n <- length(sb$qname)
    if (!n) return(empty_long())
    out <- vector("list", n)
    for (i in seq_len(n)) {
      qname <- sb$qname[i]
      ref0 <- sb$pos[i]
      cigar <- sb$cigar[i]
      if (is.na(ref0) || is.na(cigar) || cigar == "*" || is.na(sb$seq[i])) next
      read_bases <- strsplit(as.character(sb$seq[i]), "", fixed = TRUE)[[1]]
      ops <- GenomicAlignments::explodeCigarOps(cigar)[[1]]
      lens <- GenomicAlignments::explodeCigarOpLengths(cigar)[[1]]
      ref <- as.integer(ref0)
      q <- 1L
      pos_vec <- numeric(0)
      base_vec <- character(0)
      for (j in seq_along(ops)) {
        op <- ops[j]
        L <- lens[j]
        if (!L) next
        if (op %in% c("M","=","X")) {rp <- ref + seq_len(L) - 1L
        qp <- q + seq_len(L) - 1L
        pos_vec <- c(pos_vec, rp)
        base_vec <- c(base_vec, read_bases[qp])
        ref <- ref + L
        q <- q + L
        } else if (op == "I") {if (include_insertions) {anchor <- ref - 1L
        pos_vec <- c(pos_vec, anchor + seq_len(L) / 1000)
        base_vec <- c(base_vec, read_bases[q + seq_len(L) - 1L])}
          q <- q + L
        } else if (op == "D") {rp <- ref + seq_len(L) - 1L
        pos_vec <- c(pos_vec, rp)
        base_vec <- c(base_vec, rep(deletion_char, L))
        ref <- ref + L
        } else if (op == "N") ref <- ref + L else if (op == "S") q <- q + L
      }
      keep <- floor(pos_vec) >= win_start & floor(pos_vec) <= win_end
      if (any(keep)) out[[i]] <- data.table::data.table(read_id=qname, pos=pos_vec[keep], base=base_vec[keep])
    }
    out <- out[!vapply(out, is.null, logical(1))]
    if (!length(out)) empty_long() else data.table::rbindlist(out)
  }
  # Choose highest-priority transcript using MANE, canonical, protein-coding, APPRIS, basic, and exon-length criteria
  pick_best_transcript_for_gene <- function(ann, gene_name) {
    ex <- ann[ann$type == "exon" & ann$gene_name == gene_name]
    if (!length(ex)) stop("No exons found for gene: ", gene_name)
    if (!"transcript_id" %in% names(S4Vectors::mcols(ex))) stop("No transcript_id field for gene: ", gene_name)
    tx <- ann[ann$type == "transcript" & ann$gene_name == gene_name]
    tags_to_chr <- function(z) {if (!length(z)) return(character(0))
      if (inherits(z, "CharacterList")) return(as.character(unlist(z)))
      as.character(z[!is.na(z)])}
    tx_ids <- unique(ex$transcript_id)
    score_tbl <- do.call(rbind, lapply(tx_ids, function(tid) {
      exi <- ex[ex$transcript_id == tid]
      txi <- tx[tx$transcript_id == tid]
      tags <- if (length(txi)) tags_to_chr(txi$tag) else tags_to_chr(exi$tag)
      ttype <- if (length(txi) && "transcript_type" %in% names(S4Vectors::mcols(txi))) {
        txi$transcript_type[1]
      } else if ("transcript_type" %in% names(S4Vectors::mcols(exi))) {
        exi$transcript_type[1]
      } else NA_character_
      mane <- any(tags == "MANE_Select")
      canonical <- any(tags == "Ensembl_canonical")
      appris <- any(startsWith(tags, "appris_principal"))
      basic <- any(tags == "basic")
      protcod <- identical(ttype, "protein_coding")
      exlen <- sum(IRanges::width(GenomicRanges::reduce(exi)))
      data.frame(
        transcript_id=tid, 
        score=1e6*mane + 1e5*canonical + 1e4*protcod + 1e3*appris + 1e2*basic + exlen,
        mane=mane, 
        canonical=canonical, 
        protcod=protcod, 
        appris=appris, 
        basic=basic, 
        exon_len=exlen, 
        stringsAsFactors=FALSE
      )
    }))
    best_id <- score_tbl$transcript_id[which.max(score_tbl$score)]
    best_ex <- ex[ex$transcript_id == best_id]
    list(gene_name=gene_name, transcript_id=best_id, strand=unique(as.character(GenomicRanges::strand(best_ex))),
         exons=GenomicRanges::reduce(best_ex), scores=score_tbl)
  }
  # Extract all aligned bases across the selected transcript’s full genomic span from one BAM:
  extract_gene_span_long <- function(bam, tx_exons, exonic_only = FALSE) {
    if (!length(tx_exons)) stop("tx_exons is empty.")
    bam_targets <- names(Rsamtools::scanBamHeader(bam)[[1]]$targets)
    chr0 <- as.character(GenomicRanges::seqnames(tx_exons)[1])
    chr_bam <- pick_chr_style(chr0, bam_targets)
    if (!chr_bam %in% bam_targets) stop("Chromosome '", chr_bam, "' not found in BAM header.")
    tx_exons_bam <- tx_exons
    if (!identical(chr0, chr_bam)) {
      tx_exons_bam <- GenomeInfoDb::renameSeqlevels(tx_exons_bam, stats::setNames(chr_bam, chr0))
    }
    span_start <- min(GenomicRanges::start(tx_exons_bam))
    span_end <- max(GenomicRanges::end(tx_exons_bam))
    query_gr <- GenomicRanges::GRanges(seqnames=chr_bam, ranges=IRanges::IRanges(start=span_start, end=span_end))
    flag <- Rsamtools::scanBamFlag(isUnmappedQuery=FALSE, isSecondaryAlignment=FALSE, isSupplementaryAlignment=FALSE)
    param <- Rsamtools::ScanBamParam(which=query_gr, what=c("qname","pos","strand","seq","cigar","flag"), flag=flag)
    long <- bam_to_long_bases(bam=bam, param=param, win_start=span_start, win_end=span_end, include_insertions=TRUE)
    if (isTRUE(exonic_only) && nrow(long)) long <- filter_long_to_exons(long_df=long, chr=chr_bam, exons_gr=tx_exons_bam)
    list(long=long, chr=chr_bam, span_start=span_start, span_end=span_end)
  }
  # Subset the extracted bases to one window and creates its read-by-position matrix
  long_to_window_matrix <- function(long_df, win_start, win_end) {
    if (!nrow(long_df)) return(data.frame())
    x <- long_df[floor(long_df$pos) >= win_start & floor(long_df$pos) <= win_end, , drop=FALSE]
    if (!nrow(x)) data.frame() else long_to_wide(x)
  }
  # Extract host and Mc reads once, evaluate every sliding window, record read/base coverage for each window
  scan_one_hla_gene <- function(gene_short) {
    gene_name <- unname(hla_gene_map[gene_short])
    if (is.na(gene_name)) stop("No gene mapping for: ", gene_short)
    msg("\n============================================================\n", 
        gene_short, " / ", gene_name, 
        "\n============================================================")
    tx <- pick_best_transcript_for_gene(ann=ann, gene_name=gene_name)
    msg("Transcript : ", tx$transcript_id)
    msg("Strand     : ", tx$strand)
    msg("Extracting full host transcript span ...")
    host_span <- extract_gene_span_long(bam=bam_host, tx_exons=tx$exons, exonic_only=exonic_only)
    msg("Extracting full Mc transcript span ...")
    Mc_span <- extract_gene_span_long(bam=bam_mc, tx_exons=tx$exons, exonic_only=exonic_only)
    span_start <- host_span$span_start
    span_end <- host_span$span_end
    msg("Transcript span : ", span_start, "-", span_end)
    msg("Host reads      : ", data.table::uniqueN(host_span$long$read_id))
    msg("Mc reads        : ", data.table::uniqueN(Mc_span$long$read_id))
    windows <- make_sliding_windows(span_start, span_end, window_size, step_size)
    windows[, `:=`(gene_short=gene_short, gene_name=gene_name)]
    window_summary <- data.table::rbindlist(lapply(seq_len(nrow(windows)), function(i) {
      ws <- windows$start[i]
      we <- windows$end[i]
      hk <- floor(host_span$long$pos) >= ws & floor(host_span$long$pos) <= we
      mk <- floor(Mc_span$long$pos) >= ws & floor(Mc_span$long$pos) <= we
      data.table::data.table(window_id=windows$window_id[i], start=ws, end=we,
                             host_reads=data.table::uniqueN(host_span$long$read_id[hk]),
                             Mc_reads=data.table::uniqueN(Mc_span$long$read_id[mk]),
                             host_base_observations=sum(hk), Mc_base_observations=sum(mk))
    }))
    window_summary[, `:=`(gene_short=gene_short, gene_name=gene_name)]
    list(
      gene_short=gene_short, gene_name=gene_name, transcript_id=tx$transcript_id, 
      strand=tx$strand, tx_exons=tx$exons,
      span_start=span_start, span_end=span_end, host_long=host_span$long, 
      Mc_long=Mc_span$long, windows=windows, 
      window_summary=window_summary, status="scanned"
    )
  }
  #### Informative-position selection and haplotype inference ####
  # Retain positions meeting minimum coverage and minor-allele-frequency thresholds
  pick_informative_sites <- function(df, min_cov = 50, min_maf = 0.05, ignore_deletions = TRUE) {
    keep_base <- function(x) {ok <- !is.na(x)
    if (ignore_deletions) ok <- ok & x != "-"
    x[ok]}
    cov <- apply(df, 2, function(col) length(keep_base(col)))
    maf <- apply(df, 2, function(col) {x <- keep_base(col)
    if (length(x) < 2) return(NA_real_)
    tab <- sort(table(x), decreasing=TRUE)
    if (length(tab) < 2) return(0)
    as.numeric(tab[2] / sum(tab))})
    list(pos=colnames(df)[cov >= min_cov & !is.na(maf) & maf >= min_maf], cov=cov, maf=maf)
  }
  # Return the most common nonmissing base at one position within a read cluster.
  mode_base <- function(x) {x <- x[!is.na(x) & x != "-"]
  if (!length(x)) NA_character_ else names(which.max(table(x)))}
  read_vs_hap <- function(r, h, min_overlap = 10L) {
    ok <- !is.na(r) & !is.na(h) & r != "-" & h != "-"
    n <- sum(ok)
    if (n < min_overlap) c(rate=NA_real_, n=n) else c(rate=sum(r[ok] != h[ok]) / n, n=n)
  }
  # Iteratively assign reads to haplotypes, update each haplotype by base-wise modes, keep the best random initialization
  kmodes_hap <- function(df_snps, k = 2L, n_start = 20L, max_iter = 50L, min_overlap = 5L, seed = 1L) {
    set.seed(seed)
    X <- as.matrix(df_snps)
    n <- nrow(X)
    seed_pool <- which(rowSums(!is.na(X) & X != "-") >= min_overlap)
    if (length(seed_pool) < k) stop("Not enough reads with min_overlap to seed clustering.")
    best <- NULL
    best_obj <- Inf
    for (s in seq_len(n_start)) {
      H <- X[sample(seed_pool, k), , drop=FALSE]
      cl <- rep(NA_integer_, n)
      obj <- Inf
      for (it in seq_len(max_iter)) {
        rates <- sapply(seq_len(k), function(j) apply(X, 1, function(r) read_vs_hap(r, H[j, ], min_overlap)["rate"]))
        if (k == 1L) rates <- matrix(rates, ncol=1)
        cl_new <- apply(rates, 1, function(v) if (all(is.na(v))) NA_integer_ else which.min(v))
        if (identical(cl_new, cl)) break
        cl <- cl_new
        for (j in seq_len(k)) {idx <- which(cl == j)
        H[j, ] <- if (!length(idx)) X[sample(seed_pool, 1), ] else apply(X[idx, , drop=FALSE], 2, mode_base)}
        valid_idx <- which(!is.na(cl) & cl >= 1L & cl <= nrow(H)) # Calculate the objective only for valid cluster assignments
        if (!length(valid_idx)) {
          obj <- Inf
        } else {
          obj <- sum(vapply(valid_idx,function(i) {
            cl_i <- as.integer(cl[i])
            rvh <- read_vs_hap(X[i, ], H[cl_i, , drop = TRUE], min_overlap)
            if (is.na(rvh["rate"])) return(0)
            rvh["rate"] * rvh["n"]
          }, numeric(1)))
        }
      }
      if (obj < best_obj) {best_obj <- obj
      best <- list(cl=cl, H=H, objective=obj)}
    }
    scores <- sapply(seq_len(k), function(j) apply(X, 1, function(r) read_vs_hap(r, best$H[j, ], min_overlap)["rate"]))
    if (k == 1L) scores <- matrix(scores, ncol=1)
    colnames(scores) <- paste0("hap", seq_len(k))
    best_h <- apply(scores, 1, function(v) if (all(is.na(v))) NA_character_ else names(which.min(v)))
    best_s <- apply(scores, 1, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm=TRUE))
    second <- apply(scores, 1, function(v) {v <- v[!is.na(v)]
    if (length(v) < 2) NA_real_ else sort(v)[2]})
    assignments <- data.frame(
      read_id=rownames(df_snps), 
      hap=best_h, 
      best_mismatch=best_s, 
      second_mismatch=second, 
      delta=second - best_s, 
      stringsAsFactors=FALSE
    )
    rownames(best$H) <- paste0("hap", seq_len(nrow(best$H)))
    list(haplotypes=best$H, clustering=best$cl, scores=scores, assignments=assignments, objective=best_obj)
  }
  # Test k = 2 through k_max haplotypes and retain the fit with the smallest mismatch objective
  infer_haplotypes <- function(df, k_max = 6L, min_cov = 20L, min_maf = 0.05, min_overlap = 5L, n_start = 30L) {
    if (k_max < 2L) stop("k_max must be >= 2.")
    info <- pick_informative_sites(df, min_cov=min_cov, min_maf=min_maf)
    pos <- info$pos
    if (length(pos) < 5L) stop("Too few informative SNP positions. Relax min_cov/min_maf.")
    df_snps <- df[, pos, drop=FALSE]
    fits <- lapply(seq.int(2L, k_max), function(k) {
      fit <- kmodes_hap(df_snps, k=k, n_start=n_start, max_iter=max_iter, min_overlap=min_overlap)
      tab <- table(fit$clustering, useNA="no")
      data.frame(k=k, objective=fit$objective, assigned_reads=sum(!is.na(fit$clustering)),
                 smallest_cluster=if (length(tab)) min(as.integer(tab)) else NA_integer_, stringsAsFactors=FALSE) -> summ
      list(fit=fit, summary=summ, df_snps=df_snps)
    })
    summ <- do.call(rbind, lapply(fits, `[[`, "summary"))
    best_idx <- which.min(summ$objective)
    list(summary=summ, best=fits[[best_idx]]$fit, df_snps=fits[[best_idx]]$df_snps, informative=info)
  }
  # Check that enough positions and reads are available and reduce k_max when the data are sparse
  infer_haplotypes_adaptive <- function(df, k_max = 6L, min_cov = 5L, min_maf = 0, min_overlap = 5L, n_start = 30L) {
    if (!nrow(df) || !ncol(df)) stop("Empty read-by-position matrix.")
    info <- pick_informative_sites(df, min_cov=min_cov, min_maf=min_maf)
    pos <- info$pos
    if (length(pos) < 5L) stop("Too few informative positions: ", length(pos))
    called <- rowSums(!is.na(df[, pos, drop=FALSE]) & df[, pos, drop=FALSE] != "-")
    seed_pool <- which(called >= min_overlap)
    if (length(seed_pool) < 2L) {
      stop("Too few reads with at least ", min_overlap, " informative positions: ", length(seed_pool))
    }
    infer_haplotypes(
      df=df, 
      k_max=min(as.integer(k_max), length(seed_pool)), 
      min_cov=min_cov, 
      min_maf=min_maf, 
      min_overlap=min_overlap, 
      n_start=n_start
    )
  }
  #### Window selection and host–Mc comparison ####
  # Keep windows with enough host/Mc reads and rank them primarily by Mc coverage, then host coverage
  rank_candidate_windows <- function(scan) {
    if (is.null(scan$window_summary) || !nrow(scan$window_summary)) return(data.table::data.table())
    x <- data.table::copy(scan$window_summary)[host_reads >= min_host_reads & Mc_reads >= min_Mc_reads]
    if (!nrow(x)) return(data.table::data.table())
    x[, score := 1e6 * Mc_reads + 1e3 * host_reads + Mc_base_observations + host_base_observations / 100]
    utils::head(x[order(-score, -Mc_reads, -host_reads)], top_n)
  }
  # Remove low-support haplotype clusters using their fraction of all assigned reads
  supported_haplotypes <- function(fit, min_reads_frac = 0.15, top_n = NULL) {
    tab <- table(fit$assignments$hap, useNA="no")
    if (!length(tab)) {
      return(list(
        haplotypes=fit$haplotypes[0, , drop=FALSE], 
        support=data.table::data.table(hap=character(), n=integer(), frac=numeric()))
      )
    }
    support <- data.table::data.table(hap=names(tab), n=as.integer(tab))
    support[, frac := n / sum(n)]
    support <- support[frac >= min_reads_frac][order(-frac)]
    if (!is.null(top_n) && nrow(support)) support <- utils::head(support, top_n)
    hap_idx <- as.integer(sub("^hap", "", support$hap))
    keep <- !is.na(hap_idx) & hap_idx >= 1L & hap_idx <= nrow(fit$haplotypes)
    support <- support[keep]
    hap_idx <- hap_idx[keep]
    H <- fit$haplotypes[hap_idx, , drop=FALSE]
    rownames(H) <- support$hap
    list(haplotypes=H, support=support)
  }
  # Calculate base mismatches between every supported Mc and host haplotype over their shared positions
  compare_haps <- function(H_host, H_Mc) {
    if (!nrow(H_host) || !nrow(H_Mc)) return(empty_cmp())
    rownames(H_host) <- paste0("host_", rownames(H_host))
    rownames(H_Mc) <- paste0("Mc_", rownames(H_Mc))
    shared_pos <- intersect(colnames(H_host), colnames(H_Mc))
    if (!length(shared_pos)) return(empty_cmp())
    out <- list()
    z <- 1L
    for (i in seq_len(nrow(H_Mc))) for (j in seq_len(nrow(H_host))) {
      mc_seq <- H_Mc[i, shared_pos]
      host_seq <- H_host[j, shared_pos]
      ok <- !is.na(mc_seq) & !is.na(host_seq) & mc_seq != "-" & host_seq != "-"
      n_shared <- sum(ok)
      n_mismatch <- if (n_shared < min_overlap) NA_integer_ else sum(mc_seq[ok] != host_seq[ok])
      out[[z]] <- data.table::data.table(
        Mc_hap=rownames(H_Mc)[i], 
        host_hap=rownames(H_host)[j], 
        n_shared_sites=n_shared,
        n_mismatch=n_mismatch, 
        mismatch_rate=ifelse(is.na(n_mismatch), NA_real_, n_mismatch / n_shared)
      )
      z <- z + 1L
    }
    data.table::rbindlist(out)[order(mismatch_rate, -n_shared_sites)]
  }
  # Store supported haplotypes, support fractions, and the filtered host–Mc comparison in a result
  add_clean_comparison <- function(x) {
    x$clean_comparison <- NULL
    x$host_supported_haps <- NULL
    x$Mc_supported_haps <- NULL
    x$host_hap_support <- NULL
    x$Mc_hap_support <- NULL
    if (!identical(x$status, "success") || inherits(x$host_fit, "error") || inherits(x$Mc_fit, "error")) return(x)
    hs <- supported_haplotypes(x$host_fit$best, min_reads_frac=host_min_reads_frac, top_n=host_top_n)
    ms <- supported_haplotypes(x$Mc_fit$best, min_reads_frac=Mc_min_reads_frac, top_n=Mc_top_n)
    x$host_supported_haps <- hs$haplotypes
    x$Mc_supported_haps <- ms$haplotypes
    x$host_hap_support <- hs$support
    x$Mc_hap_support <- ms$support
    x$clean_comparison <- compare_haps(hs$haplotypes, ms$haplotypes)
    x
  }
  # Build host and Mc matrices, phase each population, record failures, perform the clean comparison
  phase_one_window <- function(scan, win) {
    df_host <- long_to_window_matrix(scan$host_long, win$start, win$end)
    df_Mc <- long_to_window_matrix(scan$Mc_long, win$start, win$end)
    host_fit <- tryCatch(
      infer_haplotypes_adaptive(
        df_host, 
        k_max=host_k_max, 
        min_cov=host_min_cov, 
        min_maf=host_min_maf, 
        min_overlap=min_overlap, 
        n_start=n_start
      ), 
      error=function(e) e)
    Mc_fit <- tryCatch(
      infer_haplotypes_adaptive(
        df_Mc, 
        k_max=Mc_k_max, 
        min_cov=Mc_min_cov, 
        min_maf=Mc_min_maf, 
        min_overlap=min_overlap, 
        n_start=n_start
      ), 
      error=function(e) e)
    status <- "success"
    if (inherits(host_fit, "error")) {
      status <- paste0("host_failed: ", conditionMessage(host_fit))
    }
    if (inherits(Mc_fit, "error")) {
      status <- paste0(ifelse(status == "success", "", paste0(status, " | ")), "Mc_failed: ", conditionMessage(Mc_fit))
    }
    add_clean_comparison(
      list(
        gene_short=scan$gene_short, 
        gene_name=scan$gene_name, 
        transcript_id=scan$transcript_id, 
        strand=scan$strand,
        window_id=win$window_id, 
        start=win$start, 
        end=win$end, 
        host_reads_window=win$host_reads, 
        Mc_reads_window=win$Mc_reads,
        df_host=df_host, 
        df_Mc=df_Mc, 
        host_fit=host_fit, 
        Mc_fit=Mc_fit, 
        status=status
      )
    )
  }
  # Try ranked windows and return the first one that phases successfully, optionally requiring a valid comparison
  phase_best_window_for_gene <- function(scan) {
    candidates <- rank_candidate_windows(scan)
    # Retain the best available window so its read counts still appear in the summary, but do not attempt phasing
    if (!nrow(candidates)) {
      all_windows <- data.table::copy(scan$window_summary)
      if (!nrow(all_windows)) {
        return(
          list(
            gene_short = scan$gene_short,
            gene_name = scan$gene_name,
            status = "no_candidate_windows",
            attempts = NULL
          )
        )
      }
      all_windows[, score := 1e6 * Mc_reads + 1e3 * host_reads + Mc_base_observations + host_base_observations / 100]
      best_available <- all_windows[order(-score, -Mc_reads, -host_reads)][1]
      return(
        list(
          gene_short = scan$gene_short,
          gene_name = scan$gene_name,
          transcript_id = scan$transcript_id,
          strand = scan$strand,
          window_id = best_available$window_id,
          start = best_available$start,
          end = best_available$end,
          host_reads_window = best_available$host_reads,
          Mc_reads_window = best_available$Mc_reads,
          status = "no_candidate_windows",
          attempts = NULL
        )
      )
    }
    attempts <- lapply(  # Try each ranked candidate window
      seq_len(nrow(candidates)),
      function(i) phase_one_window(scan = scan, win = candidates[i])
    )
    success_idx <- which(   # Prefer a window where both host and Mc phased successfully
      vapply(attempts, function(x) {
        good <- identical(x$status, "success")
        if (!require_clean_comparison) return(good)
        good &&
          !is.null(x$clean_comparison) &&
          nrow(x$clean_comparison) > 0L &&
          any(!is.na(x$clean_comparison$mismatch_rate))
      }, logical(1))
    )
    if (length(success_idx)) {
      out <- attempts[[success_idx[1]]]
      out$attempts <- attempts
      return(out)
    }
    # If no complete host–Mc result, retain a window where host phasing succeeded rather than an arbitrary failed attempt.
    host_ok <- vapply(attempts, function(x) {
      !is.null(x$host_fit) && !inherits(x$host_fit, "error")
    }, logical(1))
    fallback_idx <- if (any(host_ok)) which(host_ok)[1] else 1L
    out <- attempts[[fallback_idx]]
    out$status <- paste0("no_successful_window; best_attempt_status: ", out$status)
    out$attempts <- attempts
    out
  }
  #### Output assembly ####
  # Convert one gene’s detailed result into a single summary row with window, read, haplotype, and mismatch information
  summarize_phase_result <- function(x) {
    hap_count <- function(fit) if (is.null(fit) || inherits(fit, "error")) {
      NA_character_
    } else {
      tab <- table(fit$best$assignments$hap, useNA="ifany")
      paste(names(tab), as.integer(tab), sep=":", collapse="; ")
    }
    best <- if (!is.null(x$clean_comparison) && nrow(x$clean_comparison)) {
      x$clean_comparison[!is.na(mismatch_rate)][order(mismatch_rate, -n_shared_sites)][1]
    } else NULL
    data.table::data.table(
      gene=x$gene_short %||% NA_character_, 
      status=x$status %||% NA_character_,
      window_id=x$window_id %||% NA_integer_, 
      start=x$start %||% NA_integer_, 
      end=x$end %||% NA_integer_,
      host_reads_window=x$host_reads_window %||% NA_integer_, 
      Mc_reads_window=x$Mc_reads_window %||% NA_integer_,
      host_hap_counts=hap_count(x$host_fit), Mc_hap_counts=hap_count(x$Mc_fit),
      best_Mc_hap=if (is.null(best) || !nrow(best)) NA_character_ else best$Mc_hap,
      best_host_hap=if (is.null(best) || !nrow(best)) NA_character_ else best$host_hap,
      shared_sites=if (is.null(best) || !nrow(best)) NA_integer_ else best$n_shared_sites,
      mismatches=if (is.null(best) || !nrow(best)) NA_integer_ else best$n_mismatch,
      mismatch_rate=if (is.null(best) || !nrow(best)) NA_real_ else best$mismatch_rate
    )
  }
  # Scan every requested gene while capturing gene-specific errors instead of stopping the whole run
  scans <- lapply(genes, function(g) tryCatch(
    scan_one_hla_gene(g), 
    error=function(e) list(
      gene_short=g, 
      gene_name=unname(hla_gene_map[g]), 
      status=paste0("scan_error: ", conditionMessage(e)))
  ))
  names(scans) <- genes
  # Phase the best window for every successfully scanned gene
  phases <- lapply(scans, function(sc) {
    if (is.null(sc$window_summary) || is.null(sc$host_long) || is.null(sc$Mc_long)) {
      return(list(
        gene_short=sc$gene_short, 
        gene_name=sc$gene_name, 
        status=sc$status %||% "invalid_scan_object")
      )
    }
    tryCatch(
      phase_best_window_for_gene(sc), 
      error=function(e) list(
        gene_short=sc$gene_short, 
        gene_name=sc$gene_name, 
        status=paste0("phase_error: ", conditionMessage(e))
      )
    )
  })
  names(phases) <- genes
  # Combine all gene summaries and sorts successful, low-mismatch, strongly supported results first
  summary <- data.table::rbindlist(lapply(phases, summarize_phase_result), fill=TRUE)
  summary <- summary[order(status != "success", mismatch_rate, -shared_sites, -Mc_reads_window)]
  out <- list(
    summary = summary,
    phase = phases,
    scan = scans,
    params = list(
      window_size = window_size,
      step_size = step_size,
      exonic_only = exonic_only,
      top_n = top_n,
      host_k_max = host_k_max,
      Mc_k_max = Mc_k_max,
      host_min_cov = host_min_cov,
      Mc_min_cov = Mc_min_cov,
      host_min_maf = host_min_maf,
      Mc_min_maf = Mc_min_maf,
      min_overlap = min_overlap,
      n_start = n_start,
      host_min_reads_frac = host_min_reads_frac,
      Mc_min_reads_frac = Mc_min_reads_frac
    )
  )
  # Report total successful runtime as hh:mm:ss
  elapsed_sec <- round(as.numeric(difftime(Sys.time(), start_time, units = "secs")))
  elapsed_hms <- sprintf(
    "%02d:%02d:%02d",
    elapsed_sec %/% 3600L,
    (elapsed_sec %% 3600L) %/% 60L,
    elapsed_sec %% 60L
  )
  message("Done! Elapsed time: ", elapsed_hms)
  return(out)
}

# The k-modes approach treats each read as a partial categorical string (A/C/G/T 
# at SNP positions, with lots of missing NA). It starts with k seed reads as 
# provisional haplotypes, then iterates: assign each read to the haplotype it 
# matches best (lowest mismatch rate over the SNPs they overlap), and update 
# each haplotype by taking the most common base at each SNP among reads 
# currently in that cluster. It repeats until assignments stop changing; reads 
# that overlap too few SNPs stay unassigned/undecided.


#### Run this sample ####

specimen_hla <- phase_hla_haplotypes(
  ann = hla_ann,
  bam_host = bam_host,
  bam_mc = bam_mc,
  window_size = 600L,
  step_size = 300L,
  host_k_max = 6L,
  Mc_k_max = 6L,
  host_min_cov = 5L,
  Mc_min_cov = 2L,
  host_min_maf = 0,
  Mc_min_maf = 0,
  min_overlap = 5L,
  n_start = 5L,
  top_n = 10L
)

## Add the specimen identifier to the portable summary table.
specimen_hla$summary[
  ,
  samp := samp
]

data.table::setcolorder(
  specimen_hla$summary,
  c("samp", setdiff(names(specimen_hla$summary), "samp"))
)

base::saveRDS(
  specimen_hla,
  file = rds_file
)

data.table::fwrite(
  specimen_hla$summary,
  file = summary_file,
  sep = "\t"
)

message("Saved RDS     : ", rds_file)
message("Saved summary : ", summary_file)
