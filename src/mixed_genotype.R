# Helpers for the mixed-genotype dataset (Janssen et al. 2023, mouse kidney,
# three inbred strains pooled per 10x channel).
#
# The authors' Zenodo record ships, per experiment ("pool"):
#   - the CellRanger outputs (raw_feature_bc_matrix.h5, ...) in {pool}.zip
#   - cellsnp-lite outputs in genotyping.zip:
#       genotyping/{pool}/cellSNP/cellSNP.tag.{AD,DP,OTH}.mtx (SNPs x barcodes),
#       cellSNP.samples.tsv (barcodes), cellSNP.base.vcf[.gz] (SNPs)
#   - vireo outputs in genotyping.zip:
#       genotyping/{pool}/vireo/vireo_out/donor_ids.tsv (strain per barcode),
#       genotyping/{pool}/vireo/vireo_ref.vcf (strain genotypes at those SNPs)
#
# cellsnp-lite was run on the top 75k barcodes only, so AD/DP/OTH cover a
# subset of the raw droplets. They are stored for *every* raw barcode
# (cells x SNPs, zero rows for barcodes that were not genotyped) so that
# .obsm lines up with .X; colData$genotyped marks the barcodes that were.
#
# Files are located by name inside the extracted archives rather than by a
# fixed path, so small layout differences between record versions don't
# break the module.

# VCF sample name -> short strain name used everywhere downstream
STRAIN_NAMES <- c(
  C57BL_6NJ = "BL6", C57BL_6J = "BL6",
  `129S1_SvImJ` = "SvImJ", X129S1_SvImJ = "SvImJ",
  CAST_EiJ = "CAST"
)

short_strain <- function(x) {
  out <- unname(STRAIN_NAMES[x])
  ifelse(is.na(out), x, out)
}

# barcodes are matched without the "pool_id:" prefix and the GEM-well suffix ("-1")
strip_bc_suffix <- function(x) sub("-[0-9]+$", "", sub("^.*:", "", x))

# Find exactly one file called `filename` (optionally also .gz) under `root`
# whose path contains the pool directory `/{pool}/`; pool = NULL means anywhere.
find_one <- function(root, filename, pool = NULL, allow_gz = TRUE) {
  files <- list.files(root, recursive = TRUE, full.names = TRUE)
  names_ok <- basename(files) == filename |
    (allow_gz & basename(files) == paste0(filename, ".gz"))
  hits <- files[names_ok]
  if (!is.null(pool)) {
    hits <- hits[grepl(sprintf("(^|/)%s(/|$)", pool), dirname(hits))]
  }
  # prefer the uncompressed copy if both exist
  if (length(hits) > 1) {
    plain <- hits[!grepl("\\.gz$", hits)]
    if (length(plain) == 1) hits <- plain
  }
  if (length(hits) != 1) {
    stop(sprintf("expected exactly one '%s'%s under %s, found %d: %s",
      filename, if (is.null(pool)) "" else sprintf(" for pool '%s'", pool),
      root, length(hits), paste(hits, collapse = ", ")))
  }
  hits
}

# Read the fixed columns + per-sample GT of a VCF (plain or gzipped).
read_vcf_gt <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path) else file(path)
  lines <- readLines(con)
  close(con)
  header <- lines[startsWith(lines, "#CHROM")]
  body <- lines[!startsWith(lines, "#")]
  if (length(header) != 1) stop(sprintf("no #CHROM header line in %s", path))
  cols <- strsplit(sub("^#", "", header), "\t")[[1]]
  dt <- fread(text = c(paste(cols, collapse = "\t"), body), sep = "\t",
    header = TRUE, colClasses = "character")
  dt[, snp_id := paste0(CHROM, "_", POS)]
  samples <- if (length(cols) > 9) cols[10:length(cols)] else character(0)
  for (s in samples) {
    # GT is the first FORMAT field
    set(dt, j = s, value = sub(":.*$", "", dt[[s]]))
  }
  list(table = dt, samples = samples)
}

# Read cellsnp-lite output: AD/DP/OTH (SNPs x barcodes), barcodes, SNP table.
read_cellsnp <- function(gt_root, pool) {
  ad_path <- find_one(gt_root, "cellSNP.tag.AD.mtx", pool)
  dp_path <- find_one(gt_root, "cellSNP.tag.DP.mtx", pool)
  oth_path <- tryCatch(find_one(gt_root, "cellSNP.tag.OTH.mtx", pool), error = function(e) NULL)
  bc_path <- find_one(gt_root, "cellSNP.samples.tsv", pool)
  vcf_path <- find_one(gt_root, "cellSNP.base.vcf", pool)

  cat(sprintf("  reading cellsnp-lite output: %s\n", dirname(ad_path)))
  AD <- as(readMM(ad_path), "CsparseMatrix")
  DP <- as(readMM(dp_path), "CsparseMatrix")
  OTH <- if (is.null(oth_path)) NULL else as(readMM(oth_path), "CsparseMatrix")
  barcodes <- fread(bc_path, header = FALSE)[[1]]
  snps <- read_vcf_gt(vcf_path)$table

  if (nrow(AD) != nrow(snps) || ncol(AD) != length(barcodes) ||
      !identical(dim(AD), dim(DP))) {
    stop(sprintf("cellsnp-lite dims don't match: AD %s, DP %s, %d SNPs, %d barcodes",
      paste(dim(AD), collapse = "x"), paste(dim(DP), collapse = "x"),
      nrow(snps), length(barcodes)))
  }
  list(AD = AD, DP = DP, OTH = OTH, barcodes = barcodes, snps = snps)
}

# Strain genotypes at the cellsnp SNPs (vireo_ref.vcf) -> one row per SNP,
# in cellsnp order, with gt_<strain> columns ("0/0", "1/1", "0/1", ...).
match_strain_genotypes <- function(cs_snps, ref_vcf_path) {
  ref <- read_vcf_gt(ref_vcf_path)
  if (length(ref$samples) == 0) stop(sprintf("no samples in %s", ref_vcf_path))
  rt <- ref$table[!duplicated(snp_id)]
  idx <- match(cs_snps$snp_id, rt$snp_id)

  same_alleles <- !is.na(idx) &
    cs_snps$REF == rt$REF[idx] & cs_snps$ALT == rt$ALT[idx]
  n_missing <- sum(is.na(idx))
  n_mismatch <- sum(!is.na(idx) & !same_alleles)
  cat(sprintf("  SNPs: %d in cellsnp, %d without strain genotype, %d with REF/ALT mismatch (dropped)\n",
    nrow(cs_snps), n_missing, n_mismatch))

  info <- data.table(
    snp_id = cs_snps$snp_id,
    chrom = cs_snps$CHROM,
    pos = as.integer(cs_snps$POS),
    ref = cs_snps$REF,
    alt = cs_snps$ALT
  )
  for (s in ref$samples) {
    gt <- rep(NA_character_, nrow(info))
    gt[same_alleles] <- rt[[s]][idx[same_alleles]]
    gt <- gsub("\\|", "/", gt)   # phased -> unphased
    set(info, j = paste0("gt_", short_strain(s)), value = gt)
  }
  list(info = info, keep = same_alleles, strains = short_strain(ref$samples))
}

# Put a SNPs x genotyped-barcodes matrix into cells x SNPs rows of the full
# raw barcode set (rows of barcodes that were not genotyped stay zero).
expand_to_raw <- function(M, row_idx, n_raw) {
  M <- as(M, "TsparseMatrix")     # i = SNP, j = barcode (0-based)
  keep <- !is.na(row_idx[M@j + 1])
  sparseMatrix(
    i = row_idx[M@j[keep] + 1], j = M@i[keep] + 1, x = as.numeric(M@x[keep]),
    dims = c(n_raw, nrow(M))
  )
}

# Build the per-pool SCE for one mixed-genotype pool.
#   sce:       raw droplets (read_10x_h5), colnames = raw barcodes
#   gt_root:   extracted genotyping archive
build_mixed_genotype_pool <- function(sce, gt_root, pool) {
  cs <- read_cellsnp(gt_root, pool)
  ref_path <- find_one(gt_root, "vireo_ref.vcf", pool)
  g <- match_strain_genotypes(cs$snps, ref_path)

  # keep SNPs whose alleles agree with the strain VCF
  AD <- cs$AD[g$keep, , drop = FALSE]
  DP <- cs$DP[g$keep, , drop = FALSE]
  OTH <- if (is.null(cs$OTH)) NULL else cs$OTH[g$keep, , drop = FALSE]
  info <- g$info[g$keep]

  # pseudobulk ALT fraction over all genotyped barcodes (cells + empty droplets);
  # this is the "contaminating allele fraction" basis of the genotype metric
  dp_total <- rowSums(DP)
  info[, dp_total := dp_total]
  info[, alt_frac_all := ifelse(dp_total > 0, rowSums(AD) / dp_total, NA_real_)]

  # align genotyped barcodes with raw barcodes
  raw_bc <- strip_bc_suffix(colnames(sce))
  if (anyDuplicated(raw_bc)) stop("raw barcodes are not unique after removing the -N suffix")
  row_idx <- match(strip_bc_suffix(cs$barcodes), raw_bc)
  n_unmatched <- sum(is.na(row_idx))
  cat(sprintf("  genotyped barcodes: %d (%d not in the raw matrix, dropped)\n",
    length(row_idx), n_unmatched))
  if (n_unmatched == length(row_idx)) stop("no genotyped barcode matches the raw matrix")

  to_obsm <- function(M) {
    X <- expand_to_raw(M, row_idx, ncol(sce))
    # column names can't be stored in obsm; column j is row j of uns$snp_info
    dimnames(X) <- list(colnames(sce), NULL)
    X
  }
  reducedDim(sce, "AD") <- to_obsm(AD)
  reducedDim(sce, "DP") <- to_obsm(DP)
  if (!is.null(OTH)) reducedDim(sce, "OTH") <- to_obsm(OTH)
  colData(sce)$genotyped <- seq_len(ncol(sce)) %in% row_idx

  # the authors' vireo assignment, kept for comparison with our DEMUX run
  donor_path <- tryCatch(find_one(gt_root, "donor_ids.tsv", pool), error = function(e) NULL)
  published <- rep(NA_character_, ncol(sce))
  if (!is.null(donor_path)) {
    donors <- fread(donor_path)
    # the authors' scripts rewrite ".1" to "-1"; strip any suffix either way
    d_idx <- match(raw_bc, strip_bc_suffix(sub("\\.([0-9]+)$", "-\\1", donors$cell)))
    published <- short_strain(donors$donor_id[d_idx])
  }
  colData(sce)$strain_published <- published

  pool_lookup <- data.table(
    pool_id = pool,
    sample_id = paste0(pool, "_", g$strains),
    strain = g$strains
  )

  list(sce = sce, snp_info = as.data.frame(info), pool_lookup = pool_lookup)
}

# Write the per-pool h5ad with AD/DP/OTH in obsm and SNP info in uns.
write_genotype_pool_outputs <- function(sce, pool_dir, pool_id, snp_info, pool_lookup) {
  cat(sprintf("  %s: %d barcodes x %d features, %d SNPs\n",
    pool_id, ncol(sce), nrow(sce), nrow(snp_info)))
  # colnames<- doesn't always reach the assay's own dimnames; with obsm present
  # anndataR checks them, so sync them explicitly
  m <- counts(sce, withDimnames = FALSE)
  dimnames(m) <- dimnames(sce)
  assay(sce, "counts", withDimnames = FALSE) <- m
  metadata(sce)$snp_info <- snp_info
  metadata(sce)$pool_lookup <- as.data.frame(pool_lookup)
  obsm <- intersect(c("AD", "DP", "OTH"), reducedDimNames(sce))
  out_path <- file.path(pool_dir, "raw.h5ad")
  write_h5ad(sce, out_path,
    x_mapping = "counts",
    obsm_mapping = setNames(obsm, obsm),
    uns_mapping = c(snp_info = "snp_info", pool_lookup = "pool_lookup"))
  cat(sprintf("  wrote: %s\n", out_path))
}
