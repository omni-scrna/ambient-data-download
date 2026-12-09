#!/usr/bin/env Rscript
# Download raw 10x pools for a dataset collection.
#
#`--dataset_name` selects which dataset to download

suppressPackageStartupMessages({
  library(DropletUtils)
  library(SingleCellExperiment)
  library(Matrix)
  library(anndataR)
  library(yaml)
  library(data.table)
  library(magrittr)
  library(rentrez)
  library(janitor)
})

# arg parsing
source("src/common/cli.R")
source("src/mixed_genotype.R")
p <- arg_parser("raw data_download module")
p <- add_base_args(p) # --output_dir, --name
p <- add_argument(p, "--dataset_name", type = "character", help = "which dataset collection to download")
p <- add_argument(p, "--batch_var", type = "character", help = "batch column name")
p <- add_argument(p, "--sample_var", type = "character", help = "sample column name")
p <- add_argument(p, "--tenx_assay", type = "character", help = "10x assay type (e.g., polyA or flex)")
p <- add_argument(p, "--labels_var", type = "character", help = "cell type / ground-truth labels column name")
p <- add_argument(p, "--pools", type = "character", default = NA,
  help = "comma-separated subset of pools to download (janssen_kidney_2023 only; default: all)")
args <- parse_args(p, argv = strip_output_args())

# handle null values
for (k in c("batch_var", "sample_var", "labels_var")) {
  if (!is.null(args[[k]]) && tolower(args[[k]]) %in% c("none", "null", "")) {
    args[[k]] <- NULL
  }
}

cat(sprintf("Full command: %s\n", paste(commandArgs(trailingOnly = FALSE), collapse = " ")))
cat(sprintf("LOG: command line args\n----------------------------------\n"))
for (i in 1:length(args)) {
  cat(sprintf("  %s: %s\n", names(args)[i], args[[i]]))
}
cat(sprintf("----------------------------------\n"))

# Read a 10x h5 matrix already on disk into an SCE, with the rowData Type
# ("Gene Expression"/"Antibody Capture") renamed to feature_type.
read_10x_h5 <- function(h5_path) {
  cat("  reading with read10xCounts ..\n")
  sce <- read10xCounts(h5_path, col.names = TRUE)
  counts(sce) <- as(counts(sce), "dgCMatrix")
  colnames(rowData(sce))[colnames(rowData(sce)) == "Type"] <- "feature_type"
  sce
}

# Download a 10x raw h5 matrix into pool_dir and read it in via read_10x_h5().
download_and_read_10x <- function(h5_url, pool_dir, h5_filename = "raw_download.h5") {
  h5_path <- file.path(pool_dir, h5_filename)
  cat(sprintf("  downloading %s\n", h5_url))
  download.file(h5_url, h5_path, mode = "wb", quiet = TRUE)
  cat(sprintf("  wrote: %s (%.1f MB)\n", h5_path, file.size(h5_path) / 1e6))

  list(sce = read_10x_h5(h5_path), h5_path = h5_path)
}

# Download a cellranger multi config CSV and read just its [samples] section
download_samples_section <- function(pool_lu_url, pool_dir) {
  pool_lu_path <- file.path(pool_dir, "pool_lu.csv")
  cat(sprintf("  downloading %s\n", pool_lu_url))
  download.file(pool_lu_url, pool_lu_path, mode = "wb", quiet = TRUE)
  cat(sprintf("  wrote: %s (%.1f MB)\n", pool_lu_path, file.size(pool_lu_path) / 1e6))

  cat("  reading pool to sample mapping ..\n")
  # cellranger multi config file has 4 sections (each its own table with
  # different columns) -- [samples] is the one with the sample<->tag mapping
  lines <- readLines(pool_lu_path)
  start <- which(lines == "[samples]") + 1
  end <- if (any(lines[start:length(lines)] == "")) start + which(lines[start:length(lines)] == "")[1] - 2 else length(lines)

  list(samples = fread(text = lines[start:end]), pool_lu_path = pool_lu_path)
}

# Name barcodes as pool_id:cell_id
set_pool_id <- function(sce, pool_id) {
  colData(sce)$pool_id <- pool_id
  colnames(sce) <- paste0(pool_id, ":", colnames(sce))
  sce
}

# Write the final per-pool h5ad. `extra_uns` is an optional named list of
# further uns entries (e.g. the allele counts of a genotype dataset).
write_pool_outputs <- function(sce, pool_dir, pool_id, cleanup_paths, pool_lookup = NULL,
                               extra_uns = NULL) {
  cat(sprintf("  %s: %d barcodes x %d features\n", pool_id, ncol(sce), nrow(sce)))
  for (path in cleanup_paths) unlink(path, recursive = TRUE)

  uns <- extra_uns
  if (!is.null(pool_lookup)) uns <- c(list(pool_lookup = pool_lookup), uns)

  out_path <- file.path(pool_dir, "raw.h5ad")
  if (length(uns) == 0) {
    write_h5ad(sce, out_path, x_mapping = "counts")
  } else {
    for (k in names(uns)) metadata(sce)[[k]] <- uns[[k]]
    write_h5ad(sce, out_path, x_mapping = "counts", uns_mapping = setNames(names(uns), names(uns)))
  }
  cat(sprintf("  wrote: %s\n", out_path))
}

main <- function() {
  dir.create(args$output_dir, showWarnings = FALSE, recursive = TRUE)

  write("loading datasets ..", stderr())

  if (args$dataset_name == "hgmm_10x") {

    url_ls <- list(
      hgmm10k_3v4 = "https://cf.10xgenomics.com/samples/cell-exp/8.0.0/10k_hgmm_3p_gemx_Multiplex/10k_hgmm_3p_gemx_Multiplex_count_raw_feature_bc_matrix.h5",
      hgmm10k_5v3 = "https://cf.10xgenomics.com/samples/cell-vdj/8.0.0/10k_hgmm_5p_gemx_Multiplex/10k_hgmm_5p_gemx_Multiplex_count_raw_feature_bc_matrix.h5",
      hgmm5k_3v3  = "https://cf.10xgenomics.com/samples/cell-exp/8.0.0/5k_hgmm_3p_nextgem_Multiplex/5k_hgmm_3p_nextgem_Multiplex_count_raw_feature_bc_matrix.h5",
      hgmm5k_5v2  = "https://cf.10xgenomics.com/samples/cell-vdj/8.0.0/5k_hgmm_5p_nextgem_Multiplex/5k_hgmm_5p_nextgem_Multiplex_count_raw_feature_bc_matrix.h5"
    )

    for (pool_name in names(url_ls)) {
      cat(sprintf("  --- pool: %s ---\n", pool_name))
      pool_dir <- file.path(args$output_dir, pool_name)
      dir.create(pool_dir, showWarnings = FALSE, recursive = TRUE)

      dl <- download_and_read_10x(url_ls[[pool_name]], pool_dir)
      sce <- dl$sce
      colData(sce)$species <- NA_character_ # species not known at this stage for each cell

      # add species to rowData based on gene prefix
      genome_prefix <- sub("^([^_]+)_.*", "\\1", rownames(sce))
      species <- rep(NA_character_, length(genome_prefix))
      species[grepl("^(hg|GRCh)", genome_prefix)] <- "human"
      species[grepl("^(mm|GRCm)", genome_prefix)] <- "mouse"
      rowData(sce)$species <- species

      sce <- set_pool_id(sce, pool_name)
      write_pool_outputs(sce, pool_dir, pool_name, cleanup_paths = dl$h5_path)
    }

  } else if (args$dataset_name == "human_pbmcs_hto_10x") {

    h5_url <- "https://cf.10xgenomics.com/samples/cell-exp/9.0.0/60k_Human_TotalSeqB_hashing_3p_gem-x_Multiplex/60k_Human_TotalSeqB_hashing_3p_gem-x_Multiplex_count_raw_feature_bc_matrix.h5"
    pool_lu_url <- "https://cf.10xgenomics.com/samples/cell-exp/9.0.0/60k_Human_TotalSeqB_hashing_3p_gem-x_Multiplex/60k_Human_TotalSeqB_hashing_3p_gem-x_Multiplex_config.csv"
    pool_id <- "totalseqB_hashed_pool"

    pool_dir <- file.path(args$output_dir, pool_id)
    dir.create(pool_dir, showWarnings = FALSE, recursive = TRUE)

    dl <- download_and_read_10x(h5_url, pool_dir)
    sce <- dl$sce
    colData(sce)$species <- "human"

    samples <- download_samples_section(pool_lu_url, pool_dir)
    pool_lu <- samples$samples %>%
      .[, .(hto_id = unlist(strsplit(hashtag_ids, "\\|"))), by = sample_id] %>%
      .[, pool_id := ..pool_id] %>%
      setcolorder(c("pool_id", "sample_id", "hto_id"))

    # check that values in hto_id column match "Antibody Capture" features
    hto_features <- rowData(sce)$feature_type == "Antibody Capture"
    hto_ids <- rowData(sce)$ID[hto_features]
    if (!all(pool_lu$hto_id %in% hto_ids)) {
      stop("Some hto_id values in the pool lookup table do not match 'Antibody Capture' features in the dataset")
    }

    sce <- set_pool_id(sce, pool_id)
    write_pool_outputs(sce, pool_dir, pool_id,
       cleanup_paths = c(dl$h5_path, samples$pool_lu_path),
       pool_lookup = pool_lu)

  } else if (args$dataset_name == "pineda_2024") {

    # get pool metadata from SRA
    search_res <- entrez_search(db = "sra", term = paste0("PRJNA1073234", "[BioProject]"), use_history = TRUE)
    runinfo_csv <- entrez_fetch(
      db = "sra",
      web_history = search_res$web_history,
      rettype = "runinfo",
      retmode = "text"
    )

    sra_meta <- fread(runinfo_csv) %>%
      clean_names() %>%
      .[, .(pool_id = run, species = scientific_name, library_name)] %>%
      .[species == "Homo sapiens"] %>%
      .[, diagnosis := fcase(
        grepl("ALS", library_name), "amyotrophic_lateral_sclerosis",
        grepl("FTLD", library_name), "frontotemporal_lobar_degeneration",
        grepl("PN", library_name), "pathologically_normal"
      )] %>%
      .[, library_name := NULL] %>%
      .[, species := "human"]

    # get h5 file manifest from Zenodo (each archive holds several raw h5 files)
    zenodo_url <- "https://zenodo.org/records/24715324/files/"
    manifest_url <- sprintf("%s%s", zenodo_url, "manifest.csv")
    manifest_path <- file.path(args$output_dir, "manifest.csv")
    cat(sprintf("  downloading %s\n", manifest_url))
    download.file(manifest_url, manifest_path, mode = "wb", quiet = TRUE)
    cat(sprintf("  wrote: %s (%.1f MB)\n", manifest_path, file.size(manifest_path) / 1e6))

    manifest <- fread(manifest_path)

    # download + extract every tarball referenced in the manifest
    unique(manifest$archive) |> lapply(function(arch){
      tarball_url <- sprintf("%s%s", zenodo_url, arch)
      tarball_path <- file.path(args$output_dir, arch)
      cat(sprintf("  downloading %s\n", tarball_url))
      download.file(tarball_url, tarball_path, mode = "wb", quiet = TRUE)
      cat(sprintf("  wrote: %s (%.1f MB)\n", tarball_path, file.size(tarball_path) / 1e6))

      cat(sprintf("  extracting %s\n", tarball_path))
      untar(tarball_path, exdir = args$output_dir)
      file.remove(tarball_path)
    })

    # make one h5ad per pool_id
    sra_meta$pool_id |> lapply(function(pool_name){
      cat(sprintf("  --- pool: %s ---\n", pool_name))
      h5_path <- file.path(args$output_dir, manifest[sample_id == pool_name, filename])
      if (!file.exists(h5_path)) {
        stop(sprintf("expected h5 file for pool %s not found: %s", pool_name, h5_path))
      }

      pool_dir <- file.path(args$output_dir, pool_name)
      dir.create(pool_dir, showWarnings = FALSE, recursive = TRUE)

      sce <- read_10x_h5(h5_path)
      colData(sce)$species <- sra_meta[pool_id == pool_name, species]
      colData(sce)$diagnosis <- sra_meta[pool_id == pool_name, diagnosis]

      sce <- set_pool_id(sce, pool_name)
      write_pool_outputs(sce, pool_dir, pool_name, cleanup_paths = h5_path)
    })

    file.remove(manifest_path)

  } else if (args$dataset_name == "mouse_cell_lines_flex_10x") {

    h5_url <- "https://cf.10xgenomics.com/samples/cell-exp/7.1.0/4plex_mouse_cell_lines_multiplex_Multiplex/4plex_mouse_cell_lines_multiplex_Multiplex_count_raw_feature_bc_matrix.h5"
    pool_lu_url <- "https://cf.10xgenomics.com/samples/cell-exp/7.1.0/4plex_mouse_cell_lines_multiplex_Multiplex/4plex_mouse_cell_lines_multiplex_Multiplex_config.csv"
    probe_bcs_lu_url <- "https://cf.10xgenomics.com/supp/cell-exp/probeset/probe-barcodes-fixed-rna-profiling.txt"
    pool_id <- "cell_lines_pool"

    pool_dir <- file.path(args$output_dir, pool_id)
    dir.create(pool_dir, showWarnings = FALSE, recursive = TRUE)

    probe_bcs_lu_path <- file.path(pool_dir, "probe_bcs_lu.txt")
    cat(sprintf("  downloading %s\n", probe_bcs_lu_url))
    download.file(probe_bcs_lu_url, probe_bcs_lu_path, mode = "wb", quiet = TRUE)
    cat(sprintf("  wrote: %s (%.1f MB)\n", probe_bcs_lu_path, file.size(probe_bcs_lu_path) / 1e6))

    # read probe barcodes lookup table (full fixed RNA profiling probe panel)
    cat(sprintf("  reading %s\n", probe_bcs_lu_path))
    probe_bcs_lu <- fread(probe_bcs_lu_path, header = FALSE, col.names = c("barcode_raw", "barcode_ranger", "probe_id"))

    # each probe barcode sequence must map to exactly one probe_id
    n_probe_id_per_barcode <- probe_bcs_lu[, .(n = uniqueN(probe_id)), by = barcode_ranger]
    if (any(n_probe_id_per_barcode$n != 1)) {
      stop("probe_bcs_lu has barcode_ranger value(s) that map to more than one probe_id")
    }

    dl <- download_and_read_10x(h5_url, pool_dir)
    sce <- dl$sce

    # each column in the matrix is a 24 base sequence combining the cell GEM barcode and the sample probe barcode
    # first 16 bp: GEM barcode
    # last 8 bp: sample probe barcode sequence
    # build 'gemID_probeID' cell ids via a vectorized join against the probe barcode lookup table
    cd <- as.data.table(colData(sce))
    cd[, gem_barcode := substr(Barcode, 1, 16)]
    cd[, probe_barcode := substr(Barcode, 17, 24)]
    cd[probe_bcs_lu, on = .(probe_barcode = barcode_ranger), probe_id := i.probe_id]
    if (any(is.na(cd$probe_id))) {
      stop("some cells have a probe_barcode with no match in probe_bcs_lu")
    }
    cd[, cell_id := paste0(gem_barcode, "_", probe_id)]

    # add the new columns (probe_id, cell_id) and rename via colnames<- --
    # NOT a wholesale colData(sce) <- replacement, which leaves the assay
    # matrix's own dimnames stale; colnames<- is the generic that keeps the
    # assay and colData in sync.
    colData(sce)$probe_id <- cd$probe_id
    colnames(sce) <- cd$cell_id
    colData(sce)$Barcode <- NULL
    colData(sce)$Sample <- NULL

    colData(sce)$species <- "mouse"

    samples <- download_samples_section(pool_lu_url, pool_dir)
    pool_lu <- samples$samples %>%
      .[, .(sample_id, probe_id = probe_barcode_ids)] %>%
      .[, pool_id := ..pool_id] %>%
      setcolorder(c("pool_id", "sample_id", "probe_id"))

    # keep only cells whose probe was actually used for labelling in this pool
    sce <- sce[, colData(sce)$probe_id %in% pool_lu$probe_id]

    # print the number of cells per probe_id
    cells_per_probe <- table(colData(sce)$probe_id)
    cat("  cells per probe_id:\n")
    for (pid in names(cells_per_probe)) {
      cat(sprintf("    %s: %d\n", pid, cells_per_probe[[pid]]))
    }

    sce <- set_pool_id(sce, pool_id)
    write_pool_outputs(sce, pool_dir, pool_id,
      cleanup_paths = c(dl$h5_path, probe_bcs_lu_path, samples$pool_lu_path),
      pool_lookup = pool_lu
    )

  } else if (args$dataset_name == "janssen_kidney_2023") {

    # Janssen et al. 2023 (doi:10.1186/s13059-023-02978-x): mouse kidney cells
    # from 3 inbred strains (C57BL/6, 129S1/SvImJ, CAST/EiJ) pooled per 10x
    # channel; 3 scRNA-seq + 2 snRNA-seq experiments. Zenodo v3 ships the
    # CellRanger outputs plus cellsnp-lite and vireo outputs, so no remapping.
    zenodo_url <- "https://zenodo.org/records/20030125/files/"
    pools <- c("rep1", "rep2", "rep3", "nuc2", "nuc3")
    if (!is.null(args$pools) && !is.na(args$pools) && nzchar(args$pools)) {
      pools <- strsplit(args$pools, ",")[[1]]
    }

    download_and_unzip <- function(archive, exdir) {
      url <- sprintf("%s%s?download=1", zenodo_url, archive)
      zip_path <- file.path(args$output_dir, archive)
      cat(sprintf("  downloading %s\n", url))
      options(timeout = max(3600, getOption("timeout")))
      download.file(url, zip_path, mode = "wb", quiet = TRUE)
      cat(sprintf("  wrote: %s (%.1f MB)\n", zip_path, file.size(zip_path) / 1e6))
      dir.create(exdir, showWarnings = FALSE, recursive = TRUE)
      unzip(zip_path, exdir = exdir)
      file.remove(zip_path)
      exdir
    }

    gt_root <- download_and_unzip("genotyping.zip", file.path(args$output_dir, "_genotyping"))

    for (pool_name in pools) {
      cat(sprintf("  --- pool: %s ---\n", pool_name))
      pool_dir <- file.path(args$output_dir, pool_name)
      dir.create(pool_dir, showWarnings = FALSE, recursive = TRUE)

      cr_root <- download_and_unzip(paste0(pool_name, ".zip"),
        file.path(args$output_dir, paste0("_", pool_name)))
      sce <- read_10x_h5(find_one(cr_root, "raw_feature_bc_matrix.h5", allow_gz = FALSE))
      rowData(sce)$species <- "mouse"
      colData(sce)$species <- "mouse"

      # rename to pool_id:barcode first: uns['genotype']$barcodes uses the final names
      sce <- set_pool_id(sce, pool_name)

      # allele counts + strain genotypes (adds colData genotyped / strain_published)
      gt <- read_mixed_genotype(sce, gt_root, pool_name)
      sce <- gt$sce
      # store counts again so the matrix carries the pool_id:barcode names (as for flex)
      counts(sce) <- counts(sce)

      write_pool_outputs(sce, pool_dir, pool_name,
        cleanup_paths = cr_root,
        pool_lookup = gt$pool_lookup,
        extra_uns = list(snp_info = gt$snp_info, genotype = gt$genotype))
    }
    unlink(gt_root, recursive = TRUE)

  }

  message("  writing properties.yaml ..")
  properties_path <- file.path(args$output_dir, paste0(args$name, "_properties.yaml"))
  write_yaml(
    list(
      batch_var     = args$batch_var,
      sample_var    = args$sample_var,
      labels_var    = args$labels_var,
      tenx_assay    = args$tenx_assay
    ),
    properties_path
  )
  cat(sprintf("  wrote: %s\n", properties_path))
}

if (sys.nframe() == 0L) {
  main()
}
