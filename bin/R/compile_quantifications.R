## REQUIRED NOTICE: Copyright (c) 2020-2023, Regents of the University of California
## All rights reserved. https://polyformproject.org/licenses/noncommercial/1.0.0
##
## This software was developed by the Daniel Kim lab at the University of California, Santa Cruz.
## Authors: Roman E. Reggiardo, Vikas Peddu, Alex D. Hill
##
## The licensor grants you a copyright license for the software to do everything you might do with
## the software that would otherwise infringe the licensor’s copyright in it for any permitted
## purpose.
##
## As far as the law allows, the software comes as is, without any warranty or condition, and the
## licensor will not be liable to you for any damages arising out of these terms or the use or
## nature of the software, under any kind of legal claim.

suppressPackageStartupMessages({
    library(argparse)
    library(tidyr)
    library(dplyr)
    library(purrr)
    library(stringr)
    library(readr)
    library(tximeta)
    library(fishpond)
    library(AnnotationDbi)
    library(BiocFileCache)
    library(SummarizedExperiment)
    library(HDF5Array)
    library(DESeq2)
})

read_map <- function(reference_dir, class = TRUE) {
    reference_dir %>%
        list.files(full.names = TRUE) %>%
        stringr::str_subset("complete_map.tx2g") %>%
        readr::read_csv(
            col_names = TRUE,
            progress = FALSE,
            show_col_types = FALSE
        ) %>%
        as.data.frame() %>%
        dplyr::select(dplyr::any_of(c(
            "gene_id",
            "gene_name",
            "gene_biotype",
            "source_gene"
        ))) %>%
        dplyr::distinct() %>%
        return()
}

get_quant_files <- function(path, seqs) {
    files <- ""
    if (seqs == "short") {
        files <- file.path(path, "quant.sf")
    } else if (seqs == "long") {
        files <- file.path(path, paste0(basename(path), ".quant"))
    } else if (seqs == "single-cell") {
        files <- file.path(path)
    }
    files
}

get_ranges <- function(txdb, txome_info) {
    range_path <- paste0("gene", "Rngs-", basename(txome_info$gtf))
    range_counts <- getTximetaBFC() %>%
        list.files(full.names = TRUE) %>%
        str_subset(range_path)
    if (length(range_counts) == 0) {
        ranges <- genes(txdb, single.strand.genes.only = FALSE)
        saveRDS(
            object = ranges,
            file = file.path(getTximetaBFC(), paste0(range_path, ".rds"))
        )
    } else {
        ranges <- readRDS(range_counts)
    }
    ranges
}

check_transcripts <- function(assays, ranges) {
    assay_names <- rownames(assays[["counts"]])
    transcripts <- assay_names %in% names(ranges)

    if (!all(transcripts)) {
        if (all(!transcripts)) {
            ## Missing ALL
            stop("All quantified transcripts are missing from gtf")
        } else {
            ## Missing some
            warning(paste0(
                "The annotation is missing some of the transcripts quantified. (",
                sum(!(assay_names %in% names(ranges))),
                "/",
                length(assay_names),
                ")\nDropping missing transcripts...\n",
                paste0(
                    "[",
                    head(assay_names[!(assay_names %in% ranges)], 3),
                    ifelse(
                        sum(!(assay_names %in% names(ranges))) > 3,
                        ", ...",
                        ""
                    ),
                    "]\n",
                    collapse = ", "
                )
            ))
            for (as in names(assays)) {
                assays[[as]] <- assays[[as]][
                    assay_names %in% names(ranges),
                    ,
                    drop = FALSE
                ]
            }
        }
    }
    assays
}

collapse_hosted <- function(counts) {
    ## Host-tagged repeat loci (<repName>@<gene_id>, see make_splintr_transcripts.R)
    ## are counted once by alevin-fry. Here each one is summed into its repeat
    ## (counts) and returned to its host gene's unspliced count (unspliced), and
    ## the intronic share of every repeat is kept in its own assay (hosted).
    ## counts and unspliced therefore share these UMIs and must not be added.
    features <- rownames(counts)
    hosted <- grepl("@", features, fixed = TRUE)
    if (!any(hosted)) {
        return(counts)
    }
    message("...collapsing ", sum(hosted), " host-tagged repeat features")
    collapsed <- sub("@.*$", "", features)
    feature_levels <- unique(collapsed)
    hosts <- match(sub("^.*@", "", features[hosted]), feature_levels)
    if (any(is.na(hosts))) {
        stop("Host genes missing from the quantified features: ",
             paste(head(unique(sub("^.*@", "", features[hosted])[is.na(hosts)]), 3), collapse = ", "))
    }
    to_repeat <- Matrix::fac2sparse(factor(collapsed, levels = feature_levels))
    to_host <- Matrix::sparseMatrix(
        i = hosts,
        j = which(hosted),
        x = 1,
        dims = dim(to_repeat)
    )
    spliced <- SummarizedExperiment::assay(counts, "counts")
    unspliced <- SummarizedExperiment::assay(counts, "unspliced")
    assays <- list(
        counts = to_repeat %*% spliced,
        unspliced = to_repeat %*% unspliced + to_host %*% spliced,
        hosted = to_repeat %*% (Matrix::Diagonal(x = as.numeric(hosted)) %*% spliced)
    )
    assays <- lapply(assays, function(assay) {
        dimnames(assay) <- list(feature_levels, colnames(counts))
        methods::as(assay, "CsparseMatrix")
    })
    collapsed_counts <- SingleCellExperiment::SingleCellExperiment(
        assays = assays,
        colData = SummarizedExperiment::colData(counts),
        rowData = S4Vectors::DataFrame(
            gene_ids = feature_levels,
            row.names = feature_levels
        ),
        metadata = S4Vectors::metadata(counts)
    )
    collapsed_counts
}

summarize_genes <- function(transcript_quants, txdb) {
    txome_info <- metadata(transcript_quants)$txomeInfo
    tx2gene <- select(txdb, keys(txdb, "TXNAME"), "GENEID", "TXNAME")
    ranges <- get_ranges(txdb, txome_info)
    seqinfo(ranges) <- seqinfo(transcript_quants)
    tx_tmp <- list(
        abundance = assays(transcript_quants)[["abundance"]],
        counts = assays(transcript_quants)[["counts"]],
        length = assays(transcript_quants)[["length"]],
        countsFromAbundance = "no"
    )
    inferential_indexes <- grep("infRep", assayNames(transcript_quants))
    if (length(inferential_indexes) > 0) {
        replicates <- list(assays(transcript_quants)[inferential_indexes])
        tx_tmp <- c(tx_tmp, inf_reps = replicates)
    }
    agg_transcript_quants <- summarizeToGene(
        object = tx_tmp,
        tx2gene = tx2gene
    )
    assays <- agg_transcript_quants[c("counts", "abundance", "length")]
    if (length(inferential_indexes) > 0) {
        assays <- c(assays, inf_reps)
    }
    assays <- check_transcripts(assays, ranges)
    ranges <- ranges[rownames(assays[["counts"]])]
    transcript_ids <- CharacterList(split(tx2gene$TXNAME, tx2gene$GENEID))
    if (all(names(ranges) %in% names(transcript_ids))) {
        transcript_ids <- transcript_ids[names(ranges)]
        mcols(ranges)$tx_ids <- transcript_ids
    }
    if ("hasDuplicate" %in% colnames(mcols(transcript_quants))) {
        stopifnot(all(rownames(transcript_quants) %in% tx2gene[, 1]))
        tx2gene_filter <- tx2gene[
            match(rownames(transcript_quants), tx2gene[, 1]),
        ]
        duplicates <- LogicalList(split(
            mcolds(transcript_quants)$hasDuplicate,
            tx2gene_filter$GENEID
        ))
        mcols(ranges)$numDupObjects <- sum(duplicates)
    }
    metadata <- metadata(transcript_quants)
    metadata$countsFromAbundance <- "no"
    metadata$level <- "gene"
    gene_quants <- SummarizedExperiment(
        assays = assays,
        rowRanges = ranges,
        metadata = metadata,
        colData = colData(transcript_quants)
    )
    gene_quants
}

compile_quants <- function(quants, reference, metadata, transcripts, seqs) {
    message("Matching quantifications to the metadata sheet...")
    conditions <- metadata %>%
        readr::read_csv(
            progress = FALSE,
            show_col_types = FALSE
        ) %>%
        dplyr::mutate(dplyr::across(dplyr::where(is.character), as.factor))
    colnames(conditions)[1] <- "prefix"
    conditions$prefix <- as.character(conditions$prefix)

    cache <- paste0(reference, "/.bfccache")
    bfc <- BiocFileCache::BiocFileCache(cache)
    tximeta::setTximetaBFC(cache)

    # Quant jobs must only READ the reference cache: tximeta registers
    # txpRngs-<gtf> on first use with no lock, so jobs that start together on a
    # new reference leave duplicate entries and every later job fails in
    # bfcrpath(). prepare_tximeta_cache.R (run by link_transcriptome) builds
    # these entries ahead of time and repairs a cache that has duplicates.
    cache_info <- BiocFileCache::bfcinfo(bfc) %>%
        as.data.frame()
    if (anyDuplicated(cache_info$rname)) {
        stop(
            "The tximeta cache ", cache, " has duplicate entries (",
            paste(unique(cache_info$rname[duplicated(cache_info$rname)]), collapse = ", "),
            "), most likely left by compile jobs that ran at the same time on a new reference.\n",
            "With no CREATE job running, repair it with:\n",
            "  Rscript bin/R/prepare_tximeta_cache.R --cache ", cache
        )
    }
    if (!any(startsWith(cache_info$rname, "txpRngs-"))) {
        warning(
            "No prebuilt transcript ranges in ", cache, "; tximeta will build them now. ",
            "Run bin/R/prepare_tximeta_cache.R --cache ", cache,
            " before running jobs in parallel on this reference."
        )
    }

    message("Loading TxDb...")
    txdb <- cache_info %>%
        dplyr::filter(
            endsWith(rname, "_annotation.gtf.gz"),
            !grepl("^(txp|exon|cds|gene)Rngs-", rname)
        ) %>%
        dplyr::slice_head(n = 1) %>%
        dplyr::select(rpath) %>%
        dplyr::pull() %>%
        AnnotationDbi::loadDb()

    message("Loading biotypes...")
    biotypes <- read_map(reference)

    message("Compiling quantifications...")
    message("...reading quant files")
    libraries <- list(
        "short" = "salmon",
        "long" = "oarfish",
        "single-cell" = "alevin"
    )
    type <- libraries[[seqs]]
    samples <- quants %>%
        list.files(full.names = TRUE) %>%
        lapply(function(path) {
            quant <- get_quant_files(path, seqs)
            sample <- basename(path)
            name_list <- tibble::lst("files" = quant, "names" = sample)
        }) %>%
        dplyr::bind_rows() %>%
        as.data.frame() %>%
        {
            cat(paste0("Found ", .$files, "\n"))
            .
        } %>%
        dplyr::cross_join(conditions) %>%
        dplyr::filter(stringr::str_starts(names, stringr::fixed(prefix))) %>%
        dplyr::group_by(prefix) %>%
        dplyr::mutate(matches = dplyr::n()) %>%
        dplyr::ungroup() %>%
        {
            if (any(.$matches > 1)) {
                cat("Non-unique prefixes detected:\n")
                . %>%
                    dplyr::filter(matches > 1) %>%
                    dplyr::pull(prefix) %>%
                    unique() %>%
                    print()
                stop("Please ensure all prefixes are unique")
            }
            .
        } %>%
        dplyr::slice(1, .by = "prefix") %>%
        dplyr::select(-matches) %>%
        dplyr::mutate(names = prefix, prefix = NULL)

    if (seqs == "single-cell") {
        quants <- apply(samples, 1, function(sample) {
            message("...processing ", sample[["names"]])
            counts <- fishpond::loadFry(
                sample[["files"]],
                outputFormat = list(counts = c("S", "A"), unspliced = c("U"))
            ) %>%
                collapse_hosted()
            names = colnames(counts)
            if (nrow(samples) > 1) {
                names = paste(sample["names"], names, sep = "_")
            }
            SummarizedExperiment::colData(counts) <-
                SummarizedExperiment::colData(counts) %>%
                as.data.frame() %>%
                dplyr::mutate(
                    sample = sample[["names"]],
                    names = names
                ) %>%
                dplyr::left_join(conditions, by = c("sample" = "prefix")) %>%
                magrittr::set_rownames(.$names) %>%
                S4Vectors::DataFrame()
            SummarizedExperiment::rowData(counts) <-
                SummarizedExperiment::rowData(counts) %>%
                as.data.frame() %>%
                dplyr::left_join(
                    biotypes,
                    multiple = "any",
                    by = c("gene_ids" = "gene_id")
                ) %>%
                magrittr::set_rownames(.$gene_ids) %>%
                S4Vectors::DataFrame()
            counts
        }) %>%
        purrr::reduce(SummarizedExperiment::cbind)

        dir.create(file.path("counts"))
        starttime <- Sys.time()
        HDF5Array::saveHDF5SummarizedExperiment(
            quants,
            dir = "counts",
            replace = TRUE,
            as.sparse = TRUE,
            chunkdim = c(min(nrow(quants), 10000), min(ncol(quants), 10000)),
            verbose = TRUE
        )
        endtime <- Sys.time()
        message(
            "Compiled ",
            nrow(samples),
            " datasets in ",
            round(difftime(endtime, starttime, units = "secs"), 2),
            " seconds"
        )
    } else {
        message("...gathering transcript quantifications")
        quants <- tximeta::tximeta(
            samples,
            type = type,
            txOut = TRUE,
            skipMeta = FALSE,
            dropInfReps = TRUE
        )
        if (transcripts) {
            message("...saving transcript quantifications")
            HDF5Array::saveHDF5SummarizedExperiment(
                quants,
                dir = "tx_counts",
                replace = TRUE,
                verbose = TRUE
            )
        }

        message("Summarizing genes...")
        gene_quants <- summarize_genes(quants, txdb)
        SummarizedExperiment::rowData(
            gene_quants
        ) <- SummarizedExperiment::rowData(gene_quants) %>%
            as.data.frame() %>%
            dplyr::left_join(biotypes, multiple = "any", by = "gene_id") %>%
            S4Vectors::DataFrame()

        message("...saving gene quantifications")
        HDF5Array::saveHDF5SummarizedExperiment(
            gene_quants,
            dir = "counts",
            replace = TRUE,
            verbose = TRUE
        )
    }
    message("Done!")
}

main <- function() {
    parser <- argparse::ArgumentParser()
    parser$add_argument(
        "-q",
        "--quants",
        action = "store",
        help = "The quantification directory"
    )
    parser$add_argument(
        "-r",
        "--reference",
        action = "store",
        help = "The CREATE reference"
    )
    parser$add_argument(
        "-m",
        "--metadata",
        action = "store",
        help = "The metadata samplesheet with prefixes and conditions"
    )
    parser$add_argument(
        "-s",
        "--seqs",
        action = "store",
        default = "short",
        required = FALSE,
        help = "The sequence type (short/long/single-cell)"
    )
    parser$add_argument(
        "-t",
        "--transcripts",
        action = "store_true",
        default = FALSE,
        required = FALSE,
        help = "Export a transcript-level quantification"
    )
    args <- parser$parse_args()

    compile_quants(
        args$quants,
        args$reference,
        args$metadata,
        args$transcripts,
        args$seqs
    )
}
main()
