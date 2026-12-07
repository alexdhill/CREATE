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

## Prepare the tximeta cache of a CREATE reference (<ref>/.bfccache) so that
## quantification only ever READS it.
##
## At quant time tximeta looks up "txpRngs-<gtf>" in the cache and, if it is
## missing, builds it from the TxDb (minutes for a repeat-aware TxDb) and then
## registers it. There is no lock between the lookup and the registration, so
## compile jobs that start together on a freshly built reference each register
## their own copy, and every later job fails with
##   bfcrpath(bfc, rnames = rngsName): not all 'rnames' found or unique.
## compile_quantifications.R writes "geneRngs-<gtf>.rds" into the same
## directory the same way. This script builds both once, ahead of time:
##
##   1. removes every derived range entry (txp/exon/cds/geneRngs-*), including
##      duplicates left by concurrent jobs, and any loose geneRngs-*.rds;
##   2. checks the cache holds exactly one TxDb;
##   3. builds txpRngs-<gtf> with tximeta's own code, and geneRngs-<gtf>.rds
##      exactly as compile_quantifications.R does.
##
## Run it on an existing reference with no compile job running:
##   Rscript bin/R/prepare_tximeta_cache.R --cache /path/to/HG38v49.crt/.bfccache
## link_transcriptome.nf runs it on every new reference.

suppressPackageStartupMessages({
    library(argparse)
    library(BiocFileCache)
    library(tximeta)
    library(GenomicFeatures)
    library(AnnotationDbi)
})

prepare_tximeta_cache <- function(cache) {
    cache <- normalizePath(cache, mustWork = TRUE)
    bfc <- BiocFileCache(cache, ask = FALSE)
    setTximetaBFC(cache)

    info <- as.data.frame(bfcinfo(bfc))
    derived <- grepl("^(txp|exon|cds|gene)Rngs-", info$rname)
    if (any(derived)) {
        message("Removing ", sum(derived), " derived range entr",
                ifelse(sum(derived) == 1, "y", "ies"), ": ",
                paste(unique(info$rname[derived]), collapse = ", "))
        bfcremove(bfc, info$rid[derived])
    }
    loose <- list.files(cache, pattern = "^geneRngs-.*\\.rds$", full.names = TRUE)
    if (length(loose) > 0) {
        message("Removing ", length(loose), " unregistered geneRngs file(s)")
        unlink(loose)
    }

    info <- as.data.frame(bfcinfo(bfc))
    txdbs <- info[grepl("\\.gtf(\\.gz)?$", info$rname), ]
    if (nrow(txdbs) != 1 || anyDuplicated(txdbs$rname)) {
        stop("expected exactly one TxDb in ", cache, ", found ", nrow(txdbs),
             " (", paste(txdbs$rname, collapse = ", "), "); rebuild the reference")
    }
    gtf <- txdbs$rname[1]
    message("TxDb: ", gtf)
    txdb <- loadDb(txdbs$rpath[1])

    # tximeta's own builder, so the cached object is exactly what tximeta()
    # would make (CREATE linked txomes have source = "CREATE")
    message("Building transcript ranges...")
    invisible(tximeta:::getRanges(
        txdb = txdb,
        txomeInfo = list(gtf = gtf, source = "CREATE"),
        type = "txp"
    ))
    # compile_quantifications.R get_ranges(): a plain file, not a cache entry
    message("Building gene ranges...")
    saveRDS(
        object = genes(txdb, single.strand.genes.only = FALSE),
        file = file.path(cache, paste0("geneRngs-", basename(gtf), ".rds"))
    )

    info <- as.data.frame(bfcinfo(bfc))
    stopifnot(!anyDuplicated(info$rname))
    message("Cache ready: ", paste(info$rname, collapse = ", "))
}

main <- function() {
    parser <- ArgumentParser()
    parser$add_argument(
        "-c", "--cache",
        action = "store",
        required = TRUE,
        help = "The .bfccache directory of a CREATE reference"
    )
    args <- parser$parse_args()
    prepare_tximeta_cache(args$cache)
}
main()
