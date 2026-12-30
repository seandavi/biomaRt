#' Ensembl gene data from Parquet files
#'
#' Ensembl has retired its BioMart service. For the gene marts of Ensembl 116
#' and of GRCh37, \pkg{biomaRt} can answer queries without a BioMart server: it
#' downloads the tables a query needs from Hugging Face and runs the query on
#' your computer. [useMart()], [useEnsembl()], [getBM()] and the other functions
#' work as before. This backend is experimental.
#'
#' Each table is downloaded once and kept in a cache of its own, next to the
#' cache of query results. Most are small; the largest human one is 87 MB. See
#' [biomartCacheInfo()] for the location and size, and
#' `biomartCacheClear(tables = TRUE)` to delete them.
#'
#' Available datasets are human, mouse, rat, zebrafish, *Drosophila*,
#' *C. elegans* and yeast in Ensembl 116, and human on GRCh37 as of Ensembl 111.
#' Requests to `www.ensembl.org`, its mirrors and `jun2026.archive.ensembl.org`
#' use the first group; requests to `grch37.ensembl.org` use the second.
#' Sequences and [getLDS()] still need Ensembl's server.
#'
#' @section Options:
#' \describe{
#'   \item{`biomaRt.backend`}{`"auto"` (the default) uses the Parquet files where
#'   they cover the dataset and query, and the BioMart server for anything else.
#'   `"parquet"` never contacts a BioMart server and raises an error instead.
#'   `"http"` only uses the server. Set it before creating a `Mart` object;
#'   printing the object shows which source it uses. A failed download is always
#'   an error, never a reason to switch.}
#'   \item{`biomaRt.parquet_source`}{A directory with a local copy of the files,
#'   for use without internet access. It holds one folder per release, named as
#'   on Hugging Face: `ensembl-116`, `ensembl-grch37-111`.}
#' }
#'
#' @examplesIf interactive()
#' ensembl <- useEnsembl("genes", dataset = "hsapiens_gene_ensembl")
#' ensembl
#' getBM(
#'   attributes = c("ensembl_gene_id", "hgnc_symbol"),
#'   filters = "hgnc_symbol",
#'   values = c("TP53", "BRCA1"),
#'   mart = ensembl
#' )
#'
#' @name parquet-backend
NULL

## Ensembl mart tables as static Parquet files on Hugging Face.
##
## A release is a repository holding index.json (path, size and sha256 of every
## file), meta/ (what the BioMart server says about its marts, datasets,
## attributes and filters) and tables/<dataset>/. This file finds and caches
## those files; parquet_query.R answers queries from them.

## Each biomaRt version pins one build of each release: the commit fixes the
## index, and the index fixes every file.
.parquetReleases <- list(
  "116" = list(
    repo = "Bioconductor/ensembl-116",
    commit = "71d55f7c62fc42ea13614760c9edf51979968294",
    index = "08e7926f35a65a86e24047fe2b60986dc6ee884a285c5d64a56fb172b4eafd71"
  ),
  "grch37-111" = list(
    repo = "Bioconductor/ensembl-grch37-111",
    commit = "d8dbd7f604b200ed838bdb834e8432467c35c488",
    index = "48d667a17d0d21ac99e922ca4e321f6cfb7a898ce7d50df4e12c076062d7b1ef"
  )
)

.parquetHosts <- c(
  "www.ensembl.org" = "116",
  "useast.ensembl.org" = "116",
  "asia.ensembl.org" = "116",
  "jun2026.archive.ensembl.org" = "116",
  "grch37.ensembl.org" = "grch37-111"
)

## Parsed indexes and dataset configurations, for this session.
.parquetMemo <- new.env(parent = emptyenv())

.memo <- function(key, value) {
  if (is.null(.parquetMemo[[key]])) {
    assign(key, value, envir = .parquetMemo)
  }
  .parquetMemo[[key]]
}

.backendOption <- function() {
  backend <- getOption("biomaRt.backend", "auto")
  if (
    !is.character(backend) || !isTRUE(backend %in% c("auto", "parquet", "http"))
  ) {
    stop(
      "The option 'biomaRt.backend' must be \"auto\", \"parquet\" or \"http\".",
      call. = FALSE
    )
  }
  backend
}

## The Parquet release that stands in for a host, or NULL to use the server.
.parquetRelease <- function(host, backend = .backendOption()) {
  if (backend == "http") {
    return(NULL)
  }
  hostname <- httr2::url_parse(.cleanHostURL(host))$hostname
  release <- unname(.parquetHosts[hostname])
  if (!is.na(release)) {
    return(release)
  }
  if (backend == "parquet") {
    stop(
      "There are no Parquet files for ",
      hostname,
      ".\n",
      "Set options(biomaRt.backend = \"auto\") to use its BioMart server.",
      call. = FALSE
    )
  }
  NULL
}

## A local copy: a directory with one folder per release, e.g. ensembl-116/.
.parquetLocal <- function(release) {
  source <- getOption("biomaRt.parquet_source")
  if (is.null(source)) {
    return(NULL)
  }
  file.path(
    normalizePath(source, winslash = "/", mustWork = FALSE),
    basename(.parquetReleases[[release]]$repo)
  )
}

.parquetIndex <- function(release) {
  local <- .parquetLocal(release)
  .memo(paste("index", release, local), {
    path <- if (is.null(local)) {
      .fetchParquetFile(
        release,
        "index.json",
        .parquetReleases[[release]]$index
      )
    } else {
      file.path(local, "index.json")
    }
    if (!file.exists(path)) {
      stop(
        "No Parquet release found: ",
        path,
        " does not exist.",
        call. = FALSE
      )
    }
    files <- jsonlite::fromJSON(path)$files
    rownames(files) <- files$path
    files
  })
}

.inParquetIndex <- function(release, path) {
  path %in% .parquetIndex(release)$path
}

## Local path of one file of a release, downloading it on first use.
.parquetFile <- function(release, path) {
  local <- .parquetLocal(release)
  if (!is.null(local)) {
    return(file.path(local, path))
  }
  entry <- .parquetIndex(release)[path, ]
  .fetchParquetFile(release, path, entry$sha256, entry$size)
}

## Tables live beside the query cache, not in it: biomartCacheClear() is a
## common fix for a bad query and shouldn't cost a large download.
.parquetCacheLocation <- function() {
  paste0(sub("[/\\\\]+$", "", .biomartCacheLocation()), "-tables")
}

## BiocFileCache fails when another session creates the same cache at the same
## moment. By then the cache exists, so a second try opens it.
.openTableCache <- function() {
  open <- function(e) {
    BiocFileCache::BiocFileCache(.parquetCacheLocation(), ask = FALSE)
  }
  tryCatch(open(), error = open)
}

## Files are cached under their checksum, so a new build only downloads what
## changed. Parallel sessions may download the same file twice, but the rename
## is atomic and the bytes are the same, so neither sees a partial file.
#' @importFrom BiocFileCache bfcadd bfcquery
#' @noRd
.fetchParquetFile <- function(release, path, sha256, size = 0) {
  cache <- .parquetCacheLocation()
  dest <- file.path(cache, sha256)
  if (isTRUE(.parquetMemo[[dest]]) && file.exists(dest)) {
    return(dest)
  }
  bfc <- .openTableCache()
  known <- nrow(bfcquery(bfc, sha256, field = "rname", exact = TRUE)) > 0
  intact <- function(file) {
    file.exists(file) && identical(unname(tools::sha256sum(file)), sha256)
  }
  ## a session that was killed may have left a complete, unregistered file
  if (if (known) file.exists(dest) else intact(dest)) {
    if (!known) {
      bfcadd(bfc, rname = sha256, fpath = dest, action = "asis")
    }
    assign(dest, TRUE, envir = .parquetMemo)
    return(dest)
  }
  if (size > 1e7) {
    message(sprintf(
      "Downloading %s (%.0f MB). This happens once.",
      basename(path),
      size / 1e6
    ))
  }
  pin <- .parquetReleases[[release]]
  url <- sprintf(
    "https://huggingface.co/datasets/%s/resolve/%s/%s",
    pin$repo,
    pin$commit,
    path
  )
  part <- tempfile("part-", tmpdir = cache)
  on.exit(unlink(part))
  tryCatch(
    httr2::request(url) |>
      req_user_agent(.biomaRt_user_agent()) |>
      ## give up on a stalled download, not on a slow one
      req_options(
        connecttimeout = 30,
        low_speed_limit = 1000,
        low_speed_time = 60
      ) |>
      .req_retry_transient() |>
      req_perform(path = part),
    error = function(e) {
      stop(
        "Could not download ",
        url,
        "\n",
        conditionMessage(e),
        "\n",
        "Set options(biomaRt.backend = \"http\") to use Ensembl's BioMart server instead.",
        call. = FALSE
      )
    }
  )
  if (!intact(part)) {
    stop(
      "The download of ",
      url,
      " is corrupt. Please try again.",
      call. = FALSE
    )
  }
  ## Windows can't replace a file another session has open, but then it's there
  if (!suppressWarnings(file.rename(part, dest)) && !intact(dest)) {
    stop("Could not write to ", cache, call. = FALSE)
  }
  if (!known) {
    bfcadd(bfc, rname = sha256, fpath = dest, action = "asis")
  }
  assign(dest, TRUE, envir = .parquetMemo)
  dest
}

## What the server would answer to a metadata request, or NULL to ask it.
.parquetMetadata <- function(host, backend, type, mart = NULL, dataset = NULL) {
  release <- .parquetRelease(host, backend)
  if (is.null(release)) {
    return(NULL)
  }
  file <- switch(
    type,
    registry = "registry.xml",
    datasets = sprintf("datasets.%s.txt", mart),
    sprintf("%s.%s.txt", type, dataset)
  )
  path <- paste0("meta/", file, ".gz")
  if (!.inParquetIndex(release, path)) {
    if (backend == "parquet") {
      stop(
        "The Parquet files for Ensembl ",
        release,
        " do not include ",
        if (type == "datasets") mart else dataset,
        ".\n",
        "Set options(biomaRt.backend = \"auto\") to use Ensembl's BioMart server for it.",
        call. = FALSE
      )
    }
    return(NULL)
  }
  con <- gzfile(.parquetFile(release, path), encoding = "UTF-8")
  on.exit(close(con))
  paste0(paste(readLines(con, warn = FALSE), collapse = "\n"), "\n")
}

## Do queries on this mart's dataset go to the Parquet files?
.usesParquet <- function(mart) {
  backend <- martBackend(mart)
  if (backend == "http" || !nzchar(martDataset(mart))) {
    return(FALSE)
  }
  release <- .parquetRelease(martHost(mart), backend)
  path <- sprintf("meta/configuration.%s.xml.gz", martDataset(mart))
  !is.null(release) && .inParquetIndex(release, path)
}

.checkBackend <- function(mart) {
  if (martBackend(mart) == "parquet" && !.usesParquet(mart)) {
    stop(
      "There are no Parquet files for ",
      martDataset(mart),
      ".\n",
      "Set options(biomaRt.backend = \"auto\") to use its BioMart server.",
      call. = FALSE
    )
  }
}
