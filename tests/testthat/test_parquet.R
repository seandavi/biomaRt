## A tiny release: two marts' worth of metadata and three tables, written with
## DuckDB so the tests run without a network connection.
skip_if_not_installed("duckdb")

release <- withr::local_tempdir(.local_envir = testthat::teardown_env())
dir <- file.path(release, "ensembl-116")
ds <- "hsapiens_gene_ensembl"
main <- paste0(ds, "__gene__main")
trans <- paste0(ds, "__transcript__main")
exon <- paste0(ds, "__exon_transcript__dm")
dir.create(file.path(dir, "tables", ds), recursive = TRUE)
dir.create(file.path(dir, "meta"))

local({
  gz <- function(name, lines) {
    con <- gzfile(file.path(dir, "meta", paste0(name, ".gz")), "w")
    on.exit(close(con))
    writeLines(lines, con)
  }
  mart <- function(name, label) {
    sprintf(
      '<MartURLLocation database="d" displayName="%s" host="h" name="%s" path="/biomart/martservice" port="80" serverVirtualSchema="default" visible="1" />',
      label,
      name
    )
  }
  gz(
    "registry.xml",
    c(
      "<MartRegistry>",
      mart("ENSEMBL_MART_ENSEMBL", "Ensembl Genes 116"),
      mart("ENSEMBL_MART_SNP", "Ensembl Variation 116"),
      "</MartRegistry>"
    )
  )
  gz(
    "datasets.ENSEMBL_MART_ENSEMBL.txt",
    paste(
      "TableSet",
      c(ds, "btaurus_gene_ensembl"),
      c("Human genes", "Cow genes"),
      1,
      "v1",
      200,
      50000,
      "default",
      "2026",
      sep = "\t"
    )
  )
  a <- c(
    "ensembl_gene_id",
    "symbol",
    "score",
    "ensembl_exon_id",
    "cds_start",
    "gene_exon",
    "variant"
  )
  label <- c(
    "Gene ID",
    "Symbol",
    "Score",
    "Exon ID",
    "CDS start",
    "Exon sequence",
    "Variant"
  )
  gz(
    paste0("attributes.", ds, ".txt"),
    paste(a, label, "", "feature_page", sep = "\t")
  )
  f <- c("ensembl_gene_id", "symbol", "score", "with_symbol")
  gz(
    paste0("filters.", ds, ".txt"),
    paste(
      f,
      f,
      "[]",
      "",
      "filters",
      c("id_list", "id_list", "text", "boolean"),
      "=",
      sep = "\t"
    )
  )
  attribute <- function(name, label, table, field, key, extra = "") {
    sprintf(
      '<AttributeDescription internalName="%s" displayName="%s" tableConstraint="%s" field="%s" key="%s" %s/>',
      name,
      label,
      table,
      field,
      key,
      extra
    )
  }
  filter <- function(name, field, type) {
    sprintf(
      '<FilterDescription internalName="%s" tableConstraint="main" field="%s" key="gene_key" qualifier="=" type="%s"/>',
      name,
      field,
      type
    )
  }
  gz(
    paste0("configuration.", ds, ".xml"),
    c(
      sprintf('<DatasetConfig dataset="%s">', ds),
      sprintf(
        "<MainTable>%s</MainTable><MainTable>%s</MainTable><Key>gene_key</Key><Key>transcript_key</Key>",
        main,
        trans
      ),
      '<FilterPage internalName="filters"><FilterGroup><FilterCollection>',
      filter("ensembl_gene_id", "stable_id", "list"),
      filter("symbol", "symbol", "list"),
      filter("score", "score", "text"),
      filter("with_symbol", "symbol", "boolean"),
      "</FilterCollection></FilterGroup></FilterPage>",
      '<AttributePage internalName="feature_page"><AttributeGroup><AttributeCollection>',
      attribute(a[1], label[1], "main", "stable_id", "gene_key"),
      attribute(a[2], label[2], "main", "symbol", "gene_key"),
      attribute(a[3], label[3], "main", "score", "gene_key"),
      attribute(a[4], label[4], exon, "exon_id", "transcript_key"),
      attribute(a[5], label[5], exon, "cds_start", "transcript_key"),
      attribute(
        a[6],
        label[6],
        "",
        "",
        "",
        'pointerDataset="hsapiens_genomic_sequence" pointerInterface="default" pointerAttribute="gene_exon"'
      ),
      attribute(a[7], label[7], "too_large__dm", "name", "transcript_key"),
      "</AttributeCollection></AttributeGroup></AttributePage></DatasetConfig>"
    )
  )
  con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  types <- character()
  table <- function(name, columns, rows, types_) {
    DBI::dbExecute(
      con,
      sprintf(
        "COPY (SELECT * FROM (VALUES %s) t(%s)) TO '%s/tables/%s/%s.parquet' (FORMAT parquet)",
        rows,
        toString(columns),
        dir,
        ds,
        name
      )
    )
    types <<- c(types, paste(name, columns, types_, sep = "\t"))
  }
  genes <- "('G1', 'Abc', 5, 1), ('G2', NULL, 10, 2), ('G3', 'it''s 5\" long', 20, 3)"
  table(
    main,
    c("stable_id", "symbol", "score", "gene_key"),
    genes,
    c("varchar", "varchar", "int", "int")
  )
  table(
    trans,
    c("stable_id", "symbol", "score", "gene_key", "transcript_key"),
    "('G1', 'Abc', 5, 1, 1), ('G1', 'Abc', 5, 1, 2), ('G2', NULL, 10, 2, 3)",
    c("varchar", "varchar", "int", "int", "int")
  )
  table(
    exon,
    c("transcript_key", "exon_id", "cds_start"),
    "(1, 'E1', 1), (2, 'E1', 7), (3, 'E2', NULL)",
    c("int", "varchar", "int")
  )
  table(
    paste0(exon, ".slim"),
    c("transcript_key", "exon_id"),
    "(1, 'E1'), (2, 'E1'), (3, 'E2')",
    c("int", "varchar")
  )
  gz(paste0("types.", ds, ".tsv"), types)
  files <- list.files(dir, recursive = TRUE)
  jsonlite::write_json(
    list(format = 1, files = data.frame(path = files, size = 1, sha256 = "x")),
    file.path(dir, "index.json"),
    auto_unbox = TRUE
  )
})

local_parquet <- function(backend = "parquet", env = parent.frame()) {
  withr::local_options(
    biomaRt.backend = backend,
    biomaRt.parquet_source = release,
    .local_envir = env
  )
}

test_that("getBM() is answered from the tables", {
  local_parquet()
  mart <- useMart("ensembl", ds)
  expect_true(.usesParquet(mart))
  expect_output(show(mart), "Parquet")
  expect_equal(mart@version, "Ensembl Genes 116")

  res <- getBM(
    c("ensembl_gene_id", "score"),
    "ensembl_gene_id",
    c("g1", "G2"),
    mart
  )
  expect_equal(
    res,
    data.frame(ensembl_gene_id = c("G1", "G2"), score = c(5L, 10L)),
    ignore_attr = TRUE
  )
  expect_equal(getBM("ensembl_gene_id", "with_symbol", FALSE, mart)[[1]], "G2")
  expect_equal(nrow(getBM("ensembl_gene_id", "symbol", "none", mart)), 0)
  ## a table joined on the transcript key, without duplicates
  expect_equal(
    nrow(getBM(c("ensembl_gene_id", "ensembl_exon_id"), mart = mart)),
    2
  )
  expect_equal(
    nrow(getBM(c("ensembl_gene_id", "cds_start"), "symbol", "abc", mart)),
    2
  )
  expect_equal(select(mart, "G1", "symbol", "ensembl_gene_id")$symbol, "Abc")
})

test_that("a stray quote in a value doesn't send the query to the server", {
  local_parquet()
  res <- getBM(
    c("ensembl_gene_id", "symbol"),
    "ensembl_gene_id",
    "G3",
    useMart("ensembl", ds),
    quote = "\""
  )
  expect_equal(res$symbol, "it's 5\" long")
  ## nor does it swallow the rows after it
  expect_equal(
    nrow(getBM(c("symbol", "ensembl_gene_id"), mart = useMart("ensembl", ds))),
    3
  )
})

test_that("exon queries use the small table when it has the columns", {
  local_parquet()
  mart <- useMart("ensembl", ds)
  tables <- function(attribute) {
    seen <- character()
    xml <- sprintf(
      '<Query><Dataset name="%s"><Attribute name="%s"/></Dataset></Query>',
      ds,
      attribute
    )
    bm_plan(.parquetDataset(mart), xml, function(t) {
      seen <<- c(seen, t)
      t
    })
    seen
  }
  expect_equal(tables("ensembl_exon_id"), c(trans, paste0(exon, ".slim")))
  expect_equal(tables("cds_start"), c(trans, exon))
})

test_that("filter values never reach the SQL as code", {
  local_parquet()
  mart <- useMart("ensembl", ds)
  expect_equal(
    nrow(getBM("ensembl_gene_id", "symbol", "x') OR ('1'='1", mart)),
    0
  )
  for (v in c("5) OR (1=1", "Inf", "1d5", "NaN")) {
    expect_no_error(res <- getBM("ensembl_gene_id", "score", v, mart))
    expect_lte(nrow(res), 1)
  }
})

test_that("values with special characters are valid XML", {
  local_parquet()
  mart <- useMart("ensembl", ds)
  expect_equal(
    nrow(getBM("ensembl_gene_id", "symbol", c("A&B", "&B;", "<x>"), mart)),
    0
  )
  expect_match(
    .createFilterXMLchunk(list(symbol = "A&B &lt;"), mart),
    "A&amp;B &lt;",
    fixed = TRUE
  )
})

test_that("a local release works without a results cache", {
  local_parquet()
  cache <- file.path(withr::local_tempdir(), "unused")
  withr::local_envvar(BIOMART_CACHE = cache)
  mart <- useEnsembl("genes", ds)
  expect_equal(nrow(getBM("ensembl_gene_id", mart = mart)), 3)
  expect_equal(listEnsembl()$version[1], "Ensembl Genes 116")
  expect_equal(listEnsembl(version = 116)$version[1], "Ensembl Genes 116")
  expect_false(dir.exists(cache))
})

test_that("a strict mart never falls back when the files change", {
  local_parquet()
  mart <- useMart("ensembl", ds)
  other <- withr::local_tempdir()
  dir.create(file.path(other, "ensembl-116"))
  writeLines(
    '{"files":[{"path":"x","size":1,"sha256":"x"}]}',
    file.path(other, "ensembl-116", "index.json")
  )
  withr::local_options(biomaRt.parquet_source = other)
  expect_error(getBM("ensembl_gene_id", mart = mart), "no Parquet files")
})

test_that("tables are cached beside the results cache, not in it", {
  withr::local_envvar(BIOMART_CACHE = "/some/cache/")
  expect_equal(.parquetCacheLocation(), "/some/cache-tables")
})

test_that("\"parquet\" raises an error for what the files don't cover", {
  local_parquet()
  expect_error(
    useMart("ensembl", "btaurus_gene_ensembl"),
    "do not include|no Parquet files"
  )
  expect_error(
    useMart("plants_mart", host = "https://plants.ensembl.org"),
    "no Parquet files"
  )
  mart <- useMart("ensembl", ds)
  expect_error(
    getBM("gene_exon", "ensembl_gene_id", "G1", mart),
    "do not cover 'gene_exon'"
  )
  expect_error(getBM("variant", mart = mart), "do not cover 'variant'")
  expect_error(
    getLDS(
      "ensembl_gene_id",
      mart = mart,
      attributesL = "ensembl_gene_id",
      martL = mart
    ),
    "linked datasets"
  )
  other <- mart
  other@backend <- "http"
  for (m in list(list(mart, other), list(other, mart))) {
    expect_error(
      getLDS(
        "ensembl_gene_id",
        mart = m[[1]],
        attributesL = "ensembl_gene_id",
        martL = m[[2]]
      ),
      "linked datasets"
    )
  }
  expect_error(.submitQueryXML("x", "y", list()))
})

test_that("\"auto\" asks the server for what the files don't cover", {
  local_parquet("auto")
  ## the server is mocked, and has no recording for these requests
  expect_error(
    useMart("ensembl", "btaurus_gene_ensembl"),
    class = "httptest2_request"
  )
  mart <- useMart("ensembl", ds)
  ## also when the mart was already using the files for another dataset
  expect_error(
    useDataset("btaurus_gene_ensembl", mart),
    class = "httptest2_request"
  )
  expect_message(
    expect_error(
      getBM("gene_exon", "ensembl_gene_id", "G1", mart, useCache = FALSE),
      class = "httptest2_request"
    ),
    "asking Ensembl's BioMart server"
  )
})

test_that("the backend option is checked, and \"http\" ignores the files", {
  withr::local_options(biomaRt.backend = "parquett")
  expect_error(.parquetRelease("www.ensembl.org"), "must be")
  expect_null(.parquetRelease("www.ensembl.org", "http"))
  expect_equal(
    .parquetRelease(
      "https://grch37.ensembl.org:443/biomart/martservice?redirect=no",
      "auto"
    ),
    "grch37-111"
  )
})

test_that("downloads are verified, and cached by checksum", {
  withr::local_envvar(
    BIOMART_CACHE = file.path(withr::local_tempdir(), "cache")
  )
  body <- charToRaw("table")
  sha <- unname(tools::sha256sum(bytes = body))
  calls <- 0
  local_mocked_bindings(req_perform = function(req, path, ...) {
    calls <<- calls + 1
    writeBin(body, path)
  })
  expect_error(.fetchParquetFile("116", "f", strrep("0", 64)), "corrupt")
  path <- .fetchParquetFile("116", "f", sha)
  expect_equal(readBin(path, "raw", 10), body)
  rm(list = path, envir = .parquetMemo) # as in a new session
  expect_equal(.fetchParquetFile("116", "f", sha), path)
  ## a file that was never registered is adopted if intact, replaced if not
  forget <- function() {
    rm(list = path, envir = .parquetMemo)
    bfc <- BiocFileCache::BiocFileCache(.parquetCacheLocation(), ask = FALSE)
    file.copy(path, keep <- tempfile())
    BiocFileCache::bfcremove(bfc, BiocFileCache::bfcquery(bfc, sha)$rid)
    file.copy(keep, path)
  }
  forget()
  expect_equal(.fetchParquetFile("116", "f", sha), path)
  expect_equal(calls, 2)
  forget()
  writeLines("partial", path)
  expect_equal(readBin(.fetchParquetFile("116", "f", sha), "raw", 10), body)
  expect_equal(calls, 3)
  expect_message(biomartCacheInfo(), "Ensembl tables")
  suppressMessages(biomartCacheClear(tables = TRUE))
  expect_false(file.exists(path))
})
