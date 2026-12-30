## Answers BioMart query XML from Parquet mart tables with DuckDB: the
## DatasetConfig says which table and column each attribute and filter uses.
## Behavior follows BioMart's own, quirks included; the conformance suite is in
## https://github.com/seandavi/bioc-biomart. One gene dataset per query:
## sequences and linked datasets are left to the server.

usage <- function(...) {
  stop(
    "Query ERROR: caught BioMart::Exception::Usage: ",
    sprintf(...),
    call. = FALSE
  )
}
attr_of <- function(x, k) {
  v <- xml2::xml_attr(x, k)
  v[is.na(v)] <- ""
  v
}

# Non-hidden <tag> leaves of every visible page's group/collection tree.
leaves <- function(doc, page, tag, more = "") {
  v <- "[not(@hidden='true')]"
  xml2::xml_find_all(
    doc,
    sprintf("/*/%s%s/*%s/*%s/%s%s%s", page, v, v, v, tag, v, more)
  )
}

bm_dataset <- function(config, types) {
  ## cached files have no .gz extension for xml2 to go by
  con <- gzfile(config, "rb")
  on.exit(close(con))
  doc <- xml2::read_xml(con)
  root <- xml2::xml_root(doc)
  name <- attr_of(root, "dataset")
  fields <- c(
    "internalName",
    "displayName",
    "tableConstraint",
    "field",
    "key",
    "pointerDataset",
    "pointerInterface",
    "pointerFilter",
    "pointerAttribute",
    "qualifier",
    "type",
    "regexp",
    "filterList"
  )
  frame <- function(nodes) {
    d <- as.data.frame(lapply(stats::setNames(fields, fields), function(k) {
      attr_of(nodes, k)
    }))
    d$key <- tolower(d$key)
    d
  }
  a <- frame(leaves(doc, "AttributePage", "AttributeDescription"))
  a <- a[a$pointerDataset != name, ]
  foreign <- a$pointerDataset != "" & a$pointerInterface != ""
  # A few filters are declared among the attributes, as pointers.
  af <- a[foreign & a$pointerFilter != "", ]
  a <- a[!(foreign & a$pointerFilter != ""), ]
  a$foreign <- a$pointerDataset != "" &
    a$pointerInterface != "" &
    a$pointerAttribute != ""
  a$name <- tolower(a$internalName)
  a <- a[!duplicated(a$name), ]
  rownames(a) <- a$name

  f <- frame(leaves(doc, "FilterPage", "FilterDescription"))
  o <- frame(leaves(
    doc,
    "FilterPage",
    "FilterDescription",
    "/Option[not(@hidden='true')][@tableConstraint!=''][@field!='']"
  ))
  f <- rbind(af, f, o) # a named filter beats an option of the same name
  f <- f[!duplicated(f$internalName), ]
  rownames(f) <- f$internalName
  # Filters borrow the column of a same-named attribute.
  same <- match(f$internalName, a$name[!a$foreign])
  own <- a[!a$foreign, ]
  for (k in c("tableConstraint", "field", "key")) {
    f[[k]] <- ifelse(is.na(same), f[[k]], own[[k]][same])
  }

  pages <- lapply(
    xml2::xml_find_all(doc, "/*/AttributePage[not(@hidden='true')]"),
    function(p) {
      groups <- lapply(
        xml2::xml_find_all(p, "./*[not(@hidden='true')]"),
        function(g) {
          colls <- lapply(
            xml2::xml_find_all(g, "./*[not(@hidden='true')]"),
            function(co) {
              l <- xml2::xml_find_all(
                co,
                "./AttributeDescription[not(@hidden='true')]"
              )
              pd <- attr_of(l, "pointerDataset")
              n <- tolower(ifelse(
                pd == "",
                attr_of(l, "internalName"),
                attr_of(l, "pointerAttribute")
              ))
              list(
                display = attr_of(co, "displayName"),
                max = maxsel(co),
                names = n[(pd == "" | pd == name) & n != ""]
              )
            }
          )
          list(
            display = attr_of(g, "displayName"),
            max = maxsel(g),
            colls = colls
          )
        }
      )
      list(
        name = attr_of(p, "internalName"),
        hide = attr_of(p, "hideDisplay") == "true",
        groups = groups,
        names = unlist(lapply(groups, function(g) {
          lapply(g$colls, `[[`, "names")
        }))
      )
    }
  )
  text <- function(tag) {
    trimws(xml2::xml_text(xml2::xml_find_all(doc, paste0("/*/", tag))))
  }
  list(
    name = name,
    attrs = a,
    filters = f,
    pages = pages,
    mains = text("MainTable"),
    keys = tolower(text("Key")),
    types = types
  )
}
maxsel <- function(n) {
  m <- suppressWarnings(as.integer(attr_of(n, "maxSelect")))
  if (is.na(m)) 0L else m
}

# Attributes must sit on one page, within each group's and collection's maxSelect.
validate <- function(ds, names) {
  ok <- vapply(
    ds$pages,
    function(p) {
      rest <- setdiff(names, p$names)
      hidden <- unlist(lapply(ds$pages, function(h) {
        if (h$hide && h$name != p$name) h$names
      }))
      all(rest %in% hidden)
    },
    NA
  )
  if (!any(ok)) {
    usage("Attributes from multiple attribute pages are not allowed")
  }
  for (g in ds$pages[[which(ok)[1]]]$groups) {
    n <- vapply(
      g$colls,
      function(co) sum(vapply(co$names, function(x) sum(names == x), 1L)),
      1
    )
    if (g$max > 0 && sum(n > 0) > g$max) {
      usage("Too many attributes selected for %s", g$display)
    }
    for (i in seq_along(n)) {
      if (g$colls[[i]]$max > 0 && n[i] > g$colls[[i]]$max) {
        usage("Too many attributes selected for %s", g$colls[[i]]$display)
      }
    }
  }
}

ident <- function(x) paste0('"', gsub('"', "", x, fixed = TRUE), '"')
quote_sql <- function(x) paste0("'", gsub("'", "''", x, fixed = TRUE), "'")

# Query XML -> list(sql, header, tables). `src(table)` gives the FROM source.
bm_plan <- function(ds, xml, src) {
  q <- xml2::xml_root(xml2::read_xml(xml))
  dn <- xml2::xml_find_all(q, "./Dataset")
  if (length(dn) != 1 || attr_of(q, "limitSize") != "") {
    usage("this query is not supported by the Parquet files")
  }
  if (attr_of(dn, "name") != ds$name) {
    usage(
      "WITHIN Virtual Schema : default, Dataset %s NOT FOUND",
      attr_of(dn, "name")
    )
  }

  main <- 1L
  joins <- character()
  used <- list()
  col <- function(a) {
    # registers the column's table; the deepest key picks the main table
    if (a$field == "" || a$tableConstraint == "") {
      usage("Attribute %s has no column on this server", a$internalName)
    }
    main <<- max(main, match(a$key, ds$keys, nomatch = 1L))
    if (a$tableConstraint == "main") {
      return(paste0("m.", ident(a$field)))
    }
    if (is.null(ds$types[[a$tableConstraint]])) {
      usage(
        "%s is not available (table %s is not loaded)",
        a$internalName,
        a$tableConstraint
      )
    }
    joins[a$tableConstraint] <<- a$key
    used[[a$tableConstraint]] <<- tolower(c(
      used[[a$tableConstraint]],
      a$key,
      a$field
    ))
    paste0(ident(a$tableConstraint), ".", ident(a$field))
  }
  cmp <- function(a, op, vals) {
    e <- col(a)
    t <- if (a$tableConstraint == "main") {
      ds$mains[match(a$key, ds$keys, nomatch = 1L)]
    } else {
      a$tableConstraint
    }
    type <- ds$types[[t]][tolower(a$field)]
    if (is.na(type)) {
      type <- ""
    }
    if (grepl("int|float|double|decimal", type)) {
      num <- grepl(
        "^\\s*[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?\\s*$",
        vals
      )
      if (!grepl("int", type)) {
        e <- sprintf("CAST(%s AS DOUBLE)", e)
      }
      # MySQL compares a non-numeric string to a number as its numeric prefix, or 0.
      pre <- regmatches(vals, regexpr("^\\s*[-+]?[0-9]*\\.?[0-9]*", vals))
      lit <- ifelse(
        num,
        trimws(vals),
        ifelse(grepl("[0-9]", pre), trimws(pre), "0")
      )
    } else {
      # The marts' collation is case-insensitive, except for a few latin1_bin columns.
      bin <- endsWith(type, "_bin")
      if (!bin) {
        e <- sprintf("lower(%s)", e)
      }
      lit <- quote_sql(vals)
      ## in DuckDB on both sides: R's tolower() depends on the locale
      if (!bin) {
        lit <- sprintf("lower(%s)", lit)
      }
    }
    op <- if (op %in% c("", "in", "IN")) "=" else op
    if (!tolower(op) %in% c("=", "!=", "<", ">", "<=", ">=", "like")) {
      usage("Filter %s has unsupported qualifier %s", a$internalName, op)
    }
    if (op != "=") {
      return(paste(e, op, lit, collapse = " OR "))
    }
    if (length(vals) > 1) {
      lit <- lit[!vals %in% c("", "0")]
    } # BioMart drops false-y members of an IN list
    if (!length(lit)) {
      lit <- "NULL"
    }
    sprintf("%s IN (%s)", e, paste(lit, collapse = ","))
  }

  an <- attr_of(xml2::xml_find_all(dn, "./Attribute"), "name")
  bad <- setdiff(an, ds$attrs$name)
  if (length(bad)) {
    usage("Attribute %s NOT FOUND", bad[1])
  }
  at <- ds$attrs[match(an, ds$attrs$name), ]
  if (any(at$foreign)) {
    usage("Attribute %s needs another dataset", at$name[at$foreign][1])
  }

  where <- character()
  for (n in as.list(xml2::xml_find_all(
    dn,
    "./Filter|./BooleanFilter|./ValueFilter"
  ))) {
    fn <- attr_of(n, "name")
    f <- ds$filters[match(fn, ds$filters$internalName), ]
    if (is.na(f$internalName)) {
      usage("Filter %s NOT FOUND", fn)
    }
    if (f$pointerDataset != "" && f$pointerFilter != "") {
      usage("Filter %s needs dataset %s", fn, f$pointerDataset)
    }
    value <- xml2::xml_attr(n, "value")
    excluded <- xml2::xml_attr(n, "excluded")
    if (is.na(value) && is.na(excluded)) {
      usage(
        "Filter %s INVALID, FILTER NEEDS 'excluded' or 'value' attribute",
        fn
      )
    }
    if (f$type %in% c("boolean", "boolean_num")) {
      ex <- if (is.na(excluded)) {
        tolower(value) == "excluded"
      } else {
        excluded == "1"
      }
      where <- c(
        where,
        paste0(
          col(f),
          if (f$type == "boolean") {
            c(" IS NOT NULL", " IS NULL")[ex + 1]
          } else {
            c(" > 0", " = 0")[ex + 1]
          }
        )
      )
      next
    }
    if (is.na(value)) {
      usage(
        "Filter %s INVALID, FILTER NEEDS 'excluded' or 'value' attribute",
        fn
      )
    }
    vals <- strsplit(value, ",", fixed = TRUE)[[1]]
    while (length(vals) && vals[length(vals)] == "") {
      vals <- vals[-length(vals)]
    }
    if (!length(vals)) {
      next
    }
    if (f$filterList != "") {
      # e.g. chromosomal_region: chr:start:end:strand
      members <- ds$filters[
        match(
          strsplit(f$filterList, ",", fixed = TRUE)[[1]],
          ds$filters$internalName
        ),
      ]
      ors <- vapply(
        strsplit(vals, ":", fixed = TRUE),
        function(p) {
          if (length(p) > nrow(members)) {
            usage("returning undef ... missing filters from your importable?")
          }
          paste0(
            "(",
            vapply(
              seq_along(p),
              function(i) cmp(members[i, ], members$qualifier[i], p[i]),
              ""
            ),
            ")",
            collapse = " AND "
          )
        },
        ""
      )
      where <- c(where, paste0("(", ors, ")", collapse = " OR "))
    } else {
      if (f$regexp != "" && !all(grepl(f$regexp, vals, perl = TRUE))) {
        usage("Wrong format value for %s", f$displayName)
      }
      where <- c(where, cmp(f, f$qualifier, vals))
    }
  }
  count <- attr_of(q, "count") == "1"
  if (!length(an) && !count) {
    usage("No attributes selected, please select at least one")
  }
  if (length(an)) {
    validate(ds, an)
  }
  if (count) {
    # focus-table entries passing the filters; attributes don't matter
    sel <- if (main == 1L) {
      "count(*)"
    } else {
      sprintf("count(DISTINCT m.%s)", ident(ds$keys[1]))
    }
  } else {
    sel <- vapply(seq_len(nrow(at)), function(i) col(at[i, ]), "")
  }

  ## Exon tables have a smaller copy with the columns most queries need.
  file <- function(t) {
    slim <- paste0(t, ".slim")
    if (all(used[[t]] %in% names(ds$types[[slim]]))) slim else t
  }
  sql <- sprintf(
    "SELECT %s%s FROM %s AS m",
    if (!count && attr_of(q, "uniqueRows") == "1") "DISTINCT " else "",
    paste0(sel, " AS c", seq_along(sel), collapse = ", "),
    src(ds$mains[main])
  )
  for (t in names(joins)) {
    sql <- paste0(
      sql,
      sprintf(
        " JOIN %s AS %s ON m.%s = %s.%s",
        src(file(t)),
        ident(t),
        ident(joins[t]),
        ident(t),
        ident(joins[t])
      )
    )
  }
  if (length(where)) {
    sql <- paste0(sql, " WHERE ", paste0("(", where, ")", collapse = " AND "))
  }
  list(
    sql = sql,
    header = if (!count && attr_of(q, "header") == "1") at$displayName,
    n = length(sel),
    stamp = attr_of(q, "completionStamp") == "1"
  )
}

# TSV text, as the martservice returns it.
# Sorted, because DuckDB's own row order changes from run to run.
bm_run <- function(con, plan) {
  cell <- sprintf(
    "replace(coalesce(CAST(c%d AS VARCHAR), ''), chr(9), '$FIELD_DELIMITER')",
    seq_len(plan$n)
  )
  rows <- DBI::dbGetQuery(
    con,
    sprintf(
      "SELECT %s AS r FROM (%s ORDER BY ALL)",
      paste(cell, collapse = " || chr(9) || "),
      plan$sql
    )
  )$r
  head <- if (!is.null(plan$header)) paste(plan$header, collapse = "\t")
  paste0(c(head, rows, if (plan$stamp) "[success]"), "\n", collapse = "")
}

bm_types <- function(path) {
  t <- utils::read.delim(
    path,
    header = FALSE,
    col.names = c("table", "column", "type"),
    quote = ""
  )
  lapply(split(t, t$table), function(d) {
    stats::setNames(d$type, tolower(d$column))
  })
}

## The parsed configuration of a mart's dataset, with its column types.
.parquetDataset <- function(mart) {
  release <- .parquetRelease(martHost(mart), "parquet")
  name <- martDataset(mart)
  .memo(paste("dataset", release, .parquetLocal(release), name), {
    bm_dataset(
      .parquetFile(release, sprintf("meta/configuration.%s.xml.gz", name)),
      bm_types(.parquetFile(release, sprintf("meta/types.%s.tsv.gz", name)))
    )
  })
}

## Can the tables answer this query? Sequences, and a few filters, come from
## other datasets, and the variation tables are too large to include.
.parquetCovers <- function(mart, attributes, filters) {
  .checkBackend(mart)
  if (!.usesParquet(mart)) {
    return(FALSE)
  }
  ds <- .parquetDataset(mart)
  a <- ds$attrs[ds$attrs$name %in% tolower(attributes), ]
  f <- ds$filters[ds$filters$internalName %in% filters, ]
  absent <- function(x) !x$tableConstraint %in% c("", "main", names(ds$types))
  elsewhere <- c(
    a$internalName[a$foreign | absent(a)],
    f$internalName[(f$pointerDataset != "" & f$pointerFilter != "") | absent(f)]
  )
  if (length(elsewhere) == 0) {
    return(TRUE)
  }
  .useServer(mart, paste0("'", elsewhere[1], "'"))
  FALSE
}

.useServer <- function(mart, what) {
  if (martBackend(mart) == "parquet") {
    stop(
      "The Parquet files do not cover ",
      what,
      ".\n",
      "Set options(biomaRt.backend = \"auto\") to use Ensembl's BioMart server for it.",
      call. = FALSE
    )
  }
  message(
    "The Parquet files do not cover ",
    what,
    "; asking Ensembl's BioMart server."
  )
}

## Answers query XML as the server would: one string of tab-separated text.
.queryParquet <- function(mart, query) {
  release <- .parquetRelease(martHost(mart), "parquet")
  dir <- paste0("tables/", martDataset(mart), "/")
  plan <- bm_plan(.parquetDataset(mart), query, function(table) {
    path <- .parquetFile(release, paste0(dir, table, ".parquet"))
    sprintf("read_parquet(%s)", quote_sql(normalizePath(path, winslash = "/")))
  })
  ## A connection per query costs milliseconds and is safe in forked workers.
  con <- DBI::dbConnect(duckdb::duckdb(
    shared_home = FALSE,
    config = list(threads = "2")
  ))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  bm_run(con, plan)
}
