# Helpers for the tests of the range operations that build a new lazy result
# (reduce, disjoin, range, gaps, union, intersect, setdiff): a seeded
# comparison with GenomicRanges that also checks what a comparison of ranges
# cannot see (the row-number key and the order of the rows), a counter of the
# statements that an operation sends to DuckDB, and a count of the temporary
# tables that it leaves.

# The levels are not in alphabetical order, chr3 is unused unless 'extra' adds
# a fourth, and the length of chr1 is unknown when 'na_len'
.rf_seqinfo <- function(na_len = FALSE, extra = FALSE) {
    levels <- c("chr2", "chr1", "chr3", if (extra) "chr4")
    lengths <- c(120L, if (na_len) NA_integer_ else 150L, 90L, if (extra) 70L)
    Seqinfo(levels, lengths)
}

# k ranges on the first two levels, with starts below 1 and past the end of the
# sequence, ranges of no width, and three strands
.rf_ranges <- function(k, si, zero_only = FALSE, duplicated = FALSE) {
    levels <- seqlevels(si)[1:2]
    width <- if (zero_only) rep(0L, k) else sample(0:40, k, TRUE)
    gr <- suppressWarnings(
        GRanges(sample(levels, k, TRUE), IRanges(sample(-5:140, k, TRUE), width = width),
                sample(c("+", "-", "*"), k, TRUE), seqinfo = si))
    if (duplicated && k >= 2L)
        gr <- gr[c(seq_len(k - 1L), 1L)]
    gr
}

# A DuckDBGRanges over the ranges: numbered by row, or with the key column "id"
.rf_ddb <- function(gr, keyed = FALSE) {
    df <- data.frame(seqnames = as.character(seqnames(gr)), start = start(gr), end = end(gr),
                     strand = as.character(strand(gr)), stringsAsFactors = FALSE)
    if (keyed)
        df$id <- sprintf("k%03d", seq_len(nrow(df)))
    path <- tempfile(fileext = ".parquet")
    arrow::write_parquet(df, path)
    DuckDBGRanges(path, seqnames = "seqnames", start = "start", end = "end", strand = "strand",
                  keycol = if (keyed) "id", seqinfo = seqinfo(gr))
}

# The coordinates of ranges as a data frame in one order
.rf_canon <- function(g) {
    d <- as.data.frame(g)[, c("seqnames", "start", "end", "strand")]
    d$seqnames <- as.character(d$seqnames)
    d$strand <- as.character(d$strand)
    d <- d[order(d$seqnames, d$strand, d$start, d$end), ]
    rownames(d) <- NULL
    d
}

# What a result has to satisfy besides having the ranges of the oracle:
#  - the row-number key says how many rows there are, and the rows are
#    numbered 1 to n;
#  - the rows are in the order of the numbering: by level, then strand, then
#    start, then end (a window that an intermediate step used to fix);
#  - a subset by position gives the rows at those positions.
.rf_check <- function(res, want, info, strand_major_ok = FALSE) {
    expect_s4_class(res, "DuckDBGRanges")
    got <- suppressWarnings(as(res, "GRanges"))   # GRanges warns about out-of-bound ranges
    expect_equal(.rf_canon(got), .rf_canon(want), info = info)
    if (length(want) > 0L) {
        expect_identical(seqlevels(res), seqlevels(want), info = info)
        expect_identical(unname(seqlengths(res)), unname(seqlengths(want)), info = info)
    }
    n <- length(res)
    expect_identical(n, length(got), info = info)
    if (n == 0L)
        return(invisible(NULL))

    key <- DuckDBDataFrame::keycols(res@frame)[[1L]]
    expect_true(DuckDBDataFrame::has_row_number(res@frame), info = info)
    expect_equal(as.numeric(key[2L]), -n, info = info)
    tb <- as.data.frame(dplyr::collect(DuckDBDataFrame::tblconn(res@frame, select = FALSE)))
    tb <- tb[order(tb$row_number), ]
    expect_equal(as.numeric(tb$row_number), seq_len(n), info = info)
    seq_rank <- match(tb$seqnames, seqlevels(res))
    strand_rank <- match(tb$strand, c("+", "-", "*"))
    non_decreasing <- function(tuple) {
        later <- tuple[-1L, , drop = FALSE]
        earlier <- tuple[-n, , drop = FALSE]
        all(vapply(seq_len(nrow(later)), function(i) {
            d <- later[i, ] - earlier[i, ]
            nz <- which(d != 0)
            length(nz) == 0L || d[nz[1L]] > 0
        }, NA))
    }
    # by sequence, then strand, then start and end; gaps() of GenomicRanges is
    # ordered by strand first, and so is its result for no ranges
    ordered <- non_decreasing(cbind(seq_rank, strand_rank, tb$start, tb$end)) ||
        (strand_major_ok && non_decreasing(cbind(strand_rank, seq_rank, tb$start, tb$end)))
    expect_true(ordered, info = info)

    idx <- seq(1L, n, by = 2L)
    expect_equal(.rf_canon(suppressWarnings(as(res[idx], "GRanges"))), .rf_canon(got[idx]), info = info)
    invisible(NULL)
}

# The operations, as functions of (x, y, ignore.strand); the oracle is the same call on GRanges
.rf_ops <- list(
    reduce    = function(x, y, ig) reduce(x, ignore.strand = ig),
    disjoin   = function(x, y, ig) disjoin(x, ignore.strand = ig),
    range     = function(x, y, ig) range(x, ignore.strand = ig),
    gaps      = function(x, y, ig) gaps(x, ignore.strand = ig),
    union     = function(x, y, ig) union(x, y, ignore.strand = ig),
    intersect = function(x, y, ig) intersect(x, y, ignore.strand = ig),
    setdiff   = function(x, y, ig) setdiff(x, y, ignore.strand = ig))

# Compare an operation with GRanges on a seeded stream of cases. The first
# rounds are the ones that go wrong: no ranges, only ranges of no width,
# duplicates. The length of chr1 is unknown in every third round, y has a level
# that x lacks in every second, and the inputs are numbered by row, keyed, or a
# subset of a keyed object in turn.
.compare_to_granges <- function(op, rounds = 8L, seed = 11L) {
    fun <- .rf_ops[[op]]
    set.seed(seed)
    for (round in seq_len(rounds)) {
        si_x <- .rf_seqinfo(na_len = round %% 3L == 1L)
        si_y <- .rf_seqinfo(na_len = round %% 3L == 1L, extra = round %% 2L == 0L)
        kx <- if (round == 1L) 0L else if (round == 2L) 3L else sample(1:8, 1L)
        ky <- if (round == 5L) 0L else sample(1:8, 1L)
        x <- .rf_ranges(kx, si_x, zero_only = round == 2L, duplicated = round == 3L)
        y <- .rf_ranges(ky, si_y, zero_only = round == 2L)
        form <- round %% 3L
        dx <- .rf_ddb(x, keyed = form != 1L)
        dy <- .rf_ddb(y, keyed = form == 0L)
        if (form == 0L && length(x) >= 2L) {
            keep <- seq(1L, length(x), by = 2L)
            x <- x[keep]
            dx <- dx[keep]
        }
        ig <- round %% 2L == 0L
        info <- sprintf("%s, round %d, ignore.strand = %s", op, round, ig)
        want <- suppressWarnings(fun(x, y, ig))
        res <- fun(dx, dy, ig)
        .rf_check(res, want, info, strand_major_ok = op == "gaps")
    }
    invisible(NULL)
}

# The statements that evaluating 'expr' sends to DuckDB: how many in all, how
# many of them count rows (one for each object that is built), and how many
# create a table
.count_statements <- function(expr) {
    old <- options(.dgr_statements = character())
    suppressMessages(trace("dbSendQuery", where = asNamespace("DBI"), print = FALSE,
                           tracer = quote(options(.dgr_statements = c(getOption(".dgr_statements"),
                                                                      as.character(statement))))))
    on.exit({
        suppressMessages(untrace("dbSendQuery", where = asNamespace("DBI")))
        options(old)
    }, add = TRUE)
    force(expr)
    sql <- getOption(".dgr_statements")
    c(total = length(sql),
      count = sum(grepl("count\\(\\*\\)", sql, ignore.case = TRUE)),
      create = sum(grepl("^\\s*CREATE\\s+(OR REPLACE\\s+)?TEMP", sql, ignore.case = TRUE)))
}

# The number of temporary tables in the DuckDB session
.temp_tables <- function(x) {
    conn <- DuckDBDataFrame::dbconn(x@frame)
    as.numeric(DBI::dbGetQuery(conn, "SELECT count(*) AS n FROM duckdb_tables() WHERE temporary")$n)
}

# The number of SELECTs in the SQL of a result
.select_count <- function(x) {
    sql <- as.character(dbplyr::sql_render(DuckDBDataFrame::tblconn(x@frame)))
    c(selects = lengths(regmatches(sql, gregexpr("SELECT", sql))), chars = nchar(sql))
}
