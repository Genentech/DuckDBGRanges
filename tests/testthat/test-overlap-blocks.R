# The overlap join gives each sequence a block of 2^33 positions so that it has
# no equality and DuckDB runs it as an IEJoin; nearest() finds the ranges that
# touch each range with a statement of its own; range() of a list joins the keys
# to a table of positions. All of them are compared here with GenomicRanges, or
# with a brute-force count where GenomicRanges overflows, on the cases that go
# wrong: sequences at the 500-level limit of the inline table, coordinates at the
# ends of the integer range, a gap as wide as the integer range, and keys that
# are not in order.

.ob_ranges <- function(k, levels, lo = 1L, hi = 300L, maxw = 40L, widths = NULL, starts = NULL) {
    st <- if (is.null(starts)) sample(lo:hi, k, TRUE) else sample(starts, k, TRUE)
    wd <- if (is.null(widths)) sample.int(maxw, k, TRUE) else sample(widths, k, TRUE)
    suppressWarnings(GRanges(sample(levels, k, TRUE), IRanges(st, width = wd),
                             sample(c("+", "-", "*"), k, TRUE),
                             seqinfo = Seqinfo(levels)))
}

# the pairs of ranges that overlap, by brute force in doubles
.ob_pairs <- function(q, s, maxgap = -1L, minoverlap = 0L, ignore.strand = FALSE) {
    gap <- maxgap + 1
    hits <- vector("list", length(q))
    for (i in seq_along(q)) {
        ok <- as.character(seqnames(s)) == as.character(seqnames(q))[i] &
            (start(q)[i] - gap <= end(s)) & (end(q)[i] + gap >= start(s))
        if (!ignore.strand)
            ok <- ok & (as.character(strand(s)) == "*" | as.character(strand(q))[i] == "*" |
                        as.character(strand(s)) == as.character(strand(q))[i])
        if (minoverlap > 1L)
            ok <- ok & (pmin(end(q)[i], end(s)) - pmax(start(q)[i], start(s)) + 1 >= minoverlap)
        w <- which(ok)
        hits[[i]] <- cbind(rep.int(i, length(w)), w)
    }
    m <- do.call(rbind, hits)
    if (is.null(m)) m <- matrix(integer(0), 0L, 2L)
    m
}

.ob_hits_matrix <- function(h) {
    m <- cbind(S4Vectors::from(h), S4Vectors::to(h))
    m[order(m[, 1L], m[, 2L]), , drop = FALSE]
}

test_that("overlap joins agree with GenomicRanges at, below and above 500 sequence levels", {
    set.seed(101)
    for (nl in c(3L, 500L, 501L, 600L)) {
        lv <- sprintf("ctg%04d", sample(nl))
        gq <- .ob_ranges(60L, lv, hi = 100L); gs <- .ob_ranges(60L, lv, hi = 100L)
        dq <- .rf_ddb(gq); ds <- .rf_ddb(gs)
        for (args in list(list(), list(maxgap = 0L), list(maxgap = 7L), list(minoverlap = 5L),
                          list(ignore.strand = TRUE), list(ignore.strand = TRUE, maxgap = 3L))) {
            info <- paste(nl, "levels,", paste(names(args), unlist(args), collapse = " "))
            want <- do.call(findOverlaps, c(list(gq, gs), args))
            for (got in list(do.call(findOverlaps, c(list(dq, ds), args)),
                             do.call(findOverlaps, c(list(gq, ds), args)),
                             do.call(findOverlaps, c(list(dq, gs), args))))
                expect_identical(.ob_hits_matrix(got), .ob_hits_matrix(want), info = info)
            expect_identical(do.call(countOverlaps, c(list(dq, ds), args)),
                             do.call(countOverlaps, c(list(gq, gs), args)), info = info)
            expect_identical(do.call(countOverlaps, c(list(gq, ds), args)),
                             do.call(countOverlaps, c(list(gq, gs), args)), info = info)
            expect_identical(do.call(overlapsAny, c(list(gq, ds), args)),
                             do.call(overlapsAny, c(list(gq, gs), args)), info = info)
        }
    }
})

test_that("overlap joins do not cross the block of a sequence, at the ends of the integer range", {
    set.seed(102)
    lv <- c("chr2", "chr1", "chr3")
    ends <- c(-2147483000L, -1000L, 1L, 2147483000L - 100L)
    gq <- .ob_ranges(30L, lv, starts = ends, widths = c(1L, 50L, 99L))
    gs <- .ob_ranges(30L, lv, starts = ends, widths = c(1L, 50L, 99L))
    dq <- .rf_ddb(gq); ds <- .rf_ddb(gs)
    # a gap up to the largest that fits an integer: GenomicRanges overflows there
    for (maxgap in c(-1L, 0L, 100L, 1000000000L, 2147483646L)) {
        want <- .ob_pairs(gq, gs, maxgap)
        got <- findOverlaps(dq, ds, maxgap = maxgap)
        expect_identical(.ob_hits_matrix(got), unname(want), info = maxgap)
        expect_identical(countOverlaps(dq, ds, maxgap = maxgap),
                         tabulate(want[, 1L], nbins = length(gq)), info = maxgap)
    }
})

test_that("a gap beyond the integer range keeps the hash join and its result", {
    set.seed(103)
    lv <- c("chr1", "chr2")
    gq <- .ob_ranges(8L, lv); gs <- .ob_ranges(8L, lv)
    dq <- .rf_ddb(gq); ds <- .rf_ddb(gs)
    for (maxgap in c(2147483647, 1e10))
        expect_identical(.ob_hits_matrix(findOverlaps(dq, ds, maxgap = maxgap)),
                         unname(.ob_pairs(gq, gs, maxgap)), info = maxgap)
    expect_error(findOverlaps(dq, ds, maxgap = 3L, minoverlap = 3L), "at least one of")
})

test_that("many sequences do not leave a table of blocks behind", {
    set.seed(104)
    lv <- sprintf("ctg%04d", 1:600)
    dq <- .rf_ddb(.ob_ranges(50L, lv, hi = 100L)); ds <- .rf_ddb(.ob_ranges(50L, lv, hi = 100L))
    invisible(findOverlaps(dq, ds))
    before <- .temp_tables(dq)
    invisible(findOverlaps(dq, ds)); invisible(countOverlaps(dq, ds)); invisible(overlapsAny(dq, ds))
    expect_identical(.temp_tables(dq), before)
})

test_that("nearest() on many ranges leaves no temporary table and agrees with GenomicRanges", {
    set.seed(105)
    lv <- c("chr2", "chr1", "chr3")
    gq <- .ob_ranges(80L, lv, hi = 600L); gs <- .ob_ranges(50L, lv, hi = 600L)
    dq <- .rf_ddb(gq); ds <- .rf_ddb(gs)
    invisible(nearest(dq, ds))
    before <- .temp_tables(dq)
    for (ig in c(FALSE, TRUE)) {
        # all of the nearest ranges, not the one that GenomicRanges happens to pick
        expect_equal(.ob_hits_matrix(nearest(dq, ds, select = "all", ignore.strand = ig)),
                     .ob_hits_matrix(nearest(gq, gs, select = "all", ignore.strand = ig)))
        expect_equal(.ob_hits_matrix(nearest(dq, select = "all", ignore.strand = ig)),
                     .ob_hits_matrix(nearest(gq, select = "all", ignore.strand = ig)))
    }
    expect_identical(.temp_tables(dq), before)
})

test_that("intersect agrees with GenomicRanges at, below and above 500 sequence levels", {
    set.seed(106)
    for (nl in c(3L, 500L, 501L, 600L)) {
        lv <- sprintf("ctg%04d", sample(nl)); si <- Seqinfo(lv, rep(500L, nl))
        gq <- suppressWarnings(GRanges(sample(lv, 80L, TRUE), IRanges(sample(1:400, 80L, TRUE), width = sample(1:60, 80L, TRUE)),
                                       sample(c("+", "-", "*"), 80L, TRUE), seqinfo = si))
        gs <- suppressWarnings(GRanges(sample(lv, 80L, TRUE), IRanges(sample(1:400, 80L, TRUE), width = sample(1:60, 80L, TRUE)),
                                       sample(c("+", "-", "*"), 80L, TRUE), seqinfo = si))
        dq <- .rf_ddb(gq); ds <- .rf_ddb(gs)
        for (ig in c(FALSE, TRUE))
            expect_equal(.rf_canon(as(intersect(dq, ds, ignore.strand = ig), "GRanges")),
                         .rf_canon(intersect(gq, gs, ignore.strand = ig)),
                         info = paste(nl, "levels, ignore.strand", ig))
    }
})

test_that("range() of a list with more than 500 keys that are not in order agrees with GRangesList", {
    set.seed(107)
    for (K in c(3L, 500L, 501L, 700L)) {
        per <- 3L
        df <- data.frame(group = sample(sprintf("g%05d", seq_len(K))))
        df$seqnames <- I(lapply(seq_len(K), function(i) sample(c("chr1", "chr2"), per, TRUE)))
        df$start <- I(lapply(seq_len(K), function(i) sample(1:1000, per, TRUE)))
        df$end <- I(lapply(df$start, function(s) s + sample(1:50, per, TRUE)))
        df$strand <- I(lapply(seq_len(K), function(i) sample(c("+", "-"), per, TRUE)))
        tf <- tempfile(fileext = ".parquet"); arrow::write_parquet(df, tf)
        grl <- DuckDBGRangesList(tf, seqnames = "seqnames", start = "start", end = "end",
                                 strand = "strand", keycol = "group")
        gl <- GRangesList(lapply(seq_len(K), function(i)
            GRanges(df$seqnames[[i]], IRanges(df$start[[i]], df$end[[i]]), df$strand[[i]])))
        names(gl) <- df$group
        for (ig in c(FALSE, TRUE)) {
            r <- range(grl, ignore.strand = ig)
            orc <- range(gl, ignore.strand = ig)
            expect_setequal(names(r), names(orc))
            expect_identical(as.integer(elementNROWS(r)), as.integer(elementNROWS(orc)[names(r)]),
                             info = paste("K", K, "ignore.strand", ig))
            # the elements of a few keys, in the order GRangesList has them
            for (key in names(r)[unique(c(1L, K, K %/% 2L + 1L))]) {
                got <- as.data.frame(as(r[[key]], "GRanges"))[, c("seqnames", "start", "end", "strand")]
                want <- as.data.frame(orc[[key]])[, c("seqnames", "start", "end", "strand")]
                got$seqnames <- as.character(got$seqnames); want$seqnames <- as.character(want$seqnames)
                got$strand <- as.character(got$strand); want$strand <- as.character(want$strand)
                got <- got[order(got$seqnames, got$strand, got$start), ]
                want <- want[order(want$seqnames, want$strand, want$start), ]
                rownames(got) <- NULL; rownames(want) <- NULL
                expect_equal(got, want, info = paste("K", K, key))
            }
        }
    }
})
