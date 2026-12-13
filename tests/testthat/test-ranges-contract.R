# What a range is: its coordinates, its strand and its sequence, and what the
# operations do with the ones that are not usual. Each is compared with a GRanges.

.rc_ranges <- function(df, seqinfo = NULL) {
    df$id <- paste0("r", seq_len(nrow(df)))
    if (is.null(df$strand)) df$strand <- "*"
    path <- tempfile(fileext = ".parquet")
    arrow::write_parquet(df, path)
    DuckDBGRanges(path, seqnames = "seqnames", start = "start", end = "end",
                  strand = "strand", keycol = "id", seqinfo = seqinfo)
}

.rc_granges <- function(df) {
    GRanges(df$seqnames, IRanges(df$start, df$end), if (is.null(df$strand)) "*" else df$strand)
}

.rc_flat <- function(x) {
    g <- sort(unname(as(x, "GRanges")))
    paste(as.character(seqnames(g)), start(g), end(g), as.character(strand(g)), collapse = ";")
}

test_that("the levels that are derived are in the order of the bytes, in every locale", {
    path <- tempfile(fileext = ".parquet")
    on.exit(unlink(path))
    arrow::write_parquet(data.frame(id = letters[1:6], start = 1:6, end = 6:11, strand = "*",
                                    seqnames = c("chr_random", "chr1", "chr10", "chr2", "chrM", "chrX")),
                         path)
    old <- Sys.getlocale("LC_COLLATE")
    on.exit(Sys.setlocale("LC_COLLATE", old), add = TRUE)
    tried <- 0L
    for (locale in c("C", "en_US.UTF-8")) {
        if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", locale)))) next
        tried <- tried + 1L
        got <- DuckDBGRanges(path, seqnames = "seqnames", start = "start", end = "end",
                             strand = "strand", keycol = "id")
        expect_identical(seqlevels(got), c("chr1", "chr10", "chr2", "chrM", "chrX", "chr_random"),
                         info = locale)
    }
    skip_if(tried < 2L, "the en_US.UTF-8 locale is not available")
})

test_that("ranges of no width are not part of intersect(), setdiff() or gaps()", {
    a <- data.frame(seqnames = "chr1", start = c(3L, 3L, 7L), end = c(5L, 4L, 10L))
    b <- data.frame(seqnames = "chr1", start = c(3L, 8L), end = c(3L, 7L))
    xa <- .rc_ranges(a); xb <- .rc_ranges(b)
    ga <- .rc_granges(a); gb <- .rc_granges(b)
    expect_identical(.rc_flat(intersect(xa, xb)), .rc_flat(intersect(ga, gb)))
    expect_identical(.rc_flat(setdiff(xa, xb)), .rc_flat(setdiff(ga, gb)))
    expect_identical(.rc_flat(setdiff(xb, xa)), .rc_flat(setdiff(gb, ga)))

    # a gap is not cut at an empty range
    e <- data.frame(seqnames = "chr1", start = c(4L, 9L), end = c(3L, 9L))
    f <- data.frame(seqnames = "chr1", start = 4L, end = 7L)
    expect_identical(.rc_flat(gaps(.rc_ranges(e), start = 1L, end = 15L)),
                     .rc_flat(gaps(.rc_granges(e), start = 1L, end = 15L)))
    expect_identical(.rc_flat(gaps(.rc_ranges(f), start = 1L, end = 15L)),
                     .rc_flat(gaps(.rc_granges(f), start = 1L, end = 15L)))

    # only ranges of no width
    only <- data.frame(seqnames = "chr1", start = c(5L, 8L), end = c(4L, 7L))
    expect_length(intersect(.rc_ranges(only), xb), 0L)
    expect_length(intersect(xa, .rc_ranges(only)), 0L)
    expect_identical(.rc_flat(setdiff(xa, .rc_ranges(only))), .rc_flat(setdiff(ga, .rc_granges(only))))
    expect_identical(.rc_flat(gaps(.rc_ranges(only), start = 1L, end = 12L)),
                     .rc_flat(gaps(.rc_granges(only), start = 1L, end = 12L)))
})

test_that("reduce(), union() and disjoin() agree with GenomicRanges on ranges of no width", {
    a <- data.frame(seqnames = "chr1", start = c(3L, 3L, 7L, 12L), end = c(5L, 2L, 10L, 11L))
    b <- data.frame(seqnames = "chr1", start = c(4L, 9L), end = c(3L, 12L))
    expect_identical(.rc_flat(reduce(.rc_ranges(a))), .rc_flat(reduce(.rc_granges(a))))
    expect_identical(.rc_flat(disjoin(.rc_ranges(a))), .rc_flat(disjoin(.rc_granges(a))))
    expect_identical(.rc_flat(union(.rc_ranges(a), .rc_ranges(b))),
                     .rc_flat(union(.rc_granges(a), .rc_granges(b))))
})

test_that("a strand that is not +, - or * is a strand of its own", {
    x <- .rc_ranges(data.frame(seqnames = "chr1", start = c(1L, 20L), end = c(10L, 30L),
                               strand = c(".", "+")))
    q <- GRanges("chr1", IRanges(1, 100), "+")
    # the range with "." does not overlap a "+" range, which a "*" range would
    expect_identical(unname(countOverlaps(x, q)), c(0L, 1L))
    expect_error(as(x, "GRanges"), "strand values must be in")
    star <- .rc_ranges(data.frame(seqnames = "chr1", start = c(1L, 20L), end = c(10L, 30L),
                                  strand = c("*", "+")))
    expect_identical(unname(countOverlaps(star, q)), c(1L, 1L))
})

test_that("the results of an operation are in the order of the levels of the ranges", {
    si <- Seqinfo(c("chr2", "chr10", "chr1"), seqlengths = c(100L, 200L, 300L))
    x <- .rc_ranges(data.frame(seqnames = c("chr1", "chr10", "chr2"), start = c(5L, 5L, 5L),
                               end = c(9L, 9L, 9L)), seqinfo = si)
    expect_identical(seqlevels(x), c("chr2", "chr10", "chr1"))
    expect_identical(as.character(seqnames(as(reduce(x), "GRanges"))), c("chr2", "chr10", "chr1"))
    expect_identical(order(as(x, "GRanges")), 3:1)
})
