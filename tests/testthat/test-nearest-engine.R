# precede(), follow(), nearest() and distanceToNearest() find the nearest
# subject of each range without joining every range to every subject. Each is
# compared with GenomicRanges on random ranges, and the cases that the
# engine treats separately are written out.

.ne_gr <- function(n, zero = FALSE) {
    GRanges(sample(c("chr1", "chr2", "chr3"), n, TRUE, prob = c(.6, .3, .1)),
            IRanges(sample(1:60, n, TRUE), width = sample(if (zero) 0:15 else 1:15, n, TRUE)),
            strand = sample(c("+", "-", "*"), n, TRUE))
}

.ne_ddb <- function(gr) {
    df <- data.frame(id = sprintf("r%03d", seq_along(gr)), seqnames = as.character(seqnames(gr)),
                     start = start(gr), end = end(gr), strand = as.character(strand(gr)))
    path <- tempfile(fileext = ".parquet")
    arrow::write_parquet(df, path)
    DuckDBGRanges(path, seqnames = "seqnames", start = "start", end = "end",
                  strand = "strand", keycol = "id")
}

.ne_pairs <- function(h) sort(paste(S4Vectors::queryHits(h), S4Vectors::subjectHits(h)))

test_that("precede, follow, nearest and distanceToNearest agree with GenomicRanges on random ranges", {
    set.seed(42)
    for (i in 1:5) {
        q <- .ne_gr(sample(1:25, 1)); s <- .ne_gr(sample(1:25, 1))
        dq <- .ne_ddb(q); ds <- .ne_ddb(s)
        for (ig in c(FALSE, TRUE)) {
            info <- sprintf("case %d, ignore.strand = %s", i, ig)
            expect_identical(precede(dq, ds, ignore.strand = ig), precede(q, s, ignore.strand = ig), info = info)
            expect_identical(follow(dq, ds, ignore.strand = ig), follow(q, s, ignore.strand = ig), info = info)
            expect_identical(.ne_pairs(precede(dq, ds, select = "all", ignore.strand = ig)),
                             .ne_pairs(precede(q, s, select = "all", ignore.strand = ig)), info = info)
            expect_identical(.ne_pairs(follow(dq, ds, select = "all", ignore.strand = ig)),
                             .ne_pairs(follow(q, s, select = "all", ignore.strand = ig)), info = info)
            expect_identical(.ne_pairs(nearest(dq, ds, select = "all", ignore.strand = ig)),
                             .ne_pairs(nearest(q, s, select = "all", ignore.strand = ig)), info = info)
            expect_identical(.ne_pairs(nearest(dq, select = "all", ignore.strand = ig)),
                             .ne_pairs(nearest(q, select = "all", ignore.strand = ig)), info = info)
            # the arbitrary choice is one of the nearest, at the same distance
            d1 <- distanceToNearest(dq, ds, ignore.strand = ig)
            d2 <- distanceToNearest(q, s, ignore.strand = ig)
            expect_identical(S4Vectors::queryHits(d1), S4Vectors::queryHits(d2), info = info)
            expect_identical(S4Vectors::mcols(d1)$distance, S4Vectors::mcols(d2)$distance, info = info)
            n1 <- nearest(dq, ds, ignore.strand = ig)
            has <- which(!is.na(n1))
            expect_identical(has, S4Vectors::queryHits(d2), info = info)
            expect_identical(as.integer(GenomicRanges::distance(q[has], s[n1[has]], ignore.strand = ig)),
                             S4Vectors::mcols(d2)$distance, info = info)
            d3 <- distanceToNearest(dq, ignore.strand = ig)
            d4 <- distanceToNearest(q, ignore.strand = ig)
            expect_identical(S4Vectors::mcols(d3)$distance, S4Vectors::mcols(d4)$distance, info = info)
        }
    }
})

test_that("ranges with no width and the self form find the next nearest, not the range itself", {
    # a range of no width (end = start - 1) lies to its own left; GenomicRanges
    # lets it be its own neighbour, which nearest(x) is meant never to allow
    gr <- GRanges("chr1", IRanges(c(10, 100, 103), c(9, 110, 105)))
    ddb <- .ne_ddb(gr)
    expect_identical(nearest(ddb), c(2L, 3L, 2L))
    expect_identical(S4Vectors::mcols(distanceToNearest(ddb))$distance, c(90L, 0L, 0L))
    # two of no width at one place: each other's nearest, at distance 0
    two <- .ne_ddb(GRanges("chr1", IRanges(c(10, 10), c(9, 9))))
    expect_identical(nearest(two), c(2L, 1L))
    # nothing on the sequence but itself
    lone <- .ne_ddb(GRanges(c("chr1", "chr2"), IRanges(c(5, 5), c(4, 9))))
    expect_identical(nearest(lone), c(NA_integer_, NA_integer_))
})

test_that("a range with a nearest subject on each side at one distance gets the one that precede finds", {
    # 3-6 and 33-44 are both 11 away from 18-21; precede (a '+' query looks right) finds 33-44
    q <- GRanges("chr1", IRanges(18, 21), "+")
    s <- GRanges("chr1", IRanges(c(3, 33), c(6, 44)), c("+", "*"))
    expect_identical(.ne_pairs(nearest(.ne_ddb(q), .ne_ddb(s), select = "all")),
                     .ne_pairs(nearest(q, s, select = "all")))
    expect_identical(S4Vectors::subjectHits(nearest(.ne_ddb(q), .ne_ddb(s), select = "all")), 2L)
    d <- distanceToNearest(.ne_ddb(q), .ne_ddb(s), select = "all")
    expect_identical(S4Vectors::subjectHits(d), 2L)
    expect_identical(S4Vectors::mcols(d)$distance, 11L)
    # a '-' query looks left, so there it is the other one
    qm <- GRanges("chr1", IRanges(18, 21), "-")
    sm <- GRanges("chr1", IRanges(c(3, 33), c(6, 44)), c("-", "*"))
    expect_identical(S4Vectors::subjectHits(nearest(.ne_ddb(qm), .ne_ddb(sm), select = "all")), 1L)
    expect_identical(.ne_pairs(nearest(.ne_ddb(qm), .ne_ddb(sm), select = "all")),
                     .ne_pairs(nearest(qm, sm, select = "all")))
})

test_that("ranges that touch are at distance 0, with the ones that overlap", {
    q <- GRanges("chr1", IRanges(10, 20))
    s <- GRanges("chr1", IRanges(c(21, 15, 30, 1), c(25, 40, 35, 9)))     # touches, overlaps, far, touches
    expect_identical(.ne_pairs(nearest(.ne_ddb(q), .ne_ddb(s), select = "all")),
                     .ne_pairs(nearest(q, s, select = "all")))
    expect_identical(sort(S4Vectors::subjectHits(nearest(.ne_ddb(q), .ne_ddb(s), select = "all"))), c(1L, 2L, 4L))
    expect_identical(S4Vectors::mcols(distanceToNearest(.ne_ddb(q), .ne_ddb(s)))$distance, 0L)
})

test_that("the nearest family finishes on ranges in the tens of thousands", {
    skip_on_cran()
    set.seed(7)
    n <- 20000L
    mk <- function() {
        GRanges(sample(paste0("chr", 1:3), n, TRUE), IRanges(sample.int(5e6, n), width = sample(50:500, n, TRUE)),
                strand = sample(c("+", "-", "*"), n, TRUE))
    }
    q <- .ne_ddb(mk()); s <- .ne_ddb(mk())
    # joining every range to every subject of its chromosome took minutes at this size
    elapsed <- system.time({
        p <- precede(q, s); f <- follow(q, s); nn <- nearest(q, s); d <- distanceToNearest(q)
    })[["elapsed"]]
    expect_lt(elapsed, 60)
    expect_length(p, n)
    expect_length(nn, n)
    expect_identical(length(d), n)
})
