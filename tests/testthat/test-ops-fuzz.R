# The range operations that build a new lazy result, compared with GenomicRanges on
# a seeded stream of cases, and what they cost: the statements that they send to
# DuckDB, the temporary tables they leave, and the SQL that a result carries.
# The budgets are the most that an operation may use; a change that removes a
# step lowers its number.

for (.op in names(.rf_ops)) {
    local({
        op <- .op
        test_that(sprintf("%s agrees with GRanges, in its key and in the order of its rows", op), {
            .compare_to_granges(op)
        })
    })
}

test_that("operations that are chained agree with GRanges", {
    set.seed(21)
    for (round in 1:4) {
        si <- .rf_seqinfo(na_len = round %% 2L == 1L)
        x <- .rf_ranges(sample(2:7, 1L), si)
        y <- .rf_ranges(sample(1:6, 1L), si)
        z <- .rf_ranges(sample(1:6, 1L), si)
        dx <- .rf_ddb(x); dy <- .rf_ddb(y, keyed = TRUE); dz <- .rf_ddb(z)
        chains <- list(
            "reduce(setdiff(x, y))"        = function(x, y, z) reduce(setdiff(x, y)),
            "gaps(reduce(x))"              = function(x, y, z) gaps(reduce(x)),
            "union(setdiff(x, y), z)"      = function(x, y, z) union(setdiff(x, y), z),
            "intersect(union(x, y), z)"    = function(x, y, z) intersect(union(x, y), z),
            "disjoin(trim(x))"             = function(x, y, z) disjoin(trim(x)),
            "setdiff(intersect(x, y), z)"  = function(x, y, z) setdiff(intersect(x, y), z))
        for (nm in names(chains)) {
            want <- suppressWarnings(chains[[nm]](x, y, z))
            .rf_check(chains[[nm]](dx, dy, dz), want, sprintf("%s, round %d", nm, round))
        }
    }
})

# count: statements that count rows (one for each object that is built);
# create: statements that create a table; tables: temporary tables left behind
.rf_budget <- list(
    reduce    = c(count = 1, create = 0, tables = 0),
    disjoin   = c(count = 1, create = 0, tables = 0),
    range     = c(count = 1, create = 0, tables = 0),
    gaps      = c(count = 2, create = 1, tables = 1),
    union     = c(count = 1, create = 0, tables = 0),
    intersect = c(count = 1, create = 0, tables = 0),
    setdiff   = c(count = 1, create = 0, tables = 0))

test_that("an operation sends no more statements and leaves no more tables than its budget", {
    set.seed(31)
    si <- .rf_seqinfo()
    dx <- .rf_ddb(.rf_ranges(7L, si))
    dy <- .rf_ddb(.rf_ranges(4L, si))
    for (op in names(.rf_budget)) {
        fun <- .rf_ops[[op]]
        invisible(fun(dx, dy, FALSE))                  # the first call may set up its session
        before <- .temp_tables(dx)
        used <- .count_statements(fun(dx, dy, FALSE))
        left <- .temp_tables(dx) - before
        b <- .rf_budget[[op]]
        expect_lte(used[["count"]], b[["count"]], label = paste(op, "count statements"))
        expect_lte(used[["create"]], b[["create"]], label = paste(op, "create statements"))
        expect_lte(left, b[["tables"]], label = paste(op, "temporary tables left"))
    }
})

test_that("the SQL of a result does not grow with the operations that made it", {
    set.seed(41)
    si <- .rf_seqinfo()
    dx <- .rf_ddb(.rf_ranges(7L, si))
    dy <- .rf_ddb(.rf_ranges(4L, si))
    sel <- vapply(names(.rf_ops), function(op) .select_count(.rf_ops[[op]](dx, dy, FALSE))[["selects"]], 1L)
    # the most SELECTs that a result of each operation may carry (it was 144 for setdiff
    # and 180 for intersect, when the reduced inputs were written into the query again at
    # each use; intersect has 32 since its join is written on blocks of positions)
    limit <- c(reduce = 20L, disjoin = 20L, range = 15L, gaps = 50L, union = 20L, intersect = 40L, setdiff = 20L)
    for (op in names(sel))
        expect_lte(sel[[op]], limit[[op]], label = paste(op, "SELECTs"))
    # a chain adds to the query of its last step, it does not multiply it
    one <- .select_count(setdiff(dx, dy))[["selects"]]
    two <- .select_count(setdiff(setdiff(dx, dy), dy))[["selects"]]
    expect_lte(two, 3L * one)
})

test_that("lazy results keep their own tables for every operation when the seed is repeated", {
    # The names that dbplyr draws repeat after set.seed(). A second call must not
    # overwrite the table that the first result still reads.
    si <- .rf_seqinfo()
    set.seed(51)
    a <- .rf_ranges(6L, si); b <- .rf_ranges(5L, si)
    ya <- .rf_ranges(4L, si); yb <- .rf_ranges(4L, si)
    for (op in names(.rf_ops)) {
        fun <- .rf_ops[[op]]
        set.seed(1); first <- fun(.rf_ddb(a), .rf_ddb(ya), FALSE)
        set.seed(1); second <- fun(.rf_ddb(b), .rf_ddb(yb), FALSE)
        # collect the first only after the second has been made
        expect_equal(.rf_canon(suppressWarnings(as(first, "GRanges"))),
                     .rf_canon(suppressWarnings(fun(a, ya, FALSE))), info = op)
        expect_equal(.rf_canon(suppressWarnings(as(second, "GRanges"))),
                     .rf_canon(suppressWarnings(fun(b, yb, FALSE))), info = op)
    }
})

test_that("a result can be read after the objects that made it are gone", {
    set.seed(61)
    si <- .rf_seqinfo()
    x <- .rf_ranges(6L, si); y <- .rf_ranges(4L, si)
    for (op in names(.rf_ops)) {
        dx <- .rf_ddb(x); dy <- .rf_ddb(y)
        res <- .rf_ops[[op]](dx, dy, FALSE)
        rm(dx, dy)
        invisible(gc())
        expect_equal(.rf_canon(suppressWarnings(as(res, "GRanges"))),
                     .rf_canon(suppressWarnings(.rf_ops[[op]](x, y, FALSE))), info = op)
    }
})

test_that("an operation on no ranges keeps what it was given", {
    set.seed(71)
    si <- .rf_seqinfo()
    some_gr <- .rf_ranges(4L, si)
    empty <- .rf_ddb(.rf_ranges(0L, si))
    some <- .rf_ddb(some_gr)
    expect_identical(length(reduce(empty)), 0L)
    expect_identical(length(setdiff(empty, some)), 0L)
    expect_identical(seqinfo(setdiff(empty, some)), seqinfo(empty))
    expect_identical(length(intersect(empty, some)), 0L)
    expect_identical(seqinfo(intersect(empty, some)), seqinfo(empty))
    expect_identical(length(union(empty, empty)), 0L)
    # nothing to take away: the ranges of x, clipped to the sequence lengths
    expect_equal(.rf_canon(as(setdiff(some, empty), "GRanges")),
                 .rf_canon(suppressWarnings(setdiff(some_gr, .rf_ranges(0L, si)))))
})

test_that("intersect and setdiff clip their result to the lengths of the sequences, as GRanges does", {
    si <- Seqinfo(c("chr1", "chr2"), c(100L, NA))
    mk <- function(s, e, seq = "chr1")
        suppressWarnings(GRanges(seq, IRanges(s, e), "*", seqinfo = si))
    cases <- list(
        list(mk(90, 130), mk(95, 140)),                  # past the end: clipped
        list(mk(110, 130), mk(105, 140)),                # wholly past the end: dropped
        list(mk(-5, 20), mk(-3, 30)),                    # before the start: clipped at 1
        list(mk(-5, 20, "chr2"), mk(-3, 30, "chr2")),    # the length is unknown: only the start is
        list(mk(90, 130, "chr2"), mk(95, 140, "chr2")))  # unknown length: the end stays
    for (i in seq_along(cases)) {
        x <- cases[[i]][[1L]]; y <- cases[[i]][[2L]]
        for (op in c("intersect", "setdiff")) {
            fun <- get(op)
            expect_equal(.rf_canon(as(fun(.rf_ddb(x), .rf_ddb(y)), "GRanges")),
                         .rf_canon(suppressWarnings(fun(x, y))), info = paste(op, "case", i))
        }
    }
})
