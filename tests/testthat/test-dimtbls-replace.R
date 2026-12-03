# dimtbls<- returns the object it was given, not its frame.

test_that("dimtbls<- returns the DuckDBGRanges it was given", {
    object <- DuckDBGRanges(granges_tf, seqnames = "seqnames", start = "start",
                            end = "end", keycol = "id")
    tbls <- DuckDBDataFrame::dimtbls(object)
    object2 <- object
    DuckDBDataFrame::dimtbls(object2) <- tbls
    expect_s4_class(object2, "DuckDBGRanges")
    expect_identical(length(object2), length(object))
})

test_that("dimtbls<- returns the DuckDBGRangesList it was given", {
    object <- DuckDBGRangesList(grlist_tf, seqnames = "seqnames", start = "start",
                                end = "end", strand = "strand", keycol = "id")
    tbls <- DuckDBDataFrame::dimtbls(object)
    object2 <- object
    DuckDBDataFrame::dimtbls(object2) <- tbls
    expect_s4_class(object2, "DuckDBGRangesList")
    expect_identical(length(object2), length(object))
})
