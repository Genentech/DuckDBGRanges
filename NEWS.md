# DuckDBGRanges 1.0.5

## Performance

- `findOverlaps()`, `countOverlaps()`, `overlapsAny()`, `subsetByOverlaps()` and the
  other overlap operations join the two tables on overlap with an inequality join over
  one position axis, where each sequence has a block of its own, so DuckDB plans an
  IEJoin and does not compare every range of a sequence with every range of the same
  sequence of the other table (`findOverlaps()` of a large query against a large subject:
  2.75 s to 0.24 s). With more than 500 sequences the hash join on the sequence name is
  kept, as it is the faster of the two there.
- `countOverlaps()` counts the hits of each query in DuckDB, and only one row for each
  query comes back.
- `range()` of a `DuckDBGRangesList` is one grouped query over the elements and not one
  for each element (50,000 elements: 13.2 s to 0.5 s).
- `intersect()` pairs the ranges with the same join (1e6 ranges: 75 s to 8.4 s).
- `nearest()` of a large query against a large subject is 6 times faster
  (32 s to 5.3 s); above 500 sequences it keeps the earlier plan.

# DuckDBGRanges 1.0.4

## Behavior changes

- `intersect()` clips its result to the lengths of the sequences, as `GenomicRanges` does:
  the end is at most the length where it is known, the start is at least 1, and a range that
  falls wholly outside is dropped. It returned the ranges as they overlapped, so for ranges
  past the end of a sequence of length 100 that run 95 to 130 and 90 to 140 it gave 95 to 130
  and now gives 95 to 100. `setdiff()` has clipped its result since 0.99.13.

## Bug fixes

- `setdiff()` of two `DuckDBGRanges` is a sweep over the starts and ends of both, and no
  longer joins every range of `x` with every range of `y` of its sequence and strand. On
  100,000 ranges for each input over 24 sequences it took 10.5 seconds (19.9 with
  `ignore.strand = TRUE`) and takes 0.3 now, with the same ranges (compared on 100,000
  ranges for each input and, with `GenomicRanges`, on seeded random cases). On 1,000,000
  ranges for each input the join did not finish one call in 10 minutes, and the sweep takes
  1.9 seconds (1.2 with `ignore.strand = TRUE`), with the collection of about 900,000 ranges
  into R included. The sweep reads each input once and clips the ranges of `x` to the lengths
  of the sequences that are known as part of the same query.
- `union()`, `intersect()` and `setdiff()` build one object, the result. They built one for
  each step (the ranges without their empty ranges, each reduced input, the clipped
  ranges), and each build counted the rows of everything below it with a query of its own and
  wrote the whole lazy query of the step into the next one again. A `setdiff()` of 7 ranges
  by 4 sent 55 statements to DuckDB and sends 2 now; `intersect()` sent 40 and sends 1, and
  `union()` sent 9 and sends 1. On those inputs `setdiff()` takes 0.09 seconds (3.4 before),
  `intersect()` 0.37 (0.9 before) and `union()` 0.19 (0.23 before).
- The sequence order of the ranges is written into the query, as a list of values, when the
  sequences number 500 or fewer. It was a temporary table that was never dropped: a
  `setdiff()` left 7 of them on each call, and now leaves none. `gaps()` still leaves one. A
  genome with more than 500 sequences keeps a temporary table.
- Internally, `.reduce_conn()` and `.drop_empty_conn()` give the lazy query of a reduction and
  of the ranges that have width, for the operations that have steps after them.

## Tests

- A seeded comparison with `GenomicRanges` for `reduce`, `disjoin`, `range`, `gaps`, `union`,
  `intersect` and `setdiff` on inputs numbered by row, keyed, and subset, with no ranges, only
  ranges of no width, duplicates, unknown sequence lengths and a level that only `y` has. It
  also checks what a comparison of ranges does not see: the row-number key, the order of
  the rows, and a subset by position. Six chains of operations are compared the same way, and
  the clipping of `intersect()` and `setdiff()` has cases of its own.
- The statements that an operation sends, the temporary tables that it leaves and the size of
  the SQL of its result have a budget in the tests that a change must not exceed.
- Every operation is checked with a repeated `set.seed()` and for a result that is read after
  its inputs are removed.
- The two random comparisons of `setdiff()` and `gaps()` with `GenomicRanges` that took
  most of the time of the suite run 10 rounds, where they ran 20 and 25. The rounds are the
  first of the same seeded streams.

# DuckDBGRanges 1.0.3

## Bug fixes

- `precede()`, `follow()`, `nearest()` and `distanceToNearest()` no longer join every query
  range to every subject range of its sequence. The time was worse than quadratic: with ranges
  spread over 3 sequences, `nearest()` took 1.5 seconds for 2,000 ranges, 5 for 4,000 and 66 for
  8,000. The nearest subject is now found by joins that DuckDB
  runs in sorted order, and 100,000 ranges take a few seconds. The results are the same
  except where noted below.
- `nearest(x, subject, select = "all")` and `distanceToNearest(select = "all")` agree with
  `GenomicRanges` where a range has a nearest subject on each side at the same distance: only
  the one that `precede()` finds is returned. Both were returned.

# DuckDBGRanges 1.0.2

## Behavior changes

- `intersect()`, `setdiff()` and `gaps()` leave out the ranges of no width (`end = start - 1`)
  of their arguments, as `GenomicRanges` does. An empty range in `y` of `intersect()` was in
  the result, and one in `y` of `setdiff()`, or in `x` of `gaps()`, cut a range or a gap in
  two. `reduce()`, `union()` and `disjoin()` agreed with `GenomicRanges` already.
- The levels that the constructor derives from the data when it is given no `seqinfo` are in
  the order of the bytes of the names, as DuckDB and Python order them. They were in the
  order of the locale, which puts `chr_random` before `chr1` in en_US and after `chrX` in C,
  so the same file had two orders of its levels, and ranges sort by level.

## Documentation

- The design vignette has a section on the contract for coordinates, strands and
  sequence information: a range of no width, what the set operations do with it, the strand
  values (a `"."` is a strand of its own, and `"*"` is what is meant), the mapping from a
  0-based, half-open interval, and what `seqinfo` is and where it comes from.

# DuckDBGRanges 1.0.1

## Bug fixes

- `dimtbls<-` on a `DuckDBGRanges` and a `DuckDBGRangesList` returns the object
  that was given, with the new tables, as the documentation says. It returned
  the underlying `DuckDBDataFrame`.

# DuckDBGRanges 0.99.14

## Changes

- Added the `Coverage` biocView to the DESCRIPTION, since `coverage()` is
  implemented for a `DuckDBGRanges`. Only the metadata of the package changed.

# DuckDBGRanges 0.99.13

## Bug fixes

- `setdiff()` returned ranges that run past the end of a sequence untrimmed. A
  `GRanges` builds `setdiff()` on `gaps()`, so its result lies within the
  sequence, from position 1 to the sequence length, wherever the length is
  known: with a length of 100, `setdiff()` of `85-145` and an empty set is
  `85-100`, and a range that lies wholly past the end is dropped. The result is
  now clipped in the same way. A sequence whose length is `NA` is not clipped.
  `union()` and `intersect()` do not trim in a `GRanges` and did not here.
- The temporary tables that `gaps()`, `setdiff()`, `trim()`, `restrict()`,
  `coverage()` with a shift, the position lookups and the key mapping create in
  the database were named with a number drawn from the random number generator,
  so after `set.seed()` the same name came up again. A table is created with
  `overwrite = TRUE`, so for a function that returns a lazy result, the second
  call replaced the table that the result of the first still read, and that
  result silently changed: with the same seed,
  `gaps()` of a sequence of length 100 gave `1-300` for its last gap once
  `gaps()` of a sequence of length 300 had been made. The names now come from
  `tempfile()`, which does not depend on the generator. Two names that were
  fixed, `"query_ranges"` and `"subject_temp"`, are made unique as well. Their
  tables are read before the function returns, so they were not wrong, but they
  relied on it.

## Internal changes

- The columns that the generated queries use for their own bookkeeping are named
  `__row_idx__`, `__shift__`, `__narrow_bad__`, `__seq_rank__`, `__strand_rank__`
  and `__bound_end__`. They used to start with a dot, and now follow the style of
  the columns that reach files and schemas, such as `__name__` and `__index__`.
  Only the names changed.

## Testing

- New tests compare `setdiff()` with a `GRanges` for ranges that run past the end
  of a sequence, for an empty second set, for a sequence of unknown length, and
  for random ranges with start positions below 1. They fail on the previous
  code.
- A new test keeps `union()` of two ranges that are far apart separate, for
  sequence lengths that are shorter and longer than the ranges and for an
  unknown length.
- New tests check that the temporary table names differ after a repeated
  `set.seed()`, and that `gaps()`, `setdiff()`, `trim()` and `restrict()` return
  the right result for the first of two inputs when both are made with the same
  seed and the first is collected last. They fail on the previous code.

# DuckDBGRanges 0.99.12

## Significant changes

- `sort()`, `order()`, `rank()`, `range()` and `is.unsorted()` now order ranges
  as a `GRanges` does: by seqlevel rank rather than by the seqname string, then
  by strand (`+`, `-`, `*`), then by start and end. Ties keep the original
  position of the range, also when `decreasing = TRUE`. Before, a seqlevel
  order such as `chr2, chr10` was replaced by the alphabetical order of the
  names, so results disagreed with the same data held as a `GRanges`.

## Bug fixes

- `rank(ties.method = "min")` now gives tied ranges the lowest rank of the tie
  group, as `GRanges` does.
- `shift()`, `narrow()`, `resize()`, `flank()`, `promoters()`, `terminators()`
  and `restrict()` now check their arguments up front. A vector-valued argument
  of the wrong length, or one that is not a single value where the method needs
  one, is rejected with a clear message at the call. Before, it failed late,
  inside the generated SQL, with an unrelated database error.
- Removed "no visible binding" NOTEs from `R CMD check` in the ordering code.
- `distanceToNearest(x, subject, select = "all")` failed with a database parser
  error, because a column name reached the generated SQL as the text
  `as.name('dist')`. It now returns the hits. `distanceToNearest()` also returns
  a `SortedByQueryHits`, as it does for a `GRanges`, where it used to return a
  plain `Hits`.
- `gaps()` returned no ranges for a seqlevel whose length is `NA`. It now keeps
  the gaps before and between the ranges and, as for a `GRanges`, has no gap
  after the last range, because the end of the sequence is unknown.
- `findOverlaps()` with `select` set to `"first"`, `"last"` or `"arbitrary"`
  returned an empty `Hits` when the query or the subject was empty. It now
  returns an integer vector, with an `NA` for each query when the subject is
  empty and `integer(0)` when the query is empty, as it does for a `GRanges`.
- `findOverlaps()` and the functions built on it now give the error that
  `GRanges` gives when `maxgap` and `minoverlap` are both set away from their
  defaults with `type = "any"`. Before, the pair was accepted.

## Testing

- New tests compare `sort()`, `order()`, `rank()`, `range()` and `is.unsorted()`
  with a `GRanges` over fixtures whose seqlevels, strands and ties are chosen to
  expose string-order and arbitrary-tie behaviour, and cover the new argument
  checks.
- New tests compare `findOverlaps()` with an empty side, `distanceToNearest()`
  with `select = "all"` and `gaps()` with unknown seqlengths against a
  `GRanges`, and check the `maxgap` and `minoverlap` error. They fail on the
  previous code.

# DuckDBGRanges 0.99.11

## Bug fixes

- `duplicated()` and `unique()` failed with "row names contain missing values"
  on a `DuckDBGRanges` with no key column (the default when `keycol` is not
  given). The method built its row-position lookup from the key values in the
  `keycols` slot, but for a table numbered by row that slot holds only a compact
  marker, so every object built without a `keycol`, and every result of
  `sort()`, `reduce()` or `gaps()`, failed. It now uses the row numbers as the
  positions and returns the result in row order. Objects with a `keycol` were
  not affected. Reported and fixed by Buyan Khurelbaatar (#1).
- `findOverlaps()`, `countOverlaps()`, `order()` and `rank()` returned positions
  that pointed at the wrong ranges when the object had a `keycol` whose order
  differed from the order in which DuckDB scans the rows. They numbered the rows
  with a plain `row_number()`, which follows the scan order, but a keyed object
  follows its key order. The two differ after subsetting by keys, for keys that
  are not in file order, and, with more than one thread, even for a fresh object.
  For example, after `x[c("c", "a")]`, `countOverlaps()` gave `1 0` instead of
  `0 1` and `order()` gave `1 2` instead of `2 1`. The positions now come from
  the object's own keys, as they already did for `pintersect()`, `psetdiff()`,
  `distance()` and `nearest()`. Reported and fixed by Buyan Khurelbaatar (#3).
- `order()` and `rank(ties.method = "first")` now break ties by the original
  position of the range, as they do for a `GRanges`. Before, ranges that were
  identical were ordered arbitrarily. Also by Buyan Khurelbaatar (#3).

## Testing

- New tests compare `duplicated()` and `unique()` for keyless ranges, and
  `findOverlaps()`, `countOverlaps()`, `order()` and `rank()` for keyed ranges
  whose keys are not in file order, against the same operations on a `GRanges`.
  Further tests cover subsets of keyless ranges, exact duplicates (ties) and
  `decreasing = TRUE`.

# DuckDBGRanges 0.99.10

## Bug fixes

- Fixed two Bioconductor `nebbiolo2` build-report `NOTE`s. Vendored local
  `.normarg_seqinfo1()`/`.normarg_seqinfo2()` helpers (used by the
  `DuckDBGRanges()` and `DuckDBGRangesList()` constructors to normalize a
  caller's `seqinfo`/`seqlengths` arguments, exactly as `GRanges()`'s own
  constructor does) instead of calling unexported
  `GenomicRanges:::normarg_seqinfo1()`/`normarg_seqinfo2()`. Replaced
  unanchored `\linkS4class{}`/`\link{}` Rd cross-references to classes
  defined in `GenomicRanges`, `Seqinfo`, `S4Vectors`, and `DuckDBDataFrame`
  with explicit `\link[pkg]{Target-class}` package anchors.

# DuckDBGRanges 0.99.9

## Bug fixes

- The `duckdb` R package's 2.0 release disables the deprecated arrow-style
  SQL lambda syntax (`x -> expr`) by default, ahead of its full removal in
  2.1. `DuckDBGRangesList`'s `start`/`end`/`width`/`strand` imputation
  (`DuckDBGRangesList-class.R`) and its `.row_idx`-based `end` column
  construction (`DuckDBGRangesList-utils.R`) both built `list_transform()`
  calls with `sql("x -> ...")` lambda bodies, so any lazy
  `DuckDBGRangesList` operation touching those code paths (including simply
  extracting a list element, as in the `DuckDBGRanges.Rmd` vignette's
  `grangeslist` chunk) failed at query materialization with a DuckDB
  "Binder Error: Deprecated lambda arrow (->) detected". Converted all four
  call sites to the new `lambda x: expr` syntax; `R CMD build` now completes
  without re-enabling the deprecated setting.

# DuckDBGRanges 0.99.8

## Documentation

- Benchmarking vignette: cleaned up the prose in the results section.

# DuckDBGRanges 0.99.7

## Testing

- `checkDuckDBGRanges()` started failing on the Bioconductor build machines
  (26 test failures, all "Attributes: < Component 'row.names': Modes:
  character, numeric >") after `GenomicRanges` 1.65.2 rewrote
  `as.data.frame.GenomicRanges()`: it used to default `row.names` to
  `names(x)` when not supplied, and now hardcodes `row.names = NULL`
  internally (an explicitly-passed `row.names` argument is silently
  discarded too), putting `names(x)` in a new `names` column instead.
  `checkDuckDBGRanges()`'s own `df <- as.data.frame(expected)` reference
  assumed the old convention, so its row names stopped matching
  `as.data.frame(object)`'s, which still carries real names as row names.
  Not a `DuckDBGRanges` bug: confirmed by installing the exact upstream
  commit and reproducing, then verifying `as.data.frame,DuckDBGRanges-method`
  itself was unaffected, since it goes through `DuckDBDataFrame`'s own
  conversion rather than `GenomicRanges`'s. Fixed by explicitly restoring
  `rownames(df) <- names(expected)` and dropping the new `names` column
  before comparing, which works against both old and new `GenomicRanges`.
  The same fix landed in `BiocDuckDB`'s copy of this helper, and in
  `BiocDuckDB::writeParquet.GenomicRanges()` itself, which had the same
  reliance on the old convention and so silently wrote positional numbers
  instead of real feature names as the `__name__` column whenever the
  source `GenomicRanges` had real names.

# DuckDBGRanges 0.99.6

## Bug fixes

- `nearest()`, `precede()`, `follow()`, and `distanceToNearest()` returned
  all-`NA` (or an empty `Hits`) for any `DuckDBGRanges` that does not carry an
  explicit keycol, which is the default for an object built from a plain file.
  Three separate defects were stacked here; the first two masked the third.
  - `.add_keycol_indices()` treated the `keycols` slot as a set of literal key
    values and inner-joined the table against them. A row-number-keyed frame
    does not store key values there: it stores the `c(NA, -n)` sentinel
    returned by `set_row_number()`. The join therefore matched nothing and
    silently emptied the result rather than erroring. The row position is now
    derived directly instead. Note that the frame's own `row_number` column
    cannot be used as the index as-is, since a subset keeps the parent's
    numbering (`g[3:4]` carries `3`, `4` for what are now positions `1` and
    `2`); a row-number-keyed object always iterates in ascending `row_number`
    order, so ranking over that column yields the required `1..n` position.
  - `.build_nearest_single_result()` used the collected index directly as a
    subscript. Now that the index is computed in SQL it arrives as
    `integer64`, and subsetting with an `integer64` vector silently returns
    `NA` for every position instead of indexing. (The `Hits`-building path was
    unaffected only because it already coerced with `as.integer()`.)
  - `nearest()` lacked the `is.na()` guard on the joined subject index that
    `distanceToNearest()` already had. The setup left-joins on seqnames, so a
    query range on a seqname with no subject produces a row whose subject
    bounds are `NULL`; because DuckDB's `greatest()` *skips* nulls rather than
    propagating them, `greatest(NULL, NULL, 0)` is `0`, so that row scored a
    perfect distance, won its own minimum-distance filter, and yielded a hit
    to a `NULL` subject. The directional `precede()`/`follow()` paths were
    never affected, as their validity comparisons against a `NULL` bound
    evaluate to `NULL` and drop the row.

  Every pre-existing test in this family supplied an explicit keycol, which is
  why none of this was covered. Reported in part as item R-G2 of the
  six-architect cross-engine parity review; the other two defects were found
  while reproducing it. All four generics are now checked against
  `GenomicRanges` for both keying modes.

- `psetdiff()` handled only one of the four ways `y[i]` can overlap `x[i]`,
  as its own header comment conceded ("assumes y is fully contained overlap
  scenario or edge-aligned"). A pair that does not overlap at all came back
  **wider** than `x`, and a pair where `y` covers `x` came back with a
  **negative width**, which is not merely a wrong number but unmaterializable
  (`each range must have a non-negative width`). A `y` sitting strictly
  inside `x` cannot be expressed as a single range, so base refuses it;
  this returned nonsense instead. The four shapes now match base:
  `(y_end + 1, x_end)` for a left-edge overlap, `(x_start, y_start - 1)` for
  a right-edge one, a zero-width range at `(x_start, x_start - 1)` when `y`
  covers `x`, an unchanged `x` when the two do not overlap, and an error when
  `y` falls strictly inside.

  Three further defects in the same method:
  - `seqnames` and `strand` compatibility were ignored entirely, so ranges
    were subtracted from one another across different chromosomes. Base
    leaves `x[i]` untouched whenever the pair cannot be compared.
  - `ignore.strand` was accepted and then never used. It is now honoured, and
    validated.
  - The result was passed through `.build_DuckDBGRanges()`'s default
    coordinate sort, which silently permuted it: `result[i]` was not
    `x[i]` minus `y[i]`. As with `pgap()`, the result is now ordered by the
    pairing index.

  Pairing also moves off a bare `row_number()` over DuckDB's undefined scan
  order onto `.add_keycol_indices()`, matching the `pgap()` rewrite. That is
  separately tracked as review item R-G4 for `punion()`/`pintersect()`, but
  correct pairing is a precondition for this method being correct at all.

  Reported as item R-G1 of the six-architect cross-engine parity review. The
  pre-existing test covered only left-edge overlaps, which is the single
  shape the old code got right; all four shapes are now checked against
  `GenomicRanges` for both keying modes and both `ignore.strand` settings.

- `punion()` and `pintersect()` shared the same defects `psetdiff()` had,
  through their common `.parallel_set_op()` engine, and base treats the two
  differently in a way that was not modelled at all:
  - `pintersect()` on a pair that does not overlap produced a **negative
    width**, which is unmaterializable (`each range must have a non-negative
    width`). Base returns a zero-width range at `(start(x), start(x) - 1)`,
    which is now the clamp applied whenever the coordinate expressions would
    invert.
  - `punion()` silently spanned a gap between the two members of a pair.
    Base errors unless `fill.gap = TRUE`.
  - `seqnames` and `strand` compatibility were not checked, so both
    operations combined ranges across different chromosomes. Base refuses
    such a pair outright in `punion()`, and returns the zero-width range in
    `pintersect()`.
  - `ignore.strand` was accepted and never used, as were `pintersect()`'s
    `strict.strand` (which tightens compatibility so `*` no longer matches
    `+`/`-`) and `drop.nohit.ranges` (which removes the zero-width results).
    All three are now honoured and validated.
  - Results were coordinate-sorted, so `result[i]` was not `x[i]` combined
    with `y[i]`. They are now ordered by the pairing index.

- `distance(x, y)` returned a number instead of `NA` for a pair on different
  seqnames whenever either strand was `*`. The strand `|` chain was not
  parenthesized inside the `&`, and dbplyr does not add the parentheses
  itself, so under SQL's precedence the rendered predicate reduced to
  "same seqname AND strands equal OR x is `*` OR y is `*`" and any `*` strand
  made the pair valid on its own. The pre-existing test missed it because it
  never combined a seqname mismatch with a `*` strand. This is the same
  hazard already documented on `pgap()`.

- The remaining element-wise operations (`punion()`, `pintersect()`, and
  `distance()`) now pair `x[i]` with `y[i]` through each object's recorded
  key rather than a bare `row_number()` over DuckDB's undefined scan order,
  completing the correction the `pgap()` rewrite began and `psetdiff()`
  continued. Reported as item R-G4 of the six-architect cross-engine parity
  review; the correctness defects above were found while fixing it. All
  three are now checked against `GenomicRanges` with and without an explicit
  keycol.

- `narrow()` silently accepted requests base refuses, and in two of them
  returned a range **wider** than the one it was given, which is the opposite
  of what the function is for.
  - A supplied `width` fixes whichever side was left `NA`, so exactly one of
    `start`/`end` must be `NA`. `narrow(x, width = w)` on its own had nothing
    to anchor to and quietly anchored at the start, and supplying all three
    of `start`/`end`/`width` quietly ignored `end`. Both now error, as in
    base.
  - `narrow()` may only shrink a range (base solves the request with
    `allow.nonnarrowing = FALSE`), and may not invert one. Requests such as
    `narrow(x, start = 5, end = 200)` on a 101-wide range previously returned
    `104-299`, extending well past the original. These now error. The check is
    per row, matching base, so it also catches a request that is legal for
    some ranges in the object but not others; it costs one aggregate query.

  The review reported this as item R-G3, described as `narrow(width = w)`
  leaving the coordinates unchanged while writing an inconsistent `width`.
  That part does not reproduce: `.modify_DuckDBGRanges_datacols()` recomputes
  `end` as `start + width - 1` whenever only the width changes, so the object
  stays self-consistent. The real divergence is the missing validation above.
  Every solvable form of the call already agreed with `GenomicRanges` and
  still does.

## Internal changes

- `case_when` is now declared in the `@importFrom` tags of `trim()`,
  `restrict()`, `reduce()`, and `setdiff()`, which all use it. They had been
  relying on the import declared by `psetdiff()`, which no longer needs it.

# DuckDBGRanges 0.99.5

## New features

- Added `coverage()` for `DuckDBGRanges`, computed lazily via the same
  delta-event + window-function `cumsum()` sweep-line pattern already used by
  `disjoin()`/`gaps()`: only the compact per-seqname breakpoint table is
  collected (bounded by the number of ranges, never by genome length), and a
  real `SimpleRleList` is built from it, matching
  `GenomicRanges::coverage()`'s value type (integer unless a non-integer
  `weight` is used). `shift` and `width` (per-seqlevel, truncating or
  zero-padding) are supported, including clipping a range that lands (partly
  or entirely) before position 1 after `shift`, exactly as
  `GenomicRanges::coverage()` does, rather than erroring. `weight` is
  scalar-only for now (a per-range vector or mcols-column-name weight is not
  supported, and errors clearly rather than risking a silent row-order
  misalignment).

## Bug fixes

- Previously, calling `coverage()` on a `DuckDBGRanges` object crashed with a
  C stack overflow: with no `coverage()` method of its own, it inherited
  `coverage,GenomicRanges-method`, which calls
  `split(ranges(x), seqnames(x))`, and `ranges,DuckDBGRanges-method` returns
  a `DuckDBDataFrame` rather than real `IRanges`. The new method above takes
  priority via S4 dispatch, so this no longer happens.

# DuckDBGRanges 0.99.4

## Bug fixes

- `pgap(x="DuckDBGRanges", y="DuckDBGRanges")` is rewritten as a genuine, lazy
  SQL implementation (no `collect()`). Previously the method built a SQL
  pipeline for the non-overlapping-gap case, discarded it unused, and always
  fell back to materializing both inputs and delegating to
  `IRanges::pgap()`; every call, including through the `DuckDBGRanges,GRanges`
  and `GRanges,DuckDBGRanges` methods, paid for a wasted SQL round trip and
  never stayed lazy despite otherwise participating in the package's SQL
  pushdown design. Also fixes a latent return-type inconsistency where a
  zero-length call returned a `DuckDBGRanges` while every other call returned
  a `GRanges`.
  - The gap formula (`start = min(end(x), end(y)) + 1`,
    `end = max(max(start(x), start(y)) - 1, min(end(x), end(y)))`) matches
    `IRanges:::pgap,IntegerRanges,IntegerRanges`, including its convention of
    a zero-width range at the boundary for overlapping or adjacent pairs.
  - `x[i]`/`y[i]` are paired by each object's own recorded key values via
    `.add_keycol_indices()` (the same mechanism `.setup_nearest_neighbor_join()`
    uses for `nearest()`/`precede()`/`follow()`), not a plain `row_number()`;
    a plain `row_number()` has no guaranteed correspondence to a table's
    logical row order across separate query executions and can silently
    mispair rows. Row-number-keyed (no explicit `keycol`) `DuckDBGRanges`
    inputs now error clearly rather than risk a silently wrong pairing.
  - `x[i]`/`y[i]` compatibility (matching `seqnames`, and unless
    `ignore.strand`, compatible `strand`) is validated in SQL, erroring like
    `IRanges::pgap()` on a mismatch; the new `ignore.strand` argument is
    threaded through the `DuckDBGRanges,GRanges`/`GRanges,DuckDBGRanges`
    methods as well.
  - The result is ordered to match the original `x`/`y` pairing rather than
    the lazy-builder helper's default coordinate sort, which would otherwise
    silently permute the result.
  - The result is now a lazy `DuckDBGRanges`, consistent with `range()` and
    `reduce()`, rather than a materialized `GRanges`.

## Testing

- Updated the `pgap()` tests for the `DuckDBGRanges` return type and added
  coverage for the seqnames/strand compatibility errors (including
  `ignore.strand`) and the row-number-keyed guard.

# DuckDBGRanges 0.99.3

## Follow-up review changes

- Adopted the undotted names for the shared BiocDuckDB internal generics, per the
  Bioconductor guideline that `.`-prefixed names should not be exported:
  `.keycols` -> `keycols`, `.has_row_number` -> `has_row_number`,
  `.set_row_number` -> `set_row_number`, and
  `.makePrettyCharacterMatrixForDisplay` -> `makePrettyCharacterMatrixForDisplay`.
  Updated the `importFrom`/`exportMethods` entries, the `DuckDBGRanges` and
  `DuckDBGRangesList` method definitions, and all call sites. Requires the
  renamed version of DuckDBDataFrame.
- Replaced `sapply(..., simplify = FALSE)` with `setNames(lapply(...), ...)` in
  the `mcols` normalization (preserving the element names), and `1:h` with
  `seq_len(h)` in the display method, resolving the corresponding `R CMD
  BiocCheck` NOTEs.
- Used `system2()` instead of `system()` in `inst/scripts/run_vignette_benchmarks.R`.

## Documentation

- Benchmarking vignette: wrapped the live comparison in `system.time()` so the
  runtimes are visible, and rewrote the summary section as prose.
- Replaced em dashes with commas (or parentheses) in the vignettes.

# DuckDBGRanges 0.99.2

## Documentation

- Added `URL` and `BugReports` fields to DESCRIPTION.
- Added a package-level man page (`?DuckDBGRanges`).
- Removed the redundant `library(BiocStyle)` call from the vignettes (the
  `BiocStyle::html_document` output and `::`-qualified helpers apply the style
  without loading the package). Applied suite-wide for consistency with the
  Bioconductor review of DuckDBDataFrame.

# DuckDBGRanges 0.99.1

## Documentation

- Added `\value` sections (roxygen `@return`) to the `DuckDBGRanges` and
  `DuckDBGRangesList` class and utility man pages, documenting the values
  returned by the constructors, accessors, replacement, coercion, and
  range-operation methods. Resolves the `R CMD BiocCheck` "missing \value"
  WARNING.

# DuckDBGRanges 0.9.8

## Testing and diagnostics

- Added a query-plan **regression guard** for interval overlaps (no change to
  overlap results or their current speed). A new internal `.explainQuery()`
  returns DuckDB's plan for a lazy query, and a test uses it to assert the
  overlap join stays an IEJoin / range join rather than degrading to a
  `NESTED_LOOP_JOIN` over the full cross product (which OOMs on skewed inputs).
  Interval overlap is a range join, not an ASOF (nearest-match) join. The
  overlap join was factored into an internal `.overlap_join_tbl()` helper so its
  plan can be inspected without collecting.

# DuckDBGRanges 0.9.7

## Changes

- Relicensed under the MIT License.

# DuckDBGRanges 0.9.6

## Bug fixes

- `precede()`/`follow()` with `select = "all"` now return only the subject(s) at
  the **nearest** distance (the ties), matching base GenomicRanges — previously
  they returned every directional subject. The `select = "first"`/`"last"` paths
  were already correct; the `"all"` branch was missing the min-distance filter.
- `distance()` now returns `NA` for a paired range on a **different seqname** or
  (unless `ignore.strand = TRUE`) an **incompatible strand** (`+` vs `-`; `*`
  matches any strand), matching base `GenomicRanges::distance`. Previously it
  ignored seqnames and strand and returned a bare coordinate gap. Added an
  `ignore.strand` argument.

# DuckDBGRanges 0.9.5

## Bug fixes

- `narrow()` now treats a **negative `start`** as a position counting back from
  the range end (`-1` is the last base), matching base `IRanges::narrow`
  (`solveUserSEW`) and the existing negative-`end` behaviour. Previously a
  negative `start` was applied as `start + (start - 1)`, walking left of the
  range start and producing an invalid interval. The start/end/width expressions
  are rebuilt so every sign-and-`width` combination is correct; because the
  `datacols` expressions flatten to SQL without parentheses, each is kept as a
  `column +/- scalar` (never a subtraction of a compound). Oracle-tested against
  base `narrow` across positive/negative `start`/`end` and their `width`
  combinations.
- `nearest(x)` and `distanceToNearest(x)` (no `subject`) now exclude self-hits,
  matching base GenomicRanges' `drop.self = TRUE` for the missing-subject form:
  a range is never its own nearest neighbour, so its next-nearest is returned
  instead of itself (distance 0). Previously both delegated to the two-argument
  form against `x` itself, so every range matched itself. The explicit
  `nearest(x, x)` / `distanceToNearest(x, x)` forms still keep self-hits, as in
  base. (`precede`/`follow` were already correct — their strict inequalities
  never admit a self-match.) Added a self-query test comparing to the base oracle.
- `nearest`/`precede`/`follow`/`distanceToNearest` now treat strand `"*"` as
  compatible with any strand, matching base GenomicRanges: `"+"` pairs with
  `{+,*}`, `"-"` with `{-,*}`, and `"*"` with all. The neighbour join used a
  strict equi-join on strand, which silently dropped every `"*"` pair (a `"*"`
  query against `"+"`/`"-"` subjects returned `NA`). The join is now on
  `seqnames` only, followed by a strand-compatibility filter.
- `precede()` and `follow()` are now strand-directional. Base defines them in the
  transcription direction — for a `"-"` strand query the roles of upstream and
  downstream are reversed, and for a `"*"` query the direction is chosen per
  subject strand. The previous implementation used a fixed genomic-coordinate
  direction regardless of strand, so results were inverted on the `"-"` strand.
  The convention is now selected per row (`subj_start > end` vs `subj_end <
  start`) via `use_minus = strand == "-" | (strand == "*" & subj_strand == "-")`,
  ranking by the transcription-direction gap; `ignore.strand = TRUE` collapses to
  the `"+"` convention as before. `follow()` keeps its base `select = "last"`
  (largest index) tie-break, `precede()` its `select = "first"` (smallest index).
  Added oracle tests against base GenomicRanges across `+`/`-`/`*` queries with
  mixed-strand subjects, plus tie-break tests.

# DuckDBGRanges 0.9.4

## Bug fixes

- `resize(x, width, fix = "center")` now matches base `IRanges::resize()`:
  `new_start = start + (width(x) - width) %/% 2`, anchored at the (strand-independent)
  center with an exact integer width. The previous implementation used the midpoint
  `(start + end) / 2` with true division --- yielding fractional coordinates for
  even-width ranges --- and `center + width %/% 2 - 1`, which returned `width - 1`
  for odd target widths. Added `fix = "center"` cases to the `resize` tests.

# DuckDBGRanges 0.9.3

## Documentation

- Restructured the vignettes into a user-first set, replacing the single
  internals-heavy *Architecture of the DuckDBGRanges Package*:
  - *Introduction to DuckDBGRanges* --- motivation, construction, and the common
    operations (accessors, subsetting, range operations, the filter-then-materialize
    workflow, `DuckDBGRangesList`).
  - *Benchmarking DuckDBGRanges* --- a best-effort comparison against in-memory
    `GRanges` on scATAC-seq (1M peaks) and variant (10M variants) scenarios,
    rendered from precomputed results so the vignette builds quickly.
  - *Design and extension of DuckDBGRanges* --- the five coordinate columns, class
    structure, SQL translation, and the `LIST[]` representation of grouped ranges,
    for developers.
- Added `inst/scripts/` with the offline benchmark generator
  (`run_vignette_benchmarks.R`) and the vignette table helpers
  (`make_timings_table.R`), following the `HDF5Array` performance-vignette
  precompute pattern.
- Rewrote the README.
