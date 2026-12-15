#' Utilities for DuckDBGRanges objects
#'
#' @description
#' Various utility methods for DuckDBGRanges objects including overlap detection,
#' intra-range transformations, inter-range operations, and comparison methods.
#' These methods translate R operations into efficient SQL queries executed
#' directly in DuckDB.
#'
#' @details
#' The DuckDBGRanges methods translate genomic range operations into SQL queries,
#' enabling efficient manipulation of large disk-backed genomic annotations
#' without loading them into memory.
#'
#' @section Overlap Methods:
#' In the code snippets below, \code{query} and \code{subject} can be GRanges
#' or DuckDBGRanges objects, with at least one being a DuckDBGRanges:
#' \describe{
#'   \item{\code{findOverlaps(query, subject, maxgap=-1L, minoverlap=0L,
#'     type=c("any", "start", "end", "within", "equal"),
#'     select=c("all", "first", "last", "arbitrary"),
#'     ignore.strand=FALSE)}:}{
#'     Find overlapping intervals between query and subject via SQL JOIN.
#'     Returns a \link[S4Vectors]{Hits-class} object.
#'   }
#'   \item{\code{countOverlaps(query, subject, maxgap=-1L, minoverlap=0L,
#'     type=c("any", "start", "end", "within", "equal"),
#'     ignore.strand=FALSE)}:}{
#'     Count overlapping intervals for each query element.
#'     Returns an integer vector.
#'   }
#'   \item{\code{overlapsAny(query, subject, maxgap=-1L, minoverlap=0L,
#'     type=c("any", "start", "end", "within", "equal"), ...)}:}{
#'     Test if each query element overlaps any element in subject.
#'     Returns a logical vector.
#'   }
#'   \item{\code{subsetByOverlaps(x, ranges, maxgap=-1L, minoverlap=0L,
#'     type=c("any", "start", "end", "within", "equal"),
#'     invert=FALSE, ...)}:}{
#'     Subset x to elements that overlap ranges.
#'     When x is a DuckDBGRanges, returns a DuckDBGRanges object.
#'     When x is a GRanges, returns a GRanges object.
#'     Implemented using \code{overlapsAny} internally.
#'   }
#' }
#'
#' @section Intra-range Methods:
#' Intra-range methods transform individual ranges. The \code{x} parameter is
#' a DuckDBGRanges object, and these methods return a GRanges object:
#' \describe{
#'   \item{\code{shift(x, shift=0L, use.names=TRUE)}:}{
#'     Shift all ranges by the specified amount. Returns a GRanges object.
#'   }
#'   \item{\code{narrow(x, start=NA, end=NA, width=NA, use.names=TRUE)}:}{
#'     Narrow ranges by specifying new start/end/width relative to current ranges.
#'     Returns a GRanges object.
#'   }
#'   \item{\code{resize(x, width, fix="start", use.names=TRUE, ignore.strand=FALSE)}:}{
#'     Resize ranges to specified width, anchored by fix position.
#'     Returns a GRanges object.
#'   }
#'   \item{\code{flank(x, width, start=TRUE, both=FALSE, use.names=TRUE, ignore.strand=FALSE)}:}{
#'     Get flanking regions of specified width. Returns a GRanges object.
#'   }
#'   \item{\code{promoters(x, upstream=2000, downstream=200, use.names=TRUE)}:}{
#'
#'     Get promoter regions (upstream and downstream of TSS).
#'     Returns a GRanges object.
#'   }
#'   \item{\code{terminators(x, upstream=2000, downstream=200, use.names=TRUE)}:}{
#'     Get terminator regions (upstream and downstream of TES).
#'     Returns a GRanges object.
#'   }
#' }
#'
#' @section Inter-range Methods:
#' Inter-range methods operate across multiple ranges:
#' \describe{
#'   \item{\code{range(x, ..., with.revmap=FALSE, ignore.strand=FALSE, na.rm=FALSE)}:}{
#'     Returns the range (min start to max end) per seqname/strand combination.
#'     Computed via SQL MIN/MAX aggregation. Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{reduce(x, drop.empty.ranges=FALSE, min.gapwidth=1L, with.revmap=FALSE,
#'     with.inframe.attrib=FALSE, ignore.strand=FALSE)}:}{
#'     Merge overlapping and adjacent ranges into single ranges per seqname/strand.
#'     Uses SQL window functions to identify merge groups. Returns a DuckDBGRanges object.
#'     Note: \code{with.revmap} and \code{with.inframe.attrib} are not supported.
#'   }
#'   \item{\code{gaps(x, start=1L, end=seqlengths(x), ignore.strand=FALSE)}:}{
#'     Find gaps (uncovered regions) between ranges per seqname/strand.
#'     Uses \code{reduce()} internally then computes gaps between consecutive ranges.
#'     Returns a DuckDBGRanges object.
#'     Note: When \code{ignore.strand=FALSE}, only returns gaps for seqname/strand
#'     combinations present in the input data, unlike GRanges which returns gaps
#'     for all possible combinations. Use \code{ignore.strand=TRUE} for exact
#'     matching behavior.
#'   }
#'   \item{\code{disjoin(x, with.revmap=FALSE, ignore.strand=FALSE)}:}{
#'     Break ranges into non-overlapping pieces at all breakpoints.
#'     Creates intervals between consecutive unique start/(end+1) positions.
#'     Returns a DuckDBGRanges object.
#'     Note: \code{with.revmap} is not supported.
#'   }
#'   \item{\code{coverage(x, shift=0L, width=NULL, weight=1L, method=c("auto", "sort", "hash"), ...)}:}{
#'     Compute per-base coverage depth per seqname (strand is ignored, as in
#'     \code{GenomicRanges::coverage}). Uses the same delta-event and
#'     window-function \code{cumsum()} SQL as \code{disjoin()}/\code{gaps()},
#'     collecting only the compact per-seqname breakpoint table before
#'     building a \code{SimpleRleList}. \code{shift} and \code{width} are
#'     recycled per seqlevel; a range shifted so that it falls (partly or
#'     entirely) before position 1 is clipped to position 1, matching
#'     \code{GenomicRanges::coverage} rather than erroring. \code{method} is
#'     accepted for API compatibility and ignored. Note: \code{weight} must be
#'     a single number; a per-range vector or an mcols column name is not
#'     supported.
#'   }
#' }
#'
#' @section Set Operations:
#' Set operations combine two DuckDBGRanges objects:
#' \describe{
#'   \item{\code{union(x, y, ignore.strand=FALSE)}:}{
#'     Union of ranges from x and y. Combines ranges then reduces overlapping ones.
#'     Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{intersect(x, y, ignore.strand=FALSE)}:}{
#'     Intersection of ranges. Returns regions covered by both x and y.
#'     Uses SQL JOIN with overlap detection and GREATEST/LEAST for coordinates.
#'     Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{setdiff(x, y, ignore.strand=FALSE)}:}{
#'     Set difference. Returns regions in x that are not covered by y.
#'     Computes fragments by subtracting overlapping y ranges from x.
#'     Returns a DuckDBGRanges object.
#'   }
#' }
#'
#' @section Nearest Neighbor Methods:
#' Methods for finding the nearest ranges in a subject:
#' \describe{
#'   \item{\code{precede(x, subject, select=c("first", "all"), ignore.strand=FALSE)}:}{
#'     For each range in x, find the index of the first range in subject that
#'     it precedes (i.e., the first subject range starting after x ends).
#'     Overlapping ranges are excluded. Returns an integer vector with NAs for
#'     ranges with no qualifying match, or a Hits object if select="all".
#'   }
#'   \item{\code{follow(x, subject, select=c("last", "all"), ignore.strand=FALSE)}:}{
#'     For each range in x, find the index of the last range in subject that
#'     x follows (i.e., the last subject range ending before x starts).
#'     Overlapping ranges are excluded. Returns an integer vector with NAs for
#'     ranges with no qualifying match, or a Hits object if select="all".
#'   }
#'   \item{\code{nearest(x, subject, select=c("arbitrary", "all"), ignore.strand=FALSE)}:}{
#'     For each range in x, find the index of the nearest range in subject.
#'     Distance is 0 for ranges that overlap or touch. Like
#'     \code{GenomicRanges}, when the nearest range on each side of x is as near
#'     as the other, \code{select="all"} returns only the one that
#'     \code{precede} finds, and \code{select="arbitrary"} one of ties.
#'     Returns an integer vector or Hits object.
#'     When \code{subject} is omitted (\code{nearest(x)}), each range's nearest
#'     neighbour is found among the \emph{other} ranges of x -- a range is never
#'     its own nearest neighbour -- matching base GenomicRanges' \code{drop.self}.
#'   }
#'   \item{\code{distanceToNearest(x, subject, ignore.strand=FALSE, select=c("arbitrary", "all"))}:}{
#'     Find the nearest range and compute the distance. Returns a Hits object
#'     with a "distance" metadata column containing the distances. As with
#'     \code{nearest}, the \code{subject}-omitted form excludes self-hits.
#'   }
#' }
#'
#' @section Comparison Methods:
#' Methods for comparing DuckDBGRanges elements:
#' \describe{
#'   \item{\code{duplicated(x, incomparables=FALSE, fromLast=FALSE)}:}{
#'     Find duplicate ranges using SQL window functions. Returns a DuckDBColumn.
#'   }
#'   \item{\code{unique(x, incomparables=FALSE, fromLast=FALSE)}:}{
#'     Get unique ranges. Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{match(x, table, nomatch=NA_integer_, incomparables=NULL)}:}{
#'     Find matches between DuckDBGRanges objects using SQL JOIN.
#'     Returns a DuckDBColumn.
#'   }
#' }
#'
#' @section Parallel Set Operations:
#' Parallel (element-wise) set operations between two DuckDBGRanges or
#' between DuckDBGRanges and GRanges objects. When one argument is a GRanges,
#' it is automatically converted to a DuckDBGRanges for optimized computation:
#' \describe{
#'   \item{\code{punion(x, y, fill.gap=FALSE, ignore.strand=FALSE)}:}{
#'     Parallel union of ranges. Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{pintersect(x, y, drop.nohit.ranges=FALSE, ignore.strand=FALSE)}:}{
#'     Parallel intersection of ranges. Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{psetdiff(x, y, ignore.strand=FALSE)}:}{
#'     Parallel set difference of ranges. Returns a DuckDBGRanges object.
#'   }
#' }
#'
#' @section Distance Methods:
#' Methods for computing distances between ranges:
#' \describe{
#'   \item{\code{distance(x, y, ignore.strand=FALSE)}:}{
#'     Compute pairwise distances between ranges.
#'     Returns an integer vector.
#'   }
#' }
#'
#' @section Ordering Methods:
#' Methods for ordering and sorting DuckDBGRanges objects:
#' \describe{
#'   \item{\code{sort(x, decreasing=FALSE, ignore.strand=FALSE)}:}{
#'     Sort ranges by seqnames, strand, start, and width using SQL ORDER BY.
#'     Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{order(..., na.last=TRUE, decreasing=FALSE)}:}{
#'     Get the ordering permutation using SQL window functions.
#'     Returns an integer vector.
#'   }
#'   \item{\code{is.unsorted(x, na.rm=FALSE, strictly=FALSE, ignore.strand=FALSE)}:}{
#'     Check if ranges are unsorted with respect to genomic order.
#'     Returns a logical scalar.
#'   }
#'   \item{\code{rank(x, na.last=TRUE, ties.method=c("first", "min"), ignore.strand=FALSE)}:}{
#'     Get ranks of ranges using SQL window functions.
#'     Only \code{ties.method="first"} and \code{ties.method="min"} are supported
#'     for DuckDBGRanges (other methods like "average", "last", "random", "max"
#'     are not implemented).
#'     Returns an integer vector.
#'   }
#' }
#'
#' @section Range Restriction Methods:
#' Methods for restricting ranges to bounds:
#' \describe{
#'   \item{\code{trim(x, use.names=TRUE)}:}{
#'     Trim out-of-bound ranges on non-circular sequences to their seqlengths.
#'     Returns a DuckDBGRanges object.
#'   }
#'   \item{\code{restrict(x, start=NA, end=NA, keep.all.ranges=FALSE, use.names=TRUE)}:}{
#'     Restrict ranges to specified start/end bounds using SQL GREATEST/LEAST.
#'     Returns a DuckDBGRanges object.
#'   }
#' }
#'
#' @section Tiling Methods:
#' Methods for dividing ranges into sub-ranges:
#' \describe{
#'   \item{\code{tile(x, n, width)}:}{
#'     Divide each range into tiles. Specify either 'n' (number of tiles per
#'     range) or 'width' (tile width). Returns a GRangesList with one element
#'     per input range. Note: materializes data for processing.
#'   }
#'   \item{\code{slidingWindows(x, width, step=1L)}:}{
#'     Generate sliding windows of specified 'width' moving by 'step' positions.
#'     Returns a GRangesList. Note: materializes data for processing.
#'   }
#'   \item{\code{pgap(x, y, ignore.strand=FALSE)}:}{
#'     Compute pairwise gaps between ranges in x and y, entirely in SQL. For
#'     each pair, returns the gap region between the two ranges, or a
#'     zero-width range at the boundary if they overlap or are adjacent.
#'     Errors if a pair has incompatible seqnames, or (unless
#'     \code{ignore.strand}) incompatible strand. Returns a DuckDBGRanges
#'     object.
#'   }
#' }
#'
#' @param query,x A GRanges or DuckDBGRanges object.
#' @param subject,ranges A GRanges or DuckDBGRanges object.
#' @param y For parallel set operations, a GRanges or DuckDBGRanges object of
#'   the same length as \code{x}.
#' @param table For \code{match}, a DuckDBGRanges object to match against.
#' @param maxgap A non-negative integer. Intervals with a separation of
#'   \code{maxgap} or less are considered to be overlapping. Default is -1L
#'   (no gap allowed).
#' @param minoverlap A non-negative integer. The minimum number of base pairs
#'   that must be overlapping for two intervals to be considered overlapping.
#'   Default is 0L.
#' @param type The type of overlap. Currently only \code{"any"} is supported
#'   for DuckDBGRanges.
#' @param select When \code{"all"} (default), returns all overlapping pairs.
#'   When \code{"first"}, \code{"last"}, or \code{"arbitrary"}, returns a
#'   single match per query element.
#' @param ignore.strand If \code{TRUE}, strand information is ignored when
#'   computing operations. Default is \code{FALSE}.
#' @param invert For \code{subsetByOverlaps}, if \code{TRUE}, returns elements
#'   that do NOT overlap. Default is \code{FALSE}.
#' @param shift For \code{shift}, the amount to shift ranges (can be negative).
#' @param width For \code{resize} and \code{flank}, the target width.
#' @param fix For \code{resize}, where to anchor: "start", "end", or "center".
#' @param start,end For \code{narrow}, the new start/end positions relative to
#'   current ranges; a negative value counts back from the range end (\code{-1}
#'   is the last base), matching base \code{IRanges::narrow}. For \code{flank},
#'   if \code{TRUE} get upstream flanks.
#' @param both For \code{flank}, if \code{TRUE} get flanks on both sides.
#' @param upstream,downstream For \code{promoters}/\code{terminators}, distances.
#' @param use.names If \code{TRUE}, preserve names in output.
#' @param fill.gap For \code{punion}, if \code{TRUE} fill gaps between ranges.
#' @param drop.nohit.ranges For \code{pintersect}, if \code{TRUE} drop
#'   non-intersecting pairs.
#' @param with.revmap For \code{range}, if \code{TRUE} include reverse mapping.
#' @param na.rm,incomparables,fromLast,nomatch
#'   Standard R arguments for comparison functions.
#' @param decreasing For \code{sort} and \code{order}, if \code{TRUE} sort in
#'   decreasing order. Default is \code{FALSE}.
#' @param na.last For \code{order} and \code{rank}, handling of NA values.
#' @param strictly For \code{is.unsorted}, if \code{TRUE} check for strict
#'   ordering (no ties). Default is \code{FALSE}.
#' @param ties.method For \code{rank}, method for handling ties.
#'   Only \code{"first"} and \code{"min"} are supported for DuckDBGRanges.
#' @param keep.all.ranges For \code{restrict}, if \code{TRUE} keep ranges
#'   that become invalid after restriction. Default is \code{FALSE}.
#' @param method For \code{order}, sorting method (ignored, included for
#'   compatibility).
#' @param ... Additional arguments passed to methods.
#'
#' @author Patrick Aboyoun
#'
#' @seealso
#' \itemize{
#'   \item \code{\link{DuckDBGRanges-class}} for the main class
#'   \item \code{\link[IRanges]{findOverlaps}} for the generic function
#'   \item \code{\link[GenomicRanges]{findOverlaps-methods}} for GRanges methods
#' }
#'
#' @examples
#' # Load required packages
#' library(GenomicRanges)
#'
#' # Create example DuckDBGRanges
#' df <- data.frame(
#'     seqnames = c("chr1", "chr1", "chr2", "chr2"),
#'     start = c(100, 200, 150, 300),
#'     end = c(150, 250, 200, 350),
#'     strand = c("+", "-", "+", "-"),
#'     score = 1:4
#' )
#' tf <- tempfile(fileext = ".parquet")
#' arrow::write_parquet(df, tf)
#' subject <- DuckDBGRanges(tf, seqnames = "seqnames", start = "start",
#'                          end = "end", strand = "strand", mcols = "score")
#'
#' # Create query GRanges
#' query <- GRanges(c("chr1:120-180", "chr2:100-400"))
#'
#' # Find overlaps
#' hits <- findOverlaps(query, subject)
#'
#' # Count overlaps
#' counts <- countOverlaps(query, subject)
#'
#' # Test for any overlaps
#' any_ov <- overlapsAny(query, subject)
#'
#' # Subset by overlaps (uses overlapsAny internally)
#' subset <- subsetByOverlaps(query, subject)
#'
#' @return
#' Overlap methods return a \link[S4Vectors]{Hits} object
#' (\code{findOverlaps()}), an integer vector (\code{countOverlaps()}), a
#' logical vector (\code{overlapsAny()}), or a DuckDBGRanges
#' (\code{subsetByOverlaps()}). Intra-range methods (\code{shift()},
#' \code{narrow()}, \code{resize()}, \code{flank()}, \code{promoters()},
#' \code{terminators()}) return a \link[GenomicRanges]{GRanges}. Inter-range,
#' set-operation, range-restriction, and tiling methods (such as \code{range()}
#' and \code{reduce()}) return a DuckDBGRanges (or DuckDBGRangesList where the
#' result is grouped). Nearest-neighbor, distance, comparison, and ordering
#' methods return the corresponding integer or logical vectors (or a
#' \link[S4Vectors]{Hits}).
#'
#' @aliases findOverlaps,GRanges,DuckDBGRanges-method
#' @aliases findOverlaps,DuckDBGRanges,DuckDBGRanges-method
#' @aliases findOverlaps,DuckDBGRanges,GRanges-method
#' @aliases countOverlaps,GRanges,DuckDBGRanges-method
#' @aliases countOverlaps,DuckDBGRanges,DuckDBGRanges-method
#' @aliases countOverlaps,DuckDBGRanges,GRanges-method
#' @aliases overlapsAny,GRanges,DuckDBGRanges-method
#' @aliases overlapsAny,DuckDBGRanges,DuckDBGRanges-method
#' @aliases overlapsAny,DuckDBGRanges,GRanges-method
#' @aliases subsetByOverlaps,DuckDBGRanges,DuckDBGRanges-method
#' @aliases subsetByOverlaps,DuckDBGRanges,GRanges-method
#' @aliases shift,DuckDBGRanges-method
#' @aliases narrow,DuckDBGRanges-method
#' @aliases resize,DuckDBGRanges-method
#' @aliases flank,DuckDBGRanges-method
#' @aliases promoters,DuckDBGRanges-method
#' @aliases terminators,DuckDBGRanges-method
#' @aliases range,DuckDBGRanges-method
#' @aliases reduce,DuckDBGRanges-method
#' @aliases gaps,DuckDBGRanges-method
#' @aliases disjoin,DuckDBGRanges-method
#' @aliases coverage,DuckDBGRanges-method
#' @aliases union,DuckDBGRanges,DuckDBGRanges-method
#' @aliases union,DuckDBGRanges,GRanges-method
#' @aliases union,GRanges,DuckDBGRanges-method
#' @aliases intersect,DuckDBGRanges,DuckDBGRanges-method
#' @aliases intersect,DuckDBGRanges,GRanges-method
#' @aliases intersect,GRanges,DuckDBGRanges-method
#' @aliases setdiff,DuckDBGRanges,DuckDBGRanges-method
#' @aliases setdiff,DuckDBGRanges,GRanges-method
#' @aliases setdiff,GRanges,DuckDBGRanges-method
#' @aliases duplicated,DuckDBGRanges-method
#' @aliases unique,DuckDBGRanges-method
#' @aliases match,DuckDBGRanges,DuckDBGRanges-method
#' @aliases punion,DuckDBGRanges,DuckDBGRanges-method
#' @aliases punion,DuckDBGRanges,GRanges-method
#' @aliases punion,GRanges,DuckDBGRanges-method
#' @aliases pintersect,DuckDBGRanges,DuckDBGRanges-method
#' @aliases pintersect,DuckDBGRanges,GRanges-method
#' @aliases pintersect,GRanges,DuckDBGRanges-method
#' @aliases psetdiff,DuckDBGRanges,DuckDBGRanges-method
#' @aliases psetdiff,DuckDBGRanges,GRanges-method
#' @aliases psetdiff,GRanges,DuckDBGRanges-method
#' @aliases distance,DuckDBGRanges,DuckDBGRanges-method
#' @aliases distance,DuckDBGRanges,GRanges-method
#' @aliases distance,GRanges,DuckDBGRanges-method
#' @aliases sort,DuckDBGRanges-method
#' @aliases order,DuckDBGRanges-method
#' @aliases is.unsorted,DuckDBGRanges-method
#' @aliases rank,DuckDBGRanges-method
#' @aliases trim,DuckDBGRanges-method
#' @aliases restrict,DuckDBGRanges-method
#' @aliases precede,DuckDBGRanges,DuckDBGRanges-method
#' @aliases precede,DuckDBGRanges,missing-method
#' @aliases precede,DuckDBGRanges,GRanges-method
#' @aliases precede,GRanges,DuckDBGRanges-method
#' @aliases follow,DuckDBGRanges,DuckDBGRanges-method
#' @aliases follow,DuckDBGRanges,missing-method
#' @aliases follow,DuckDBGRanges,GRanges-method
#' @aliases follow,GRanges,DuckDBGRanges-method
#' @aliases nearest,DuckDBGRanges,DuckDBGRanges-method
#' @aliases nearest,DuckDBGRanges,missing-method
#' @aliases nearest,DuckDBGRanges,GRanges-method
#' @aliases nearest,GRanges,DuckDBGRanges-method
#' @aliases distanceToNearest,DuckDBGRanges,DuckDBGRanges-method
#' @aliases distanceToNearest,DuckDBGRanges,missing-method
#' @aliases distanceToNearest,DuckDBGRanges,GRanges-method
#' @aliases distanceToNearest,GRanges,DuckDBGRanges-method
#' @aliases tile,DuckDBGRanges-method
#' @aliases slidingWindows,DuckDBGRanges-method
#' @aliases pgap,DuckDBGRanges,DuckDBGRanges-method
#' @aliases pgap,DuckDBGRanges,GRanges-method
#' @aliases pgap,GRanges,DuckDBGRanges-method
#'
#' @include DuckDBGRanges-class.R
#'
#' @keywords utilities methods
#'
#' @name DuckDBGRanges-utils
NULL

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Helper functions
###

# A name for a temporary table that does not depend on the random number
# generator. A name drawn with sample.int() repeats after set.seed(), and a
# repeated name overwrites the table that an earlier lazy result still reads.
.tempTableName <- function(prefix) basename(tempfile(prefix))

# Create a temporary DuckDB table from a GRanges query
#' @importFrom dplyr copy_to tbl
#' @importFrom GenomicRanges seqnames
.granges_to_temp_table <-
function(query, con, table_name = .tempTableName("query_ranges_")) {
    query_df <- data.frame(
        query_idx = seq_along(query),
        seqnames = as.character(seqnames(query)),
        query_start = as.integer(start(query)),
        query_end = as.integer(end(query)),
        query_strand = as.character(strand(query)),
        stringsAsFactors = FALSE
    )
    copy_to(con, query_df, name = table_name, temporary = TRUE, overwrite = TRUE)
    tbl(con, table_name)
}

# Build overlap filter conditions (excluding seqnames which is handled by join)
.build_overlap_conditions <-
function(q_start, s_start, q_end, s_end, q_strand, s_strand, maxgap = -1L,
         minoverlap = 0L, ignore.strand = FALSE)
{
    conditions <- list()

    # as IRanges::findOverlaps() does for type "any"
    if (maxgap != -1L && minoverlap != 0L)
        stop("when 'type' is \"any\", at least one of 'maxgap' and ",
             "'minoverlap' must be set to its default value")

    # Overlap condition with maxgap adjustment
    # For maxgap = -1L (default), requires actual overlap
    # For maxgap >= 0, allows gaps up to maxgap bases
    gap_adj <- maxgap + 1L
    conditions$start_cond <- call("<=", call("-", q_start, gap_adj), s_end)
    conditions$end_cond <- call(">=", call("+", q_end, gap_adj), s_start)

    # Strand condition if not ignoring
    if (!ignore.strand) {
        # Overlap if: strand is * on either side, or strands match
        conditions$strand <- call("|",
            call("|",
                call("==", q_strand, "*"),
                call("==", s_strand, "*")),
            call("==", q_strand, s_strand))
    }

    # Minoverlap condition if needed
    if (minoverlap > 1L) {
        # overlap_width = min(q.end, s.end) - max(q.start, s.start) + 1
        overlap_width <- call("+",
            call("-",
                call("least", q_end, s_end),
                call("greatest", q_start, s_start)),
            1L)
        conditions$minoverlap <- call(">=", overlap_width, as.integer(minoverlap))
    }

    conditions
}

# Apply filter conditions to a dplyr connection
#' @importFrom dplyr filter
.apply_overlap_filters <- function(conn, conditions) {
    for (cond in conditions) {
        conn <- filter(conn, !!cond)
    }
    conn
}

# The join condition "the interval of the first side reaches the interval of the
# second": x_lo <= y_hi and x_hi >= y_lo, from the names of the four columns
.overlap_join_by <- function(x_lo, x_hi, y_lo, y_hi) {
    do.call(dplyr::join_by, list(call("<=", as.name(x_lo), as.name(y_hi)),
                                 call(">=", as.name(x_hi), as.name(y_lo))))
}

# The join of two lazy tables of ranges on overlap (type "any"). Each side has
# the columns 'seqnames', 'start', 'end' and 'strand' and one column of its own
# index ('qcol', 'scol'). Every sequence is given a block of 2^33 positions, and
# both inequalities of the overlap are written on the shifted positions, so
# that the join has no equality: DuckDB plans an IEJoin (sort and bit-array
# scan) and not a hash join on 'seqnames' that compares every range of a
# sequence with every range of the same sequence in the other table. Ranges of
# two sequences cannot overlap because the blocks are further apart than any
# coordinate plus 'maxgap' can reach. Returns a lazy table of (qcol, scol).
#' @importFrom dplyr inner_join mutate select filter
.overlap_pairs_conn <- function(query_conn, subject_conn, levels, qcol, scol,
                                maxgap = -1L, minoverlap = 0L, ignore.strand = FALSE)
{
    conditions <- .build_overlap_conditions(
        q_start = as.name("query_start"), s_start = as.name("subject_start"),
        q_end = as.name("query_end"), s_end = as.name("subject_end"),
        q_strand = as.name("query_strand"), s_strand = as.name("subject_strand"),
        maxgap = maxgap, minoverlap = minoverlap, ignore.strand = ignore.strand)
    if (length(levels) > 500L || maxgap > .Machine$integer.max - 1L) {
        result <- inner_join(query_conn, subject_conn, by = "seqnames")
        result <- .apply_overlap_filters(result, conditions)
        return(select(result, !!!lapply(c(qcol, scol), as.name)))
    }
    conditions$start_cond <- NULL
    conditions$end_cond <- NULL
    gap <- as.integer(maxgap) + 1L
    ranks <- data.frame(seqnames = levels, `__block__` = seq_along(levels) - 1L,
                        stringsAsFactors = FALSE, check.names = FALSE)
    ranks_tbl <- .small_table(query_conn, ranks, "ovlrank_")
    shifted <- function(conn, pre, bump) {
        conn <- inner_join(conn, ranks_tbl, by = "seqnames")
        lo <- sprintf('"__block__"::BIGINT * 8589934592 + %s_start - %d', pre, if (bump) gap else 0L)
        hi <- sprintf('"__block__"::BIGINT * 8589934592 + %s_end + %d', pre, if (bump) gap else 0L)
        conn <- mutate(conn, !!!setNames(list(dplyr::sql(lo), dplyr::sql(hi)), paste0(pre, c("_lo", "_hi"))))
        conn
    }
    q <- shifted(query_conn, "query", TRUE)
    s <- shifted(subject_conn, "subject", FALSE)
    q <- select(q, -all_of(c("seqnames", "__block__")))
    s <- select(s, -all_of(c("seqnames", "__block__")))
    result <- inner_join(q, s, by = .overlap_join_by("query_lo", "query_hi", "subject_lo", "subject_hi"))
    result <- .apply_overlap_filters(result, conditions)
    select(result, !!!lapply(c(qcol, scol), as.name))
}

# Build the (unmaterialized) overlap-hit join for two DuckDBGRanges.
#
# Split out of findOverlaps(DuckDBGRanges, DuckDBGRanges) so the query plan can
# be inspected with .explainQuery() without collecting it. The two sides are
# joined on seqnames (the equi-key) and the interval bounds applied as
# inequalities: this is an IEJoin / range-join, NOT an ASOF join (ASOF is
# nearest-match, which does not express interval overlap). Returns a lazy dplyr
# tbl of (query_idx, subject_idx).
#' @importFrom dplyr inner_join mutate select arrange
#' @importFrom dbplyr window_order
#' @importFrom DuckDBDataFrame tblconn
.overlap_join_tbl <-
function(query, subject, maxgap = -1L, minoverlap = 0L, ignore.strand = FALSE,
         sorted = TRUE)
{
    query_select <- setNames(
        lapply(c("query_idx", "seqnames", "start", "end", "strand"), as.name),
        c("query_idx", "seqnames", "query_start", "query_end", "query_strand"))
    db_conn <- dbconn(query@frame)
    # number the rows by each object's own keys, not by DuckDB's scan order
    query_conn <- .add_keycol_indices(tblconn(query@frame), query@frame,
                                      db_conn, "query_idx", "ovl_q")
    query_conn <- select(query_conn, !!!query_select)

    subject_select <- setNames(
        lapply(c("subject_idx", "seqnames", "start", "end", "strand"), as.name),
        c("subject_idx", "seqnames", "subject_start", "subject_end", "subject_strand"))
    subject_conn <- .add_keycol_indices(tblconn(subject@frame), subject@frame,
                                        db_conn, "subject_idx", "ovl_s")
    subject_conn <- select(subject_conn, !!!subject_select)

    conditions <- .build_overlap_conditions(
        q_start = as.name("query_start"),
        s_start = as.name("subject_start"),
        q_end = as.name("query_end"),
        s_end = as.name("subject_end"),
        q_strand = as.name("query_strand"),
        s_strand = as.name("subject_strand"),
        maxgap = maxgap, minoverlap = minoverlap,
        ignore.strand = ignore.strand)

    result_cols <- lapply(c("query_idx", "subject_idx"), as.name)
    result <- .overlap_pairs_conn(query_conn, subject_conn,
        union(seqlevels(query), seqlevels(subject)), "query_idx", "subject_idx",
        maxgap = maxgap, minoverlap = minoverlap, ignore.strand = ignore.strand)
    if (sorted) arrange(result, !!!result_cols) else result
}

# Return DuckDB's query plan for a lazy dplyr tbl as a single string.
#
# A developer diagnostic used to confirm pushdown — most importantly that an
# interval-overlap join lowers to an IEJoin / piecewise-merge range join rather
# than a NESTED_LOOP_JOIN over the full cross product (which OOMs on skewed
# inputs). Note the shape is a range join, NOT an ASOF join (nearest-match).
#' @importFrom dbplyr remote_con sql_render
#' @importFrom DBI dbGetQuery
.explainQuery <- function(lazy_tbl) {
    con <- remote_con(lazy_tbl)
    sql <- as.character(sql_render(lazy_tbl))
    plan <- dbGetQuery(con, paste("EXPLAIN", sql))
    paste(unlist(plan, use.names = FALSE), collapse = "\n")
}

# A small data frame as a table of a lazy query's connection: written into the
# query as a list of values up to 500 rows, which takes no statement of its own
# and leaves no table behind, and as a temporary table above that, as a list of
# thousands of values would make the SQL of every result long.
#' @importFrom dbplyr copy_inline remote_con
#' @importFrom dplyr copy_to
.small_table <- function(conn, df, prefix) {
    if (nrow(df) <= 500L) {
        copy_inline(remote_con(conn), df)
    } else {
        copy_to(remote_con(conn), df, name = .tempTableName(prefix),
                temporary = TRUE, overwrite = FALSE)
    }
}

# The ranges of a lazy query clipped to [1, L] for each sequence whose length L
# is known, as GenomicRanges clips the result of intersect() and setdiff(): the
# start is at least 1 whatever the length, the end is at most L where L is known,
# and a range that falls wholly outside is dropped. 'conn' has seqnames, start
# and end; the columns that it has are kept, and 'width' is not recomputed.
#' @importFrom dplyr filter left_join mutate select
.clip_conn <- function(conn, lengths) {
    known <- !is.na(lengths)
    if (any(known)) {
        bounds <- data.frame(seqnames = names(lengths)[known],
                             `__bound_end__` = as.integer(lengths[known]),
                             stringsAsFactors = FALSE, check.names = FALSE)
        conn <- left_join(conn, .small_table(conn, bounds, "bounds_"), by = "seqnames")
        end <- call("least", as.name("end"),
                    call("coalesce", as.name("__bound_end__"), as.name("end")))
    } else {
        end <- as.name("end")
    }
    conn <- mutate(conn, !!!list(start = call("greatest", as.name("start"), 1L), end = end))
    filter(conn, !!!list(call("<=", as.name("start"), as.name("end"))))
}

# Integer ranks for ordering. A GRanges is ordered by the rank of the seqname in
# the seqlevels (not by the seqname as text) and by strand in the order +, -, *
# (not by the strand as text, where * comes first). The seqlevel ranks come from
# a small table joined on seqname, which costs the same however many seqlevels
# there are; a seqname that is not a seqlevel has no rank and sorts last. Up to
# 500 seqlevels the table is written into the query as a list of values, which
# takes no statement of its own and leaves no table behind; a genome with more
# (a draft assembly with thousands of contigs) gets a temporary table, as the
# list would make the SQL of every result long.
#' @importFrom dbplyr copy_inline remote_con
#' @importFrom dplyr copy_to left_join mutate sql
#' @importFrom Seqinfo seqlevels
.add_order_ranks <- function(conn, seqinfo) {
    lv <- seqlevels(seqinfo)
    ranks <- data.frame(seqnames = lv, `__seq_rank__` = seq_along(lv),
                        stringsAsFactors = FALSE, check.names = FALSE)
    ranks <- .small_table(conn, ranks, "seqrank_")
    conn <- left_join(conn, ranks, by = "seqnames")
    mutate(conn, `__strand_rank__` = sql(
        "CASE strand WHEN '+' THEN 1 WHEN '-' THEN 2 WHEN '*' THEN 3 ELSE 4 END"))
}

# The sort keys of order(): seqlevel, strand, start, end, and last the original
# position, so that ranges that tie keep their order, as they do for a GRanges
# (also for decreasing = TRUE, where only the first four keys are reversed).
.order_keys <- function(decreasing, ignore.strand, pos) {
    keys <- lapply(c("__seq_rank__", if (!ignore.strand) "__strand_rank__", "start", "end"),
                   as.name)
    if (decreasing)
        keys <- lapply(keys, function(k) call("desc", k))
    c(keys, list(as.name(pos)))
}

# Build a DuckDBGRanges from a dplyr connection with standard GRanges columns
# 
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dplyr filter select
.drop_empty_ranges <- function(x) {
    if (length(x) == 0L) {
        return(x)
    }
    .build_DuckDBGRanges(.drop_empty_conn(tblconn(x@frame)), seqinfo(x))
}

# The lazy query of ranges without the ranges of no width. A step of an
# operation that has more steps after it uses this and not .drop_empty_ranges(),
# which builds an object, and a build counts the rows of everything below it.
#' @importFrom dplyr filter select
.drop_empty_conn <- function(conn) {
    conn <- select(conn, !!!lapply(c("seqnames", "start", "end", "width", "strand"), as.name))
    filter(conn, !!!list(call(">", as.name("width"), 0L)))
}

# This helper consolidates the common pattern of creating a new DuckDBGRanges
# from a dplyr connection that already has seqnames, start, end, width, strand.
# It adds the row_number keycol with proper window ordering and creates all
# necessary S4 objects.
#
# @param conn A dplyr connection with columns: seqnames, start, end, width, strand
# @param seqinfo The Seqinfo object to use for the new DuckDBGRanges
# @param order_by Optional list of column symbols for window_order before row_number.
#   Defaults to list(seqnames, strand, start). Pass NULL to skip ordering.
# @return A new DuckDBGRanges object
#' @importClassesFrom DuckDBDataFrame DuckDBDataFrame
#' @importFrom DuckDBDataFrame set_row_number
#' @importFrom dbplyr window_order
#' @importFrom dplyr mutate
#' @importFrom S4Vectors new2
.build_DuckDBGRanges <- function(conn, seqinfo, order_by = NULL) {
    # Set default ordering if not specified
    if (is.null(order_by)) {
        conn <- .add_order_ranks(conn, seqinfo)
        conn <- window_order(conn, !!!lapply(
            c("__seq_rank__", "__strand_rank__", "start", "end"), as.name))
    } else if (length(order_by) > 0) {
        conn <- window_order(conn, !!!order_by)
    }
    # If order_by is explicitly empty list(), skip ordering
    
    # Add row_number as keycol
    rownum_mutate <- list(row_number = call("row_number"))
    conn <- mutate(conn, !!!rownum_mutate)
    
    # Standard datacols for GRanges
    datacols <- expression(
        seqnames = seqnames,
        start = start,
        end = end,
        width = width,
        strand = strand
    )
    
    keycols <- list(row_number = set_row_number(conn))
    
    new_frame <- new2("DuckDBDataFrame",
                      conn = conn,
                      datacols = datacols,
                      keycols = keycols,
                      dimtbls = new.env(parent = emptyenv()),
                      check = FALSE)
    
    new2("DuckDBGRanges",
         frame = new_frame,
         seqinfo = seqinfo,
         elementMetadata = new("DFrame", nrows = nrow(new_frame)),
         check = FALSE)
}

# Recycle a start/end/shift/width-style per-seqlevel argument, matching a
# named vector up to seqlevels order or recycling an unnamed one. Shared by
# gaps() and coverage().
.recycle_per_seqlevel <- function(val, seqlevels) {
    if (!is.null(names(val)))
        val <- val[seqlevels]
    val <- rep_len(val, length(seqlevels))
    names(val) <- seqlevels
    val
}

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### findOverlaps methods
###

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom IRanges findOverlaps
#' @importFrom S4Vectors Hits selectHits
#' @importFrom dplyr arrange collect filter inner_join mutate row_number select
setMethod("findOverlaps", c("GRanges", "DuckDBGRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         select = c("all", "first", "last", "arbitrary"),
         ignore.strand = FALSE)
{
    type <- match.arg(type)
    select <- match.arg(select)

    if (type != "any") {
        stop("only type='any' is currently supported for DuckDBGRanges")
    }

    nq <- length(query)
    ns <- length(subject)

    if (nq == 0L || ns == 0L) {
        return(selectHits(Hits(nLnode = nq, nRnode = ns), select = select))
    }

    # Create temp table for query
    con <- dbconn(subject)
    query_tbl <- .granges_to_temp_table(query, con)

    # Get subject connection with row indices
    subject_select <- setNames(
        lapply(c("subject_idx", "seqnames", "start", "end", "strand"), as.name),
        c("subject_idx", "seqnames", "subject_start", "subject_end", "subject_strand"))
    # number the rows by the subject's own keys, not by DuckDB's scan order
    subject_conn <- .add_keycol_indices(tblconn(subject@frame), subject@frame,
                                        con, "subject_idx", "ovl_s")
    subject_conn <- select(subject_conn, !!!subject_select)

    result_cols <- lapply(c("query_idx", "subject_idx"), as.name)
    result <- .overlap_pairs_conn(query_tbl, subject_conn,
        union(seqlevels(query), seqlevels(subject)), "query_idx", "subject_idx",
        maxgap = maxgap, minoverlap = minoverlap, ignore.strand = ignore.strand)
    result <- arrange(result, !!!result_cols)
    hits_df <- collect(result)

    # Build Hits object
    hits <- Hits(
        from = hits_df$query_idx,
        to = hits_df$subject_idx,
        nLnode = nq,
        nRnode = ns,
        sort.by.query = TRUE
    )

    if (select == "all") {
        hits
    } else {
        selectHits(hits, select = select)
    }
})

#' @export
#' @importFrom dplyr inner_join
#' @importFrom DuckDBDataFrame tblconn
setMethod("findOverlaps", c("DuckDBGRanges", "DuckDBGRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         select = c("all", "first", "last", "arbitrary"),
         ignore.strand = FALSE)
{
    type <- match.arg(type)
    select <- match.arg(select)

    if (type != "any") {
        stop("only type='any' is currently supported for DuckDBGRanges")
    }

    nq <- length(query)
    ns <- length(subject)

    if (nq == 0L || ns == 0L) {
        return(selectHits(Hits(nLnode = nq, nRnode = ns), select = select))
    }

    # Build the overlap-hit range-join (seqnames equi-key + interval inequalities)
    # as a lazy tbl, then materialize. Shared with the .explainQuery plan guard.
    result <- .overlap_join_tbl(query, subject, maxgap = maxgap,
        minoverlap = minoverlap, ignore.strand = ignore.strand)
    hits_df <- collect(result)

    # Build Hits object
    hits <- Hits(
        from = hits_df$query_idx,
        to = hits_df$subject_idx,
        nLnode = nq,
        nRnode = ns,
        sort.by.query = TRUE
    )

    if (select == "all") {
        hits
    } else {
        selectHits(hits, select = select)
    }
})

#' @export
setMethod("findOverlaps", c("DuckDBGRanges", "GRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         select = c("all", "first", "last", "arbitrary"),
         ignore.strand = FALSE)
{
    type <- match.arg(type)
    select <- match.arg(select)

    # Swap query and subject, then transpose the Hits
    hits <- findOverlaps(subject, query, maxgap = maxgap,
        minoverlap = minoverlap, type = type, select = "all",
        ignore.strand = ignore.strand)

    hits <- t(hits)

    if (select == "all") {
        hits
    } else {
        selectHits(hits, select = select)
    }
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### countOverlaps methods
###

#' @export
#' @importFrom IRanges countOverlaps
#' @importFrom dplyr collect filter group_by inner_join mutate n row_number select summarize
#' @importFrom DuckDBDataFrame tblconn
setMethod("countOverlaps", c("GRanges", "DuckDBGRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         ignore.strand = FALSE)
{
    type <- match.arg(type)

    if (type != "any") {
        stop("only type='any' is currently supported for DuckDBGRanges")
    }

    nq <- length(query)
    if (nq == 0L) {
        return(integer(0L))
    }
    if (length(subject) == 0L) {
        return(rep(0L, nq))
    }

    # Create temp table for query
    con <- dbconn(subject)
    query_tbl <- .granges_to_temp_table(query, con)

    # Get subject connection
    subject_select <- setNames(
        lapply(c("seqnames", "start", "end", "strand"), as.name),
        c("seqnames", "subject_start", "subject_end", "subject_strand"))
    subject_conn <- tblconn(subject@frame)
    subject_conn <- select(subject_conn, !!!subject_select)

    groups <- list(query_idx = as.name("query_idx"))
    result <- .overlap_pairs_conn(query_tbl, subject_conn,
        union(seqlevels(query), seqlevels(subject)), "query_idx", NULL,
        maxgap = maxgap, minoverlap = minoverlap, ignore.strand = ignore.strand)
    result <- group_by(result, !!!groups)
    result <- summarize(result, count = n(), .groups = "drop")
    counts <- collect(result)

    # Build result vector with zeros for non-overlapping queries
    ans <- rep(0L, nq)
    ans[counts$query_idx] <- as.integer(counts$count)
    ans
})

#' @export
#' @importFrom S4Vectors countQueryHits
setMethod("countOverlaps", c("DuckDBGRanges", "DuckDBGRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         ignore.strand = FALSE)
{
    type <- match.arg(type)
    if (type != "any") {
        stop("only type='any' is currently supported for DuckDBGRanges")
    }
    nq <- length(query)
    if (nq == 0L)
        return(integer(0L))
    if (length(subject) == 0L)
        return(rep(0L, nq))
    # count the hits of each query in DuckDB: only one row per query comes back
    result <- .overlap_join_tbl(query, subject, maxgap = maxgap,
        minoverlap = minoverlap, ignore.strand = ignore.strand, sorted = FALSE)
    result <- group_by(result, !!as.name("query_idx"))
    result <- summarize(result, count = n(), .groups = "drop")
    counts <- collect(result)
    ans <- rep(0L, nq)
    ans[as.integer(counts$query_idx)] <- as.integer(counts$count)
    ans
})

#' @export
setMethod("countOverlaps", c("DuckDBGRanges", "GRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         ignore.strand = FALSE)
{
    hits <- findOverlaps(query, subject,
        maxgap = maxgap, minoverlap = minoverlap,
        type = type, select = "all",
        ignore.strand = ignore.strand)
    countQueryHits(hits)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### overlapsAny methods
###

#' @export
#' @importFrom IRanges overlapsAny
setMethod("overlapsAny", c("GRanges", "DuckDBGRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         ...)
{
    type <- match.arg(type)

    hits <- findOverlaps(query, subject,
        maxgap = maxgap, minoverlap = minoverlap,
        type = type, select = "first", ...)

    !is.na(hits)
})

# Helper to get logical vector of overlapping DuckDBGRanges elements
#' @importFrom bit64 as.integer64 is.integer64
#' @importFrom dplyr collect copy_to distinct inner_join pull select tbl
#' @importFrom DuckDBDataFrame has_row_number tblconn
.overlapsAny_DuckDBGRanges <-
function(query, subject, maxgap, minoverlap, type, ignore.strand = FALSE)
{
    type <- match.arg(type, c("any", "start", "end", "within", "equal"))

    if (type != "any") {
        stop("only type='any' is currently supported for DuckDBGRanges")
    }

    nq <- length(query)
    if (nq == 0L) {
        return(logical(0L))
    }

    if (length(subject) == 0L) {
        return(rep(FALSE, nq))
    }

    # Get keycol info from query
    frame <- query@frame
    keycol_name <- names(frame@keycols)
    has_row_num <- has_row_number(frame)

    # Get query connection with keycol and range columns
    query_select <- setNames(
        lapply(c(keycol_name, "seqnames", "start", "end", "strand"), as.name),
        c("query_keycol", "seqnames", "query_start", "query_end", "query_strand"))
    query_conn <- tblconn(frame)
    query_conn <- select(query_conn, !!!query_select)

    # Prepare subject connection/table
    if (is(subject, "DuckDBGRanges")) {
        subject_select <- setNames(
            lapply(c("seqnames", "start", "end", "strand"), as.name),
            c("seqnames", "subject_start", "subject_end", "subject_strand"))
        subject_conn <- tblconn(subject@frame)
        subject_conn <- select(subject_conn, !!!subject_select)
    } else {
        # GRanges: create temp table
        con <- dbconn(query)
        subject_df <- data.frame(
            seqnames = as.character(seqnames(subject)),
            subject_start = as.integer(start(subject)),
            subject_end = as.integer(end(subject)),
            subject_strand = as.character(strand(subject)),
            stringsAsFactors = FALSE
        )
        subject_name <- .tempTableName("subject_temp_")
        copy_to(con, subject_df, name = subject_name, temporary = TRUE, overwrite = TRUE)
        subject_conn <- tbl(con, subject_name)
    }

    query_keycol <- as.name("query_keycol")
    result <- .overlap_pairs_conn(query_conn, subject_conn,
        union(seqlevels(query), seqlevels(subject)), "query_keycol", NULL,
        maxgap = maxgap, minoverlap = minoverlap, ignore.strand = ignore.strand)
    result <- distinct(result, !!query_keycol)
    overlap_keys <- pull(collect(result), !!query_keycol)

    # Build logical result vector
    if (has_row_num) {
        # row_number mode: overlap_keys are row numbers (integer64)
        # Convert to integer if safe, otherwise keep as integer64
        if (is.integer64(overlap_keys)) {
            if (all(overlap_keys <= as.integer64(.Machine$integer.max))) {
                overlap_keys <- as.integer(overlap_keys)
            }
        }
        ans <- rep(FALSE, nq)
        ans[overlap_keys] <- TRUE
    } else {
        # Named keycols mode: overlap_keys are the actual key values
        all_keys <- frame@keycols[[1L]]
        ans <- all_keys %in% overlap_keys
    }

    ans
}

#' @export
setMethod("overlapsAny", c("DuckDBGRanges", "DuckDBGRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         ...)
{
    .overlapsAny_DuckDBGRanges(query, subject, maxgap, minoverlap, type, ...)
})

#' @export
setMethod("overlapsAny", c("DuckDBGRanges", "GRanges"),
function(query, subject, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         ...)
{
    .overlapsAny_DuckDBGRanges(query, subject, maxgap, minoverlap, type, ...)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### subsetByOverlaps methods for DuckDBGRanges
###
### Note: These are needed because the default subsetByOverlaps uses x[logical]
### which doesn't work with row_number keycols. We use integer indexing instead.
###

#' @export
#' @importFrom IRanges subsetByOverlaps
#' @importFrom S4Vectors extractROWS
setMethod("subsetByOverlaps", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, ranges, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         invert = FALSE, ...)
{
    ov_any <- overlapsAny(x, ranges, maxgap = maxgap, minoverlap = minoverlap,
                          type = match.arg(type), ...)
    if (invert)
        ov_any <- !ov_any
    extractROWS(x, which(ov_any))
})

#' @export
setMethod("subsetByOverlaps", c("DuckDBGRanges", "GRanges"),
function(x, ranges, maxgap = -1L, minoverlap = 0L,
         type = c("any", "start", "end", "within", "equal"),
         invert = FALSE, ...)
{
    ov_any <- overlapsAny(x, ranges, maxgap = maxgap, minoverlap = minoverlap,
                          type = match.arg(type), ...)
    if (invert)
        ov_any <- !ov_any
    extractROWS(x, which(ov_any))
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Intra-range methods
###
### These methods modify the datacols expressions in the underlying
### DuckDBDataFrame to transform ranges via SQL operations.
###

# Helper to modify datacols and create a new DuckDBGRanges
#' @importClassesFrom DuckDBDataFrame DuckDBDataFrame
.modify_DuckDBGRanges_datacols <- function(x, new_start = NULL, new_end = NULL,
                                            new_width = NULL)
{
    frame <- x@frame
    datacols <- frame@datacols

    # Update provided columns - only those explicitly provided
    if (!is.null(new_start))
        datacols[["start"]] <- new_start
    if (!is.null(new_end))
        datacols[["end"]] <- new_end
    if (!is.null(new_width))
        datacols[["width"]] <- new_width

    # Ensure consistency - only recompute if exactly one dimension is missing
    # after the explicit updates
    n_set <- sum(!is.null(new_start), !is.null(new_end), !is.null(new_width))

    if (n_set == 1L) {
        # Only one dimension changed - compute the other two from the original
        # This shouldn't happen in normal usage, but handle it
        if (!is.null(new_start)) {
            # Recompute width from new start and original end
            datacols[["width"]] <- call("-", call("+", 1L, datacols[["end"]]), datacols[["start"]])
        } else if (!is.null(new_end)) {
            # Recompute width from original start and new end
            datacols[["width"]] <- call("-", call("+", 1L, datacols[["end"]]), datacols[["start"]])
        } else {
            # new_width set - recompute end from original start
            datacols[["end"]] <- call("-", call("+", datacols[["start"]], datacols[["width"]]), 1L)
        }
    }
    # If 2 or 3 are set, the caller has already ensured consistency

    new_frame <- replaceSlots(frame, datacols = datacols, check = FALSE)

    mcols <- x@elementMetadata
    if (!is.null(mcols) && is(mcols, "DuckDBDataFrame") && ncol(mcols) > 0L) {
        mcols <- replaceSlots(new_frame, datacols = mcols@datacols, check = FALSE)
    } else {
        mcols <- NULL
    }

    replaceSlots(x, frame = new_frame, elementMetadata = mcols, check = FALSE)
}

# The intra-range methods take one value per call. A GRanges also accepts one
# value per range, but a vector cannot be written into the SQL of a lazy object,
# so it is refused up front, where the mistake is. (Taking it silently is worse:
# shift(x, 1:4) used to apply only the first value, and the other methods
# failed later, when the result was first used.)
.scalar_arg <- function(value, name, type = c("number", "flag", "string"),
                        na.ok = FALSE, min = NULL, choices = NULL) {
    type <- match.arg(type)
    if (length(value) != 1L || !is.atomic(value)) {
        stop("'", name, "' must be a single value: a DuckDBGRanges does not ",
             "take one value per range. Use a single value, or work in memory ",
             "with as(x, \"GRanges\")", call. = FALSE)
    }
    if (is.na(value)) {
        if (!na.ok)
            stop("'", name, "' must not be NA", call. = FALSE)
        return(value)
    }
    ok <- switch(type, number = is.numeric(value), flag = is.logical(value),
                 string = is.character(value))
    if (!ok) {
        stop("'", name, "' must be a single ",
             switch(type, number = "number", flag = "TRUE or FALSE", string = "string"),
             call. = FALSE)
    }
    if (!is.null(min) && value < min)
        stop("'", name, "' must be >= ", min, call. = FALSE)
    if (!is.null(choices) && !(value %in% choices)) {
        stop("'", name, "' must be one of ",
             paste0("\"", choices, "\"", collapse = ", "), call. = FALSE)
    }
    value
}

#' @export
#' @importFrom IRanges shift
setMethod("shift", "DuckDBGRanges",
function(x, shift = 0L, use.names = TRUE)
{
    shift <- .scalar_arg(shift, "shift", "number")
    if (length(x) == 0L)
        return(x)

    frame <- x@frame
    datacols <- frame@datacols

    # new_start = old_start + shift
    # new_end = old_end + shift
    # width stays the same
    new_start <- call("+", datacols[["start"]], as.integer(shift))
    new_end <- call("+", datacols[["end"]], as.integer(shift))

    .modify_DuckDBGRanges_datacols(x, new_start = new_start, new_end = new_end)
})

# Resolve narrow()'s (start, end, width) request into new start/end expressions
# in terms of the supplied start/end operands. Base IRanges (solveUserSEW)
# treats a NEGATIVE start or end as a position counting back from the range end
# (-1 is the last base); a positive one counts from the start. A supplied width
# fixes whichever side was left NA. Either element of the result may be NULL,
# meaning "unchanged".
#
# It is called twice per narrow(): once with the frame's datacol expressions to
# build the new columns, and once with the plain coordinate names to build the
# validation predicate against the lazy table, where those datacols are exposed
# under their own names.
.narrow_resolve <- function(start_op, end_op, s, e, w) {
    ns <- NULL
    ne <- NULL
    if (!is.na(s))
        ns <- if (s < 0L) call("+", end_op, s + 1L) else
            call("+", start_op, s - 1L)
    if (!is.na(e))
        ne <- if (e < 0L) call("+", end_op, e + 1L) else
            call("-", call("+", start_op, e), 1L)
    if (!is.na(w)) {
        if (!is.na(s)) {
            ne <- call("+", ns, w - 1L)
        } else if (!is.na(e)) {
            ns <- call("-", ne, w - 1L)
        }
    }
    list(start = ns, end = ne)
}

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom IRanges narrow
#' @importFrom dplyr mutate pull summarize
setMethod("narrow", "DuckDBGRanges",
function(x, start = NA, end = NA, width = NA, use.names = TRUE)
{
    start <- .scalar_arg(start, "start", "number", na.ok = TRUE)
    end <- .scalar_arg(end, "end", "number", na.ok = TRUE)
    width <- .scalar_arg(width, "width", "number", na.ok = TRUE)
    if (length(x) == 0L)
        return(x)

    frame <- x@frame
    datacols <- frame@datacols
    old_start <- datacols[["start"]]
    old_end <- datacols[["end"]]
    old_width <- datacols[["width"]]

    # narrow adjusts positions relative to each range. Base IRanges
    # (solveUserSEW) treats a NEGATIVE start OR end as a position counting back
    # from the range end (-1 is the last base); a positive one counts from the
    # start.
    s <- if (is.na(start)) NA_integer_ else as.integer(start)
    e <- if (is.na(end)) NA_integer_ else as.integer(end)
    w <- if (is.na(width)) NA_integer_ else as.integer(width)

    if (is.na(s) && is.na(e) && is.na(w))
        return(x)

    # A supplied width fixes whichever side was left NA, so exactly one of
    # start/end must be NA for the request to be solvable. Base refuses both
    # "width only" (nothing to anchor to) and "start, end and width together"
    # (over-determined) with this message.
    if (!is.na(w) && (is.na(s) == is.na(e)))
        stop("either the supplied start or the supplied end (but not both) ",
             "must be NA when the supplied width is not NA")

    # New start/end as `column +/- scalar` (NULL = unchanged).
    resolved <- .narrow_resolve(old_start, old_end, s, e, w)
    new_start <- resolved[["start"]]
    new_end <- resolved[["end"]]

    # narrow() may only ever shrink a range: base's solveUserSEW runs with
    # allow.nonnarrowing = FALSE, and also refuses a request that would invert
    # the range. Both depend on each row's own coordinates, so they cost one
    # aggregate query; without it a request that overshoots silently returned a
    # range extending past the original instead of erroring.
    chk <- .narrow_resolve(as.name("start"), as.name("end"), s, e, w)
    ns_chk <- chk[["start"]] %||% as.name("start")
    ne_chk <- chk[["end"]] %||% as.name("end")
    bad_expr <- call("|",
        call("(", call("|",
            call("<", ns_chk, as.name("start")),
            call(">", ne_chk, as.name("end")))),
        call("(", call("<", ne_chk, call("-", ns_chk, 1L))))
    conn <- mutate(tblconn(frame), `__narrow_bad__` = !!bad_expr)
    n_bad <- pull(summarize(conn, !!!setNames(list(
        call("sum", call("as.integer", as.name("__narrow_bad__")), na.rm = TRUE)),
        "n_bad")))
    if (isTRUE(n_bad > 0L))
        stop("the supplied 'start'/'end'/'width' would widen or invert ",
             "at least one range; narrow() can only make ranges smaller")

    # width column. `old_width` is itself the expression `end - start + 1`, so it
    # may only be ADDED to (never subtracted, and never subtract any compound).
    # Each case below is a scalar, `old_width + scalar`, or `(old_start -
    # old_end) + scalar` — where old_start/old_end are plain coordinate columns,
    # matching the subtractions the rest of this method already uses.
    if (!is.na(w)) {
        new_width <- w
    } else if (!is.na(s) && !is.na(e)) {
        if (s >= 0L && e >= 0L) {
            new_width <- e - s + 1L
        } else if (s >= 0L && e < 0L) {
            new_width <- call("+", old_width, e - s + 2L)
        } else if (s < 0L && e >= 0L) {
            # width = new_end - new_start + 1
            #       = (old_start + e - 1) - (old_end + s + 1) + 1
            #       = (old_start - old_end) + (e - s - 1)
            new_width <- call("+", call("-", old_start, old_end), e - s - 1L)
        } else {
            new_width <- e - s + 1L
        }
    } else if (!is.na(s)) {
        new_width <- if (s < 0L) -s else call("-", old_width, s - 1L)
    } else {  # end only
        new_width <- if (e < 0L) call("+", old_width, e + 1L) else e
    }

    .modify_DuckDBGRanges_datacols(x, new_start = new_start, new_end = new_end,
                                    new_width = new_width)
})

#' @export
#' @importFrom IRanges resize
setMethod("resize", "DuckDBGRanges",
function(x, width, fix = "start", use.names = TRUE, ignore.strand = FALSE)
{
    width <- .scalar_arg(width, "width", "number", min = 0)
    fix <- .scalar_arg(fix, "fix", "string", choices = c("start", "end", "center"))
    ignore.strand <- .scalar_arg(ignore.strand, "ignore.strand", "flag")
    if (length(x) == 0L)
        return(x)

    width <- as.integer(width)
    frame <- x@frame
    datacols <- frame@datacols
    old_start <- datacols[["start"]]
    old_end <- datacols[["end"]]
    strand_col <- datacols[["strand"]]

    # For strand-aware resize, we need SQL CASE WHEN
    # fix="start" anchors at start for + strand, end for - strand
    # fix="end" anchors at end for + strand, start for - strand
    # fix="center" anchors at center

    if (fix == "start") {
        if (ignore.strand) {
            new_start <- old_start
            new_end <- call("-", call("+", old_start, width), 1L)
        } else {
            # CASE WHEN strand = '-' THEN end - width + 1 ELSE start END
            new_start <- call("if_else",
                call("==", strand_col, "-"),
                call("+", call("-", old_end, width), 1L),
                old_start)
            # CASE WHEN strand = '-' THEN end ELSE start + width - 1 END
            new_end <- call("if_else",
                call("==", strand_col, "-"),
                old_end,
                call("-", call("+", old_start, width), 1L))
        }
    } else if (fix == "end") {
        if (ignore.strand) {
            new_end <- old_end
            new_start <- call("+", call("-", old_end, width), 1L)
        } else {
            # Opposite of start
            new_start <- call("if_else",
                call("==", strand_col, "-"),
                old_start,
                call("+", call("-", old_end, width), 1L))
            new_end <- call("if_else",
                call("==", strand_col, "-"),
                call("-", call("+", old_start, width), 1L),
                old_end)
        }
    } else if (fix == "center") {
        # new_start = start + (width(x) - width) %/% 2
        # new_end   = new_start + width - 1
        old_width <- call("+", call("-", old_end, old_start), 1L)
        delta <- call("as.integer", call("%/%", call("-", old_width, width), 2L))
        new_start <- call("+", old_start, delta)
        new_end <- call("-", call("+", new_start, width), 1L)
    } else {
        stop("'fix' must be 'start', 'end', or 'center'")
    }

    .modify_DuckDBGRanges_datacols(x, new_start = new_start, new_end = new_end,
                                    new_width = width)
})

#' @export
#' @importFrom IRanges flank
setMethod("flank", "DuckDBGRanges",
function(x, width, start = TRUE, both = FALSE, use.names = TRUE,
         ignore.strand = FALSE)
{
    width <- .scalar_arg(width, "width", "number")
    start <- .scalar_arg(start, "start", "flag")
    both <- .scalar_arg(both, "both", "flag")
    ignore.strand <- .scalar_arg(ignore.strand, "ignore.strand", "flag")
    if (length(x) == 0L)
        return(x)

    width <- as.integer(width)
    frame <- x@frame
    datacols <- frame@datacols
    old_start <- datacols[["start"]]
    old_end <- datacols[["end"]]
    strand_col <- datacols[["strand"]]

    if (both) {
        # Flanking region on both sides of specified end
        # For both=TRUE, center at the specified position and extend width on each side
        # Total width is 2*width
        if (start) {
            if (ignore.strand) {
                # Center at old_start, extend width on each side
                new_start <- call("-", old_start, width)
                new_end <- call("-", call("+", old_start, width), 1L)
            } else {
                # + strand: center at old_start; - strand: center at old_end + 1
                # For - strand: start = (end+1) - width, end = (end+1) + width - 1
                new_start <- call("if_else",
                    call("==", strand_col, "-"),
                    call("+", call("-", old_end, width), 1L),
                    call("-", old_start, width))
                new_end <- call("if_else",
                    call("==", strand_col, "-"),
                    call("+", old_end, width),
                    call("-", call("+", old_start, width), 1L))
            }
        } else {
            if (ignore.strand) {
                # Center at old_end + 1, extend width on each side
                new_start <- call("+", call("-", old_end, width), 1L)
                new_end <- call("+", old_end, width)
            } else {
                # + strand: center at old_end + 1; - strand: center at old_start
                new_start <- call("if_else",
                    call("==", strand_col, "-"),
                    call("-", old_start, width),
                    call("+", call("-", old_end, width), 1L))
                new_end <- call("if_else",
                    call("==", strand_col, "-"),
                    call("-", call("+", old_start, width), 1L),
                    call("+", old_end, width))
            }
        }
        new_width <- call("*", width, 2L)
    } else {
        if (start) {
            if (ignore.strand) {
                new_start <- call("-", old_start, width)
                new_end <- call("-", old_start, 1L)
            } else {
                # + strand: region before start; - strand: region after end
                new_start <- call("if_else",
                    call("==", strand_col, "-"),
                    call("+", old_end, 1L),
                    call("-", old_start, width))
                new_end <- call("if_else",
                    call("==", strand_col, "-"),
                    call("+", old_end, width),
                    call("-", old_start, 1L))
            }
        } else {
            if (ignore.strand) {
                new_start <- call("+", old_end, 1L)
                new_end <- call("+", old_end, width)
            } else {
                # + strand: region after end; - strand: region before start
                new_start <- call("if_else",
                    call("==", strand_col, "-"),
                    call("-", old_start, width),
                    call("+", old_end, 1L))
                new_end <- call("if_else",
                    call("==", strand_col, "-"),
                    call("-", old_start, 1L),
                    call("+", old_end, width))
            }
        }
        new_width <- width
    }

    .modify_DuckDBGRanges_datacols(x, new_start = new_start, new_end = new_end,
                                    new_width = new_width)
})

#' @export
#' @importFrom IRanges promoters
setMethod("promoters", "DuckDBGRanges",
function(x, upstream = 2000, downstream = 200, use.names = TRUE)
{
    upstream <- .scalar_arg(upstream, "upstream", "number", min = 0)
    downstream <- .scalar_arg(downstream, "downstream", "number", min = 0)
    if (length(x) == 0L)
        return(x)

    upstream <- as.integer(upstream)
    downstream <- as.integer(downstream)
    frame <- x@frame
    datacols <- frame@datacols
    old_start <- datacols[["start"]]
    old_end <- datacols[["end"]]
    strand_col <- datacols[["strand"]]

    # Promoter: upstream of TSS (transcription start site)
    # + strand: TSS = start; promoter = [start - upstream, start + downstream - 1]
    # - strand: TSS = end; promoter = [end - downstream + 1, end + upstream]
    new_start <- call("if_else",
        call("==", strand_col, "-"),
        call("+", call("-", old_end, downstream), 1L),
        call("-", old_start, upstream))
    new_end <- call("if_else",
        call("==", strand_col, "-"),
        call("+", old_end, upstream),
        call("-", call("+", old_start, downstream), 1L))

    new_width <- upstream + downstream

    .modify_DuckDBGRanges_datacols(x, new_start = new_start, new_end = new_end,
                                    new_width = new_width)
})

#' @export
#' @importFrom GenomicRanges terminators
setMethod("terminators", "DuckDBGRanges",
function(x, upstream = 2000, downstream = 200, use.names = TRUE)
{
    upstream <- .scalar_arg(upstream, "upstream", "number", min = 0)
    downstream <- .scalar_arg(downstream, "downstream", "number", min = 0)
    if (length(x) == 0L)
        return(x)

    upstream <- as.integer(upstream)
    downstream <- as.integer(downstream)
    frame <- x@frame
    datacols <- frame@datacols
    old_start <- datacols[["start"]]
    old_end <- datacols[["end"]]
    strand_col <- datacols[["strand"]]

    # Terminator: upstream of TES (transcription end site)
    # + strand: TES = end; terminator = [end - upstream, end + downstream - 1]
    # - strand: TES = start; terminator = [start - downstream + 1, start + upstream]
    new_start <- call("if_else",
        call("==", strand_col, "-"),
        call("+", call("-", old_start, downstream), 1L),
        call("-", old_end, upstream))
    new_end <- call("if_else",
        call("==", strand_col, "-"),
        call("+", old_start, upstream),
        call("-", call("+", old_end, downstream), 1L))

    new_width <- upstream + downstream

    .modify_DuckDBGRanges_datacols(x, new_start = new_start, new_end = new_end,
                                    new_width = new_width)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Inter-range methods
###

#' @export
#' @importClassesFrom DuckDBDataFrame DuckDBDataFrame
#' @importFrom DuckDBDataFrame set_row_number tblconn
#' @importFrom dplyr distinct group_by mutate row_number summarize
#' @importFrom Seqinfo seqinfo
#' @importFrom S4Vectors new2
setMethod("range", "DuckDBGRanges",
function(x, ..., with.revmap = FALSE, ignore.strand = FALSE, na.rm = FALSE)
{
    if (!identical(na.rm, FALSE))
        warning("'na.rm' argument is ignored")

    if (with.revmap)
        warning("'with.revmap' is not supported for DuckDBGRanges, ignoring")

    args <- list(x, ...)
    if (length(args) > 1L) {
        stop("multiple arguments not yet supported for DuckDBGRanges range()")
    }

    if (length(x) == 0L)
        return(x)

    # Create a new DuckDBGRanges with aggregated ranges via SQL
    # We need to create a new connection with GROUP BY + MIN/MAX
    frame <- x@frame
    conn <- tblconn(frame)

    if (ignore.strand) {
        # Group by seqnames only, set strand to "*"
        groups <- list(seqnames = as.name("seqnames"))
        aggr <- list(
            start = call("min", as.name("start"), na.rm = TRUE),
            end = call("max", as.name("end"), na.rm = TRUE)
        )
        new_conn <- conn |>
            group_by(!!!groups) |>
            summarize(!!!aggr, .groups = "drop") |>
            mutate(strand = "*",
                   width = !!call("+", call("-", as.name("end"), as.name("start")), 1L))
    } else {
        # Group by seqnames and strand
        groups <- list(seqnames = as.name("seqnames"), strand = as.name("strand"))
        aggr <- list(
            start = call("min", as.name("start"), na.rm = TRUE),
            end = call("max", as.name("end"), na.rm = TRUE)
        )
        new_conn <- conn |>
            group_by(!!!groups) |>
            summarize(!!!aggr, .groups = "drop") |>
            mutate(width = !!call("+", call("-", as.name("end"), as.name("start")), 1L))
    }

    # Number the rows in seqlevel and strand order
    .build_DuckDBGRanges(new_conn, seqinfo(x))
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Comparison methods
###

#' @importClassesFrom DuckDBDataFrame DuckDBColumn
#' @importFrom DuckDBDataFrame has_row_number tblconn
#' @importFrom GenomicRanges duplicated
#' @importFrom dbplyr window_order
#' @importFrom dplyr row_number mutate select group_by ungroup arrange desc inner_join copy_to
#' @importFrom S4Vectors new2
.duplicated.DuckDBGRanges <- function(x, incomparables = FALSE, fromLast = FALSE,
                                       nmax = NA, method = c("auto", "quick", "hash"))
{
    if (!identical(incomparables, FALSE))
        stop("\"duplicated\" method for DuckDBGRanges objects ",
             "only accepts 'incomparables=FALSE'")

    frame <- x@frame
    n <- length(x)

    if (n == 0L) {
        # Return empty DuckDBColumn
        empty_mutate <- list(duplicated = FALSE)
        empty_select <- lapply(c(names(frame@keycols), "duplicated"), as.name)
        empty_conn <- mutate(tblconn(frame), !!!empty_mutate)
        empty_conn <- select(empty_conn, !!!empty_select)
        datacols <- as.expression(setNames(list(as.name("duplicated")), "duplicated"))
        table <- new2("DuckDBTable", conn = empty_conn, datacols = datacols,
                      keycols = frame@keycols, check = FALSE)
        return(new2("DuckDBColumn", table = table, check = FALSE))
    }

    # Use SQL WINDOW function to identify duplicates in-database
    conn <- tblconn(frame)
    keycol_name <- names(frame@keycols)

    if (has_row_number(frame)) {
        # Row-number keys are already the row positions (the keycols slot
        # only holds a compact marker, not the key values)
        conn_with_pos <- mutate(conn, row_pos = !!as.name(keycol_name))
    } else {
        all_keys <- frame@keycols[[1L]]

        # Create position mapping: keycol value -> position in keycols
        # Position determines row order (position 1 = row 1, etc.)
        key_positions <- seq_along(all_keys)
        names(key_positions) <- all_keys

        # Add row position to the connection for proper ordering
        position_df <- setNames(
            data.frame(all_keys, key_positions, stringsAsFactors = FALSE),
            c(keycol_name, "row_pos"))

        # Upload position lookup to DuckDB
        position_tbl <- copy_to(dbconn(frame), position_df,
                                name = .tempTableName("pos_lookup_"),
                                temporary = TRUE, overwrite = TRUE)

        # Join to get positions, then compute duplicates
        conn_with_pos <- inner_join(conn, position_tbl, by = keycol_name)
    }

    # Column symbols for group_by
    group_cols <- lapply(c("seqnames", "start", "end", "strand"), as.name)

    # Build expressions using call() and setNames() to avoid R CMD check NOTEs
    dup_rank_expr <- setNames(list(call("row_number")), "dup_rank")
    dup_cond_expr <- setNames(list(call(">", as.name("dup_rank"), 1L)), "duplicated")
    select_cols <- lapply(c(keycol_name, "duplicated"), as.name)

    # Use group_by + window_order + row_number() for window function in dbplyr
    # window_order() sets ordering for window functions without causing
    # "ORDER BY ignored in subqueries" warnings
    # Rows with dup_rank > 1 are duplicates
    if (fromLast) {
        # For fromLast, we want the last occurrence to be first (dup_rank = 1)
        result_conn <- group_by(conn_with_pos, !!!group_cols)
        result_conn <- window_order(result_conn, desc(!!as.name("row_pos")))
        result_conn <- mutate(result_conn, !!!dup_rank_expr)
        result_conn <- ungroup(result_conn)
        result_conn <- mutate(result_conn, !!!dup_cond_expr)
        result_conn <- select(result_conn, !!!select_cols)
    } else {
        result_conn <- group_by(conn_with_pos, !!!group_cols)
        result_conn <- window_order(result_conn, !!as.name("row_pos"))
        result_conn <- mutate(result_conn, !!!dup_rank_expr)
        result_conn <- ungroup(result_conn)
        result_conn <- mutate(result_conn, !!!dup_cond_expr)
        result_conn <- select(result_conn, !!!select_cols)
    }

    # The window function shuffles rows; row-number keyed results are read
    # back in table order, so put them back in row order
    if (has_row_number(frame))
        result_conn <- arrange(result_conn, !!as.name(keycol_name))

    # Create DuckDBColumn with compatible keycols
    datacols <- as.expression(setNames(list(as.name("duplicated")), "duplicated"))
    table <- new2("DuckDBTable", conn = result_conn, datacols = datacols,
                  keycols = frame@keycols, check = FALSE)
    new2("DuckDBColumn", table = table, check = FALSE)
}

#' @export
setMethod("duplicated", "DuckDBGRanges", .duplicated.DuckDBGRanges)

#' @export
setMethod("unique", "DuckDBGRanges",
function(x, incomparables = FALSE, fromLast = FALSE, ...)
{
    if (!identical(incomparables, FALSE))
        stop("\"unique\" method for DuckDBGRanges objects ",
             "only accepts 'incomparables=FALSE'")

    if (length(x) == 0L)
        return(x)

    # Find duplicates and remove them
    # Convert DuckDBColumn to vector for subsetting
    dups <- as.vector(duplicated(x, fromLast = fromLast))
    x[!dups]
})

#' @export
#' @importClassesFrom DuckDBDataFrame DuckDBColumn
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom GenomicRanges match
#' @importFrom S4Vectors new2
#' @importFrom dplyr left_join coalesce summarize all_of rename
setMethod("match", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, table, nomatch = NA_integer_, incomparables = NULL,
         method = c("auto", "quick", "hash"), ignore.strand = FALSE)
{
    if (!is.null(incomparables))
        stop("\"match\" method for DuckDBGRanges objects ",
             "only accepts 'incomparables=NULL'")

    frame_x <- x@frame
    frame_table <- table@frame
    n_x <- length(x)
    n_table <- length(table)
    keycol_name_x <- names(frame_x@keycols)

    # Handle empty cases - return DuckDBColumn with nomatch values
    if (n_x == 0L) {
        empty_mutate <- list(match_result = NA_integer_)
        empty_select <- lapply(c(keycol_name_x, "match_result"), as.name)
        empty_conn <- mutate(tblconn(frame_x), !!!empty_mutate)
        empty_conn <- select(empty_conn, !!!empty_select)
        datacols <- as.expression(setNames(list(as.name("match_result")), "match_result"))
        table_obj <- new2("DuckDBTable", conn = empty_conn, datacols = datacols,
                          keycols = frame_x@keycols, check = FALSE)
        return(new2("DuckDBColumn", table = table_obj, check = FALSE))
    }

    if (n_table == 0L) {
        # All rows get nomatch value
        nomatch_mutate <- list(match_result = nomatch)
        nomatch_select <- lapply(c(keycol_name_x, "match_result"), as.name)
        result_conn <- mutate(tblconn(frame_x), !!!nomatch_mutate)
        result_conn <- select(result_conn, !!!nomatch_select)
        datacols <- as.expression(setNames(list(as.name("match_result")), "match_result"))
        table_obj <- new2("DuckDBTable", conn = result_conn, datacols = datacols,
                          keycols = frame_x@keycols, check = FALSE)
        return(new2("DuckDBColumn", table = table_obj, check = FALSE))
    }

    # Get frame info
    keycol_name_table <- names(frame_table@keycols)
    all_keys_table <- frame_table@keycols[[1L]]

    # Create position mapping for table: keycol value -> position
    table_positions <- seq_along(all_keys_table)
    names(table_positions) <- all_keys_table
    position_df <- setNames(
        data.frame(all_keys_table, table_positions, stringsAsFactors = FALSE),
        c(keycol_name_table, "table_pos"))

    # Upload position lookup to DuckDB
    position_tbl <- copy_to(dbconn(frame_table), position_df,
                            name = .tempTableName("match_pos_"),
                            temporary = TRUE, overwrite = TRUE)

    # Get connections
    conn_x <- tblconn(frame_x)
    conn_table <- tblconn(frame_table, select = TRUE, filter = TRUE)

    # Add positions to table
    conn_table_with_pos <- inner_join(conn_table, position_tbl, by = keycol_name_table)

    # Build join conditions
    if (ignore.strand) {
        join_cols <- c("seqnames", "start", "end")
    } else {
        join_cols <- c("seqnames", "start", "end", "strand")
    }

    # Rename table columns for join to avoid conflicts using setNames pattern
    table_select_cols <- lapply(c(join_cols, "table_pos"), as.name)
    table_renamed <- select(conn_table_with_pos, all_of(c(join_cols, "table_pos")))
    rename_list <- setNames(
        lapply(c("seqnames", "start", "end"), as.name),
        c("t_seqnames", "t_start", "t_end"))
    table_renamed <- rename(table_renamed, !!!rename_list)
    if (!ignore.strand) {
        strand_rename <- setNames(list(as.name("strand")), "t_strand")
        table_renamed <- rename(table_renamed, !!!strand_rename)
    }

    # Prepare x for join
    x_select_cols <- lapply(c(keycol_name_x, "seqnames", "start", "end", "strand"), as.name)
    x_prepared <- select(conn_x, !!!x_select_cols)

    # Perform left join to find matches
    # For each x row, we want the minimum table_pos (first match)
    if (ignore.strand) {
        joined <- left_join(x_prepared, table_renamed,
            by = c("seqnames" = "t_seqnames", "start" = "t_start", "end" = "t_end"))
    } else {
        joined <- left_join(x_prepared, table_renamed,
            by = c("seqnames" = "t_seqnames", "start" = "t_start",
                   "end" = "t_end", "strand" = "t_strand"))
    }

    # Get first match (minimum table_pos) for each x row
    # Use COALESCE to replace NULL with nomatch value
    group_cols <- list(as.name(keycol_name_x))
    summ_expr <- list(match_pos = call("min", as.name("table_pos"), na.rm = FALSE))
    coalesce_expr <- list(match_result = call("coalesce",
        call("as.integer", as.name("match_pos")), nomatch))
    final_select <- lapply(c(keycol_name_x, "match_result"), as.name)

    result_conn <- group_by(joined, !!!group_cols)
    result_conn <- summarize(result_conn, !!!summ_expr, .groups = "drop")
    result_conn <- mutate(result_conn, !!!coalesce_expr)
    result_conn <- select(result_conn, !!!final_select)

    # Create DuckDBColumn with compatible keycols
    datacols <- as.expression(setNames(list(as.name("match_result")), "match_result"))
    table_obj <- new2("DuckDBTable", conn = result_conn, datacols = datacols,
                      keycols = frame_x@keycols, check = FALSE)
    new2("DuckDBColumn", table = table_obj, check = FALSE)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Parallel set operations
###
### These require both objects to have the same length and operate element-wise.
### We join the two tables on row position and compute new coordinates.
###

# Helper to convert a GRanges to a DuckDBGRanges using the same connection
# as an existing DuckDBGRanges object. This enables DuckDB-optimized operations
# when one argument is GRanges and the other is DuckDBGRanges.
#' @importClassesFrom DuckDBDataFrame DuckDBDataFrame
#' @importFrom GenomicRanges seqnames start end strand seqinfo
#' @importFrom dplyr copy_to
.granges_to_duckdb <- function(gr, ddb_gr, preserve_names = FALSE)
{
    # Get the DuckDB connection from the existing DuckDBGRanges
    conn <- dbconn(ddb_gr@frame)

    # Convert GRanges to data.frame
    n <- length(gr)

    # Determine keycol name and values
    if (preserve_names && !is.null(names(gr))) {
        keycol_name <- "name"
        keycol_vals <- names(gr)
        gr_df <- data.frame(
            name = keycol_vals,
            seqnames = as.character(seqnames(gr)),
            start = as.integer(start(gr)),
            end = as.integer(end(gr)),
            width = as.integer(end(gr) - start(gr) + 1L),
            strand = as.character(strand(gr)),
            stringsAsFactors = FALSE
        )
    } else {
        keycol_name <- "row_number"
        keycol_vals <- seq_len(n)
        gr_df <- data.frame(
            row_number = keycol_vals,
            seqnames = as.character(seqnames(gr)),
            start = as.integer(start(gr)),
            end = as.integer(end(gr)),
            width = as.integer(end(gr) - start(gr) + 1L),
            strand = as.character(strand(gr)),
            stringsAsFactors = FALSE
        )
    }

    # Upload to DuckDB as temporary table
    table_name <- .tempTableName("gr_temp_")
    ddb_tbl <- copy_to(conn, gr_df, name = table_name, temporary = TRUE, overwrite = TRUE)

    # Create datacols expression
    datacols <- expression(
        seqnames = seqnames,
        start = start,
        end = end,
        width = width,
        strand = strand
    )

    # Create keycols
    keycols <- setNames(list(keycol_vals), keycol_name)

    # Create the DuckDBDataFrame
    new_frame <- new2("DuckDBDataFrame",
                      conn = ddb_tbl,
                      datacols = datacols,
                      keycols = keycols,
                      dimtbls = new.env(parent = emptyenv()),
                      check = FALSE)

    # Create and return DuckDBGRanges
    new2("DuckDBGRanges",
         frame = new_frame,
         seqinfo = seqinfo(gr),
         elementMetadata = new("DFrame", nrows = n),
         check = FALSE)
}

# Shared engine for the element-wise (parallel) set operations.
#
# 'incompatible' selects what base does when x[i] and y[i] cannot be combined
# (different seqnames, or an incompatible strand): punion() errors, pintersect()
# returns a zero-width range. 'require_contiguous' is punion()'s no-gap rule,
# which it applies unless fill.gap = TRUE. 'strict_strand' tightens strand
# compatibility so '*' no longer matches '+'/'-', and 'drop_nohit' removes the
# zero-width results entirely, both of which are pintersect() arguments.
#
# The zero-width sentinel base uses is (start(x), start(x) - 1), which is also
# the clamp applied when the supplied expressions would otherwise produce a
# negative width (a non-overlapping pintersect).
#' @importFrom DuckDBDataFrame dbconn tblconn
#' @importFrom S4Vectors isTRUEorFALSE
#' @importFrom dplyr filter if_else inner_join mutate pull select summarize
.parallel_set_op <- function(x, y, ignore.strand, new_start_expr, new_end_expr,
                             incompatible = c("error", "empty"),
                             require_contiguous = FALSE,
                             strict_strand = FALSE,
                             drop_nohit = FALSE)
{
    incompatible <- match.arg(incompatible)

    if (length(x) != length(y))
        stop("'x' and 'y' must have the same length")

    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    if (length(x) == 0L)
        return(x)

    x_frame <- x@frame
    x_conn <- tblconn(x_frame)
    db_conn <- dbconn(x_frame)

    y_frame <- y@frame
    y_conn <- tblconn(y_frame)

    # Pair x[i] with y[i] by each object's own recorded key rather than a bare
    # row_number() over DuckDB's undefined scan order.
    x_conn <- .add_keycol_indices(x_conn, x_frame, db_conn, "__row_idx__", "pset_x")
    y_conn <- .add_keycol_indices(y_conn, y_frame, db_conn, "__row_idx__", "pset_y")
    y_select_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "start", "end", "strand"), as.name),
        c("__row_idx__", "y_seqnames", "y_start", "y_end", "y_strand"))
    y_conn <- select(y_conn, !!!y_select_list)

    joined <- inner_join(x_conn, y_conn, by = "__row_idx__", copy = TRUE)

    # The strand sub-expression is parenthesized explicitly because dbplyr does
    # not parenthesize a '|' operand of '&' on its own (see pgap()).
    and2 <- function(a, b) call("&", call("(", a), call("(", b))
    compat_expr <- call("==", as.name("seqnames"), as.name("y_seqnames"))
    if (!ignore.strand) {
        strand_ok <- if (strict_strand) {
            call("==", as.name("strand"), as.name("y_strand"))
        } else {
            call("(", call("|",
                call("|", call("==", as.name("strand"), "*"),
                          call("==", as.name("y_strand"), "*")),
                call("==", as.name("strand"), as.name("y_strand"))))
        }
        compat_expr <- and2(compat_expr, strand_ok)
    }
    joined <- mutate(joined, compatible = !!compat_expr)

    if (incompatible == "error") {
        n_bad_expr <- call("sum", call("as.integer",
                                       call("!", as.name("compatible"))),
                           na.rm = TRUE)
        n_bad <- pull(summarize(joined, !!!setNames(list(n_bad_expr), "n_bad")))
        if (isTRUE(n_bad > 0L))
            stop("'x' and 'y' elements must have compatible 'seqnames' and ",
                 "'strand' values")
    }

    if (require_contiguous) {
        gap_expr <- call("(", call("|",
            call(">", as.name("y_start"), call("+", as.name("end"), 1L)),
            call(">", as.name("start"), call("+", as.name("y_end"), 1L))))
        n_gap_expr <- call("sum", call("as.integer", gap_expr), na.rm = TRUE)
        n_gap <- pull(summarize(joined, !!!setNames(list(n_gap_expr), "n_gap")))
        if (isTRUE(n_gap > 0L))
            stop("some pair of ranges have a gap within the 2 members of ",
                 "the pair; use 'fill.gap=TRUE' to span it")
    }

    joined <- mutate(joined, !!!list(cand_start = new_start_expr,
                                     cand_end = new_end_expr))
    empty_expr <- call("|", call("!", as.name("compatible")),
                       call("<", as.name("cand_end"), as.name("cand_start")))
    joined <- mutate(joined, is_empty = !!empty_expr)
    joined <- mutate(joined, !!!list(
        new_start = call("if_else", as.name("is_empty"),
                         as.name("start"), as.name("cand_start")),
        new_end = call("if_else", as.name("is_empty"),
                       call("-", as.name("start"), 1L), as.name("cand_end"))))

    if (drop_nohit)
        joined <- filter(joined, !!!list(call("!", as.name("is_empty"))))

    new_width_expr <- call("+", call("-", as.name("new_end"),
                                     as.name("new_start")), 1L)
    joined <- mutate(joined, new_width = !!new_width_expr)

    # Retain .row_idx so the result keeps the x[i]/y[i] pairing order;
    # .build_DuckDBGRanges()'s default coordinate sort would permute it.
    select_rename_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "strand", "new_start", "new_end",
                 "new_width"), as.name),
        c("__row_idx__", "seqnames", "strand", "start", "end", "width"))
    joined <- select(joined, !!!select_rename_list)

    .build_DuckDBGRanges(joined, seqinfo(x), order_by = list(as.name("__row_idx__")))
}

#' @export
#' @importFrom IRanges punion
#' @importFrom dplyr inner_join mutate row_number select
#' @importFrom S4Vectors new2
setMethod("punion", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, fill.gap = FALSE, ignore.strand = FALSE)
{
    if (!isTRUEorFALSE(fill.gap))
        stop("'fill.gap' must be TRUE or FALSE")

    # punion: new_start = min(x_start, y_start), new_end = max(x_end, y_end).
    # Base refuses a pair it cannot combine, and (unless fill.gap) a pair with
    # a gap between its members, rather than silently spanning it.
    new_start_expr <- call("least", as.name("start"), as.name("y_start"))
    new_end_expr <- call("greatest", as.name("end"), as.name("y_end"))

    .parallel_set_op(x, y, ignore.strand, new_start_expr, new_end_expr,
                     incompatible = "error", require_contiguous = !fill.gap)
})

#' @export
setMethod("punion", c("DuckDBGRanges", "GRanges"),
function(x, y, fill.gap = FALSE, ignore.strand = FALSE)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    y_ddb <- .granges_to_duckdb(y, x)
    punion(x, y_ddb, fill.gap = fill.gap, ignore.strand = ignore.strand)
})

#' @export
setMethod("punion", c("GRanges", "DuckDBGRanges"),
function(x, y, fill.gap = FALSE, ignore.strand = FALSE)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    x_ddb <- .granges_to_duckdb(x, y)
    punion(x_ddb, y, fill.gap = fill.gap, ignore.strand = ignore.strand)
})

#' @export
#' @importFrom IRanges pintersect
#' @importFrom dplyr inner_join mutate row_number select
setMethod("pintersect", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, drop.nohit.ranges = FALSE, ignore.strand = FALSE,
         strict.strand = FALSE)
{
    if (!isTRUEorFALSE(drop.nohit.ranges))
        stop("'drop.nohit.ranges' must be TRUE or FALSE")
    if (!isTRUEorFALSE(strict.strand))
        stop("'strict.strand' must be TRUE or FALSE")

    # pintersect: new_start = max(x_start, y_start), new_end = min(x_end, y_end).
    # Unlike punion(), base does not error on a pair it cannot combine: a
    # non-overlapping, cross-seqname, or strand-incompatible pair yields a
    # zero-width range (which .parallel_set_op() clamps to, in place of the
    # negative width these expressions would otherwise produce).
    new_start_expr <- call("greatest", as.name("start"), as.name("y_start"))
    new_end_expr <- call("least", as.name("end"), as.name("y_end"))

    .parallel_set_op(x, y, ignore.strand, new_start_expr, new_end_expr,
                     incompatible = "empty", strict_strand = strict.strand,
                     drop_nohit = drop.nohit.ranges)
})

#' @export
setMethod("pintersect", c("DuckDBGRanges", "GRanges"),
function(x, y, drop.nohit.ranges = FALSE, ignore.strand = FALSE,
         strict.strand = FALSE)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    y_ddb <- .granges_to_duckdb(y, x)
    pintersect(x, y_ddb, drop.nohit.ranges = drop.nohit.ranges,
               ignore.strand = ignore.strand, strict.strand = strict.strand)
})

#' @export
setMethod("pintersect", c("GRanges", "DuckDBGRanges"),
function(x, y, drop.nohit.ranges = FALSE, ignore.strand = FALSE,
         strict.strand = FALSE)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    x_ddb <- .granges_to_duckdb(x, y)
    pintersect(x_ddb, y, drop.nohit.ranges = drop.nohit.ranges,
               ignore.strand = ignore.strand, strict.strand = strict.strand)
})

#' @export
#' @importFrom DuckDBDataFrame dbconn tblconn
#' @importFrom IRanges psetdiff
#' @importFrom S4Vectors isTRUEorFALSE
#' @importFrom dplyr if_else inner_join mutate pull select summarize
setMethod("psetdiff", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    if (length(x) != length(y))
        stop("'x' and 'y' must have the same length")

    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    if (length(x) == 0L)
        return(x)

    x_frame <- x@frame
    x_conn <- tblconn(x_frame)
    db_conn <- dbconn(x_frame)

    y_frame <- y@frame
    y_conn <- tblconn(y_frame)

    # Pair x[i] with y[i] by each object's own recorded key rather than a bare
    # row_number() over DuckDB's undefined scan order (the same correction the
    # pgap() rewrite made).
    x_conn <- .add_keycol_indices(x_conn, x_frame, db_conn, "__row_idx__", "psetdiff_x")
    y_conn <- .add_keycol_indices(y_conn, y_frame, db_conn, "__row_idx__", "psetdiff_y")
    y_select_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "start", "end", "strand"), as.name),
        c("__row_idx__", "y_seqnames", "y_start", "y_end", "y_strand"))
    y_conn <- select(y_conn, !!!y_select_list)

    joined <- inner_join(x_conn, y_conn, by = "__row_idx__", copy = TRUE)

    # y[i] is subtracted from x[i] only where the two are on the same seqname
    # and (unless ignore.strand) a compatible strand ('*' matches any strand),
    # and only where they actually overlap; anything else leaves x[i]
    # untouched, matching base psetdiff(). The strand sub-expression is
    # parenthesized explicitly because dbplyr does not parenthesize a '|'
    # operand of '&' on its own (see pgap() for the same note).
    compat_expr <- call("==", as.name("seqnames"), as.name("y_seqnames"))
    if (!ignore.strand) {
        strand_ok <- call("(", call("|",
            call("|", call("==", as.name("strand"), "*"),
                     call("==", as.name("y_strand"), "*")),
            call("==", as.name("strand"), as.name("y_strand"))))
        compat_expr <- call("&", compat_expr, strand_ok)
    }
    and2 <- function(a, b) call("&", call("(", a), call("(", b))
    overlaps_expr <- and2(compat_expr,
        and2(call("<=", as.name("y_start"), as.name("end")),
             call(">=", as.name("y_end"), as.name("start"))))
    joined <- mutate(joined, overlaps = !!overlaps_expr)

    # An overlapping pair has one of four shapes, and base psetdiff() treats
    # them differently:
    #   left    y covers x's start only   -> (y_end + 1, x_end)
    #   right   y covers x's end only     -> (x_start, y_start - 1)
    #   cover   y covers all of x         -> zero width, (x_start, x_start - 1)
    #   inside  y sits strictly inside x  -> two pieces, so base refuses
    # Only the first two were handled before, so a non-overlapping pair came
    # back WIDER than x, and a covering pair came back with negative width.
    y_le_start <- call("<=", as.name("y_start"), as.name("start"))
    y_gt_start <- call(">", as.name("y_start"), as.name("start"))
    y_ge_end   <- call(">=", as.name("y_end"), as.name("end"))
    y_lt_end   <- call("<", as.name("y_end"), as.name("end"))
    shape_mutate <- list(
        is_left   = and2(as.name("overlaps"), and2(y_le_start, y_lt_end)),
        is_cover  = and2(as.name("overlaps"), and2(y_le_start, y_ge_end)),
        is_right  = and2(as.name("overlaps"), and2(y_gt_start, y_ge_end)),
        is_inside = and2(as.name("overlaps"), and2(y_gt_start, y_lt_end)))
    joined <- mutate(joined, !!!shape_mutate)

    n_bad_expr <- call("sum", call("as.integer", as.name("is_inside")), na.rm = TRUE)
    n_bad <- pull(summarize(joined, !!!setNames(list(n_bad_expr), "n_bad")))
    if (isTRUE(n_bad > 0L))
        stop("some ranges in 'y' have their end points strictly inside the ",
             "range in 'x' that they need to be subtracted from; ",
             "cannot subtract them")

    new_start_expr <- call("if_else", as.name("is_left"),
                           call("+", as.name("y_end"), 1L), as.name("start"))
    new_end_expr <- call("if_else", as.name("is_cover"),
                         call("-", as.name("start"), 1L),
                         call("if_else", as.name("is_right"),
                              call("-", as.name("y_start"), 1L), as.name("end")))
    new_width_expr <- call("+", call("-", as.name("new_end"), as.name("new_start")), 1L)

    joined <- mutate(joined, !!!list(new_start = new_start_expr,
                                     new_end = new_end_expr))
    joined <- mutate(joined, new_width = !!new_width_expr)

    # Retain .row_idx so the result can be ordered to match the original
    # x[i]/y[i] pairing; .build_DuckDBGRanges()'s datacols expression below
    # doesn't name it, so it never becomes a visible column of the result.
    select_rename_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "strand", "new_start", "new_end", "new_width"),
               as.name),
        c("__row_idx__", "seqnames", "strand", "start", "end", "width"))
    joined <- select(joined, !!!select_rename_list)

    # psetdiff() is positional (result[i] is x[i] minus y[i]): order by the
    # pairing index rather than .build_DuckDBGRanges()'s default coordinate
    # sort, which would silently permute the result relative to x/y.
    .build_DuckDBGRanges(joined, seqinfo(x), order_by = list(as.name("__row_idx__")))
})

#' @export
setMethod("psetdiff", c("DuckDBGRanges", "GRanges"),
function(x, y, ignore.strand = FALSE)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    y_ddb <- .granges_to_duckdb(y, x)
    psetdiff(x, y_ddb, ignore.strand = ignore.strand)
})

#' @export
setMethod("psetdiff", c("GRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    x_ddb <- .granges_to_duckdb(x, y)
    psetdiff(x_ddb, y, ignore.strand = ignore.strand)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Distance methods
###
### distance() returns an integer vector, so we compute via SQL and collect.
###

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom IRanges distance
#' @importFrom dplyr arrange collect if_else inner_join mutate row_number select
setMethod("distance", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE, ...)
{
    if (length(x) != length(y))
        stop("'x' and 'y' must have the same length")

    n <- length(x)
    if (n == 0L)
        return(integer(0L))

    # SQL-based distance computation. Carry seqnames + strand through the join so
    # incompatible pairs can be set to NA (base GenomicRanges::distance returns NA
    # for a pair on different seqnames, or — unless ignore.strand — on '+' vs '-';
    # '*' matches any strand).
    # Pair x[i] with y[i] by each object's own recorded key rather than a bare
    # row_number() over DuckDB's undefined scan order.
    x_frame <- x@frame
    db_conn <- dbconn(x_frame)
    x_conn <- .add_keycol_indices(tblconn(x_frame), x_frame, db_conn,
                                  "__row_idx__", "distance_x")
    x_select_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "strand", "start", "end"), as.name),
        c("__row_idx__", "x_seqnames", "x_strand", "x_start", "x_end"))
    x_conn <- select(x_conn, !!!x_select_list)

    y_frame <- y@frame
    y_conn <- .add_keycol_indices(tblconn(y_frame), y_frame, db_conn,
                                  "__row_idx__", "distance_y")
    y_select_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "strand", "start", "end"), as.name),
        c("__row_idx__", "y_seqnames", "y_strand", "y_start", "y_end"))
    y_conn <- select(y_conn, !!!y_select_list)

    joined <- inner_join(x_conn, y_conn, by = "__row_idx__", copy = TRUE)

    # Distance is 0 if overlapping, otherwise gap between ranges
    # distance = max(0, max(x_start, y_start) - min(x_end, y_end) - 1)
    # Use call() for greatest/least which are SQL functions translated by dbplyr
    greatest_call <- call("greatest", as.name("x_start"), as.name("y_start"))
    least_call <- call("least", as.name("x_end"), as.name("y_end"))
    gap_expr <- call("greatest", 0L,
                     call("-", call("-", greatest_call, least_call), 1L))

    # Valid pair: same seqname, and (unless ignore.strand) compatible strand.
    same_seq <- call("==", as.name("x_seqnames"), as.name("y_seqnames"))
    if (ignore.strand) {
        valid_expr <- same_seq
    } else {
        # The '|' chain must be parenthesized explicitly: dbplyr does not
        # parenthesize a '|' operand of '&' on its own, so this rendered as
        # "same_seq AND eq OR x='*' OR y='*'". Under SQL's precedence that
        # made any pair with a '*' strand valid regardless of seqname, so
        # distance() returned a number for ranges on different chromosomes
        # instead of NA (see the same note on pgap()).
        strand_ok <- call("(",
                          call("|",
                               call("|",
                                    call("==", as.name("x_strand"), as.name("y_strand")),
                                    call("==", as.name("x_strand"), "*")),
                               call("==", as.name("y_strand"), "*")))
        valid_expr <- call("&", call("(", same_seq), strand_ok)
    }
    dist_expr <- call("if_else", valid_expr, gap_expr, NA_integer_)
    dist_mutate <- list(dist = dist_expr)
    joined <- mutate(joined, !!!dist_mutate)

    arrange_cols <- list(as.name("__row_idx__"))
    select_cols <- list(as.name("dist"))
    result <- arrange(joined, !!!arrange_cols)
    result <- select(result, !!!select_cols)
    result <- collect(result)

    as.integer(result$dist)
})

#' @export
setMethod("distance", c("DuckDBGRanges", "GRanges"),
function(x, y, ignore.strand = FALSE, ...)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    y_ddb <- .granges_to_duckdb(y, x)
    distance(x, y_ddb, ignore.strand = ignore.strand, ...)
})

#' @export
setMethod("distance", c("GRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE, ...)
{
    # Convert GRanges to DuckDBGRanges and use optimized method
    x_ddb <- .granges_to_duckdb(x, y)
    distance(x_ddb, y, ignore.strand = ignore.strand, ...)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Ordering methods
###
### sort(), order(), is.unsorted(), and rank() use SQL ORDER BY and window
### functions for efficient in-database computation.
###

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange collect mutate row_number select
#' @importFrom S4Vectors new2
setMethod("order", "DuckDBGRanges",
function(..., na.last = TRUE, decreasing = FALSE,
         method = c("auto", "shell", "radix"))
{
    if (!isTRUEorFALSE(decreasing))
        stop("'decreasing' must be TRUE or FALSE")

    args <- list(...)
    if (length(args) != 1L)
        stop("only single argument ordering is currently supported for DuckDBGRanges")

    x <- args[[1L]]
    n <- length(x)
    if (n == 0L)
        return(integer(0L))

    frame <- x@frame

    # Assign row positions from the object's own keys, not DuckDB's scan order
    conn_with_pos <- .add_keycol_indices(tblconn(frame), frame, dbconn(frame),
                                         "orig_pos", "order")

    # Order by seqlevel rank, strand rank, start, end, then original position
    conn_with_pos <- .add_order_ranks(conn_with_pos, seqinfo(x))
    arrange_cols <- .order_keys(decreasing, FALSE, "orig_pos")
    # Rank with a window function and sort by that rank here: an arrange() that
    # is followed by a select() ends up as an ORDER BY inside a subquery, which
    # DuckDB is free to ignore
    ranked_conn <- window_order(conn_with_pos, !!!arrange_cols)
    ranked_conn <- mutate(ranked_conn, order_rank = row_number())
    result <- collect(select(ranked_conn,
                             !!!lapply(c("orig_pos", "order_rank"), as.name)))

    as.integer(result$orig_pos[order(result$order_rank)])
})

#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange mutate row_number select
#' @importFrom S4Vectors new2
.sort.DuckDBGRanges <- function(x, decreasing = FALSE, ignore.strand = FALSE, by)
{
    if (!isTRUEorFALSE(decreasing))
        stop("'decreasing' must be TRUE or FALSE")
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    if (!missing(by))
        stop("'by' argument is not yet supported for DuckDBGRanges")

    n <- length(x)
    if (n == 0L)
        return(x)

    frame <- x@frame
    conn <- .add_keycol_indices(tblconn(frame), frame, dbconn(frame),
                                "orig_pos", "sort")
    conn <- .add_order_ranks(conn, seqinfo(x))

    # Use window_order() to set ordering for row_number() window function
    # This avoids "ORDER BY ignored in subqueries" warnings
    sorted_conn <- window_order(conn,
                                !!!.order_keys(decreasing, ignore.strand, "orig_pos"))

    # Window ordering already set above, use empty list to skip helper's default
    .build_DuckDBGRanges(sorted_conn, seqinfo(x), order_by = list())
}

#' @export
setMethod("sort", "DuckDBGRanges", .sort.DuckDBGRanges)

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dbplyr window_order
#' @importFrom dplyr collect filter mutate lag summarize
setMethod("is.unsorted", "DuckDBGRanges",
function(x, na.rm = FALSE, strictly = FALSE, ignore.strand = FALSE, ...)
{
    if (!isTRUEorFALSE(strictly))
        stop("'strictly' must be TRUE or FALSE")
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    n <- length(x)
    if (n <= 1L)
        return(FALSE)

    frame <- x@frame

    # Compare each range with the one before it in the object's own row order,
    # by seqlevel rank and strand rank (+, -, *), as GRanges does
    conn <- .add_keycol_indices(tblconn(frame), frame, dbconn(frame),
                                "orig_pos", "unsorted")
    conn <- .add_order_ranks(conn, seqinfo(x))
    conn <- window_order(conn, !!as.name("orig_pos"))

    # Add LAG values for comparison
    lag_mutate <- list(
        prev_pos = call("lag", as.name("orig_pos")),
        prev_seqnames = call("lag", as.name("__seq_rank__")),
        prev_strand = call("lag", as.name("__strand_rank__")),
        prev_start = call("lag", as.name("start")),
        prev_end = call("lag", as.name("end")))
    conn_with_lag <- mutate(conn, !!!lag_mutate)

    # Filter out first row (no previous value)
    filter_expr <- list(call("!", call("is.na", as.name("prev_pos"))))
    conn_filtered <- filter(conn_with_lag, !!!filter_expr)

    # Build the "is_unsorted" condition in SQL
    # Unsorted if current < prev (seqlevel rank < prev rank, or equal and
    # start < prev_start, etc.)
    seq_lt <- call("<", as.name("__seq_rank__"), as.name("prev_seqnames"))
    seq_eq <- call("==", as.name("__seq_rank__"), as.name("prev_seqnames"))
    strand_lt <- call("<", as.name("__strand_rank__"), as.name("prev_strand"))
    strand_eq <- call("==", as.name("__strand_rank__"), as.name("prev_strand"))
    start_lt <- call("<", as.name("start"), as.name("prev_start"))
    start_eq <- call("==", as.name("start"), as.name("prev_start"))
    end_lt <- call("<", as.name("end"), as.name("prev_end"))
    end_eq <- call("==", as.name("end"), as.name("prev_end"))

    if (ignore.strand) {
        if (strictly) {
            # Strictly unsorted: seq < prev OR (seq == prev AND start < prev_start)
            # OR (seq == prev AND start == prev_start AND end <= prev_end)
            unsorted_expr <- call("|", seq_lt,
                call("|", call("&", seq_eq, start_lt),
                    call("&", call("&", seq_eq, start_eq),
                        call("|", end_lt, end_eq))))
        } else {
            # Non-strictly unsorted: seq < prev OR (seq == prev AND start < prev_start)
            # OR (seq == prev AND start == prev_start AND end < prev_end)
            unsorted_expr <- call("|", seq_lt,
                call("|", call("&", seq_eq, start_lt),
                    call("&", call("&", seq_eq, start_eq), end_lt)))
        }
    } else {
        if (strictly) {
            unsorted_expr <- call("|", seq_lt,
                call("|", call("&", seq_eq, strand_lt),
                    call("|", call("&", call("&", seq_eq, strand_eq), start_lt),
                        call("&", call("&", call("&", seq_eq, strand_eq), start_eq),
                            call("|", end_lt, end_eq)))))
        } else {
            unsorted_expr <- call("|", seq_lt,
                call("|", call("&", seq_eq, strand_lt),
                    call("|", call("&", call("&", seq_eq, strand_eq), start_lt),
                        call("&", call("&", call("&", seq_eq, strand_eq), start_eq), end_lt))))
        }
    }

    # Add is_unsorted column
    unsorted_mutate <- list(is_unsorted = unsorted_expr)
    conn_with_flag <- mutate(conn_filtered, !!!unsorted_mutate)

    # Aggregate: check if ANY row is unsorted using MAX (TRUE = 1, FALSE = 0)
    # In SQL: MAX(CAST(is_unsorted AS INT)) > 0
    agg_expr <- list(any_unsorted = call("max", call("as.integer", as.name("is_unsorted"))))
    result <- collect(summarize(conn_with_flag, !!!agg_expr))

    # Return TRUE if any row is unsorted
    isTRUE(result$any_unsorted > 0)
})

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange collect dense_rank group_by mutate row_number select ungroup
setMethod("rank", "DuckDBGRanges",
function(x, na.last = TRUE, ties.method = c("first", "min"), ignore.strand = FALSE, ...)
{
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    ties.method <- match.arg(ties.method)

    n <- length(x)
    if (n == 0L)
        return(integer(0L))

    frame <- x@frame

    # Assign row positions from the object's own keys, not DuckDB's scan order
    conn_with_pos <- .add_keycol_indices(tblconn(frame), frame, dbconn(frame),
                                         "orig_pos", "rank")

    # Use SQL window functions for efficient in-database ranking, ordered by
    # seqlevel rank, strand rank, start and end
    conn_with_pos <- .add_order_ranks(conn_with_pos, seqinfo(x))
    tie_cols <- lapply(c("__seq_rank__", if (!ignore.strand) "__strand_rank__",
                         "start", "end"), as.name)
    ranked_conn <- window_order(conn_with_pos,
                                !!!c(tie_cols, list(as.name("orig_pos"))))

    # Rank with unique values (ties in their original order), then give every
    # range in a tie the smallest rank of the tie, as ties.method = "min" does
    ranked_conn <- mutate(ranked_conn, rnk = row_number())
    if (ties.method == "min") {
        ranked_conn <- group_by(ranked_conn, !!!tie_cols)
        ranked_conn <- mutate(ranked_conn, !!!list(
            rnk = call("min", as.name("rnk"), na.rm = TRUE)))
        ranked_conn <- ungroup(ranked_conn)
    }

    # Reorder by original position and extract ranks
    reorder_cols <- list(as.name("orig_pos"))
    ranked_conn <- arrange(ranked_conn, !!!reorder_cols)
    select_cols <- list(as.name("rnk"))
    result <- collect(select(ranked_conn, !!!select_cols))
    as.integer(result$rnk)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Range restriction methods
###
### trim() and restrict() use SQL arithmetic for in-database computation.
###

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dplyr copy_to filter left_join mutate select tbl
#' @importFrom IRanges trim
#' @importFrom S4Vectors new2
#' @importFrom Seqinfo seqlengths isCircular
setMethod("trim", "DuckDBGRanges",
function(x, use.names = TRUE, ...)
{
    n <- length(x)
    if (n == 0L)
        return(x)

    # Get seqlengths and circularity
    seqlens <- seqlengths(x)
    is_circ <- isCircular(x)

    # If all seqlengths are NA or all are circular, nothing to trim
    if (all(is.na(seqlens)) || all(is_circ %in% TRUE))
        return(x)

    # Identify seqnames that need trimming (non-NA seqlength, non-circular)
    needs_trim <- !is.na(seqlens) & !(is_circ %in% TRUE)
    if (!any(needs_trim))
        return(x)

    # Create seqlengths data frame for upload
    seqlen_df <- data.frame(
        seqnames = names(seqlens)[needs_trim],
        seqlength = as.integer(seqlens[needs_trim]),
        stringsAsFactors = FALSE
    )

    frame <- x@frame
    conn <- tblconn(frame)
    db_conn <- dbconn(frame)

    # Upload seqlengths as temporary table
    table_name <- .tempTableName("seqlen_trim_")
    seqlen_tbl <- copy_to(db_conn, seqlen_df, name = table_name,
                          temporary = TRUE, overwrite = TRUE)

    # Left join to get seqlength for each range
    conn_with_len <- left_join(conn, seqlen_tbl, by = "seqnames")

    # Apply trimming:
    # - start: max(start, 1) - but only if seqlength is not NA
    # - end: min(end, seqlength) - but only if seqlength is not NA
    # Use CASE WHEN to handle NULL seqlength (keep original)
    new_start_expr <- call("case_when",
        call("~", call("is.na", as.name("seqlength")), as.name("start")),
        call("~", TRUE, call("greatest", as.name("start"), 1L)))
    new_end_expr <- call("case_when",
        call("~", call("is.na", as.name("seqlength")), as.name("end")),
        call("~", TRUE, call("least", as.name("end"), as.name("seqlength"))))

    coord_mutate <- list(new_start = new_start_expr, new_end = new_end_expr)
    conn_trimmed <- mutate(conn_with_len, !!!coord_mutate)

    # Calculate new width
    width_mutate <- list(
        new_width = call("+", call("-", as.name("new_end"), as.name("new_start")), 1L))
    conn_trimmed <- mutate(conn_trimmed, !!!width_mutate)

    # Rename columns and drop seqlength
    select_list <- setNames(
        lapply(c("seqnames", "new_start", "new_end", "new_width", "strand"), as.name),
        c("seqnames", "start", "end", "width", "strand"))
    conn_trimmed <- select(conn_trimmed, !!!select_list)

    .build_DuckDBGRanges(conn_trimmed, seqinfo(x))
})

#' @export
#' @importClassesFrom DuckDBDataFrame DuckDBDataFrame
#' @importFrom DuckDBDataFrame set_row_number tblconn
#' @importFrom dplyr copy_to filter left_join mutate select
#' @importFrom IRanges restrict
#' @importFrom S4Vectors new2
setMethod("restrict", "DuckDBGRanges",
function(x, start = NA, end = NA, keep.all.ranges = FALSE, use.names = TRUE)
{
    if (is.null(names(start)) && length(start) > 1L ||
        is.null(names(end)) && length(end) > 1L) {
        stop("'start' and 'end' must be single values, or named by seqname: a ",
             "DuckDBGRanges does not take one value per range. Use as(x, ",
             "\"GRanges\") to work in memory", call. = FALSE)
    }
    n <- length(x)
    if (n == 0L)
        return(x)

    frame <- x@frame
    conn <- tblconn(frame)

    # Handle named start/end (per seqname) using table upload + join
    if (!is.null(names(start)) || !is.null(names(end))) {
        db_conn <- dbconn(frame)

        # Build constraint data frame
        all_seqnames <- unique(c(names(start), names(end)))
        constraint_df <- data.frame(
            seqnames = all_seqnames,
            restrict_start = as.integer(start[all_seqnames]),
            restrict_end = as.integer(end[all_seqnames]),
            stringsAsFactors = FALSE
        )
        # Replace NA with sentinel values that won't affect GREATEST/LEAST
        # For start: NA means no lower bound, use -Inf equivalent (very small number)
        # For end: NA means no upper bound, use Inf equivalent (very large number)
        constraint_df$restrict_start[is.na(constraint_df$restrict_start)] <- -.Machine$integer.max
        constraint_df$restrict_end[is.na(constraint_df$restrict_end)] <- .Machine$integer.max

        # Upload constraints as temporary table
        table_name <- .tempTableName("restrict_")
        constraint_tbl <- copy_to(db_conn, constraint_df, name = table_name,
                                  temporary = TRUE, overwrite = TRUE)

        # Left join to get per-seqname constraints
        conn <- left_join(conn, constraint_tbl, by = "seqnames")

        # For seqnames not in constraint table, use original values
        # COALESCE handles NULL from left join
        new_start_expr <- call("case_when",
            call("~", call("is.na", as.name("restrict_start")), as.name("start")),
            call("~", TRUE, call("greatest", as.name("start"), as.name("restrict_start"))))
        new_end_expr <- call("case_when",
            call("~", call("is.na", as.name("restrict_end")), as.name("end")),
            call("~", TRUE, call("least", as.name("end"), as.name("restrict_end"))))
    } else {
        # Simple case: scalar start/end
        old_start <- as.name("start")
        old_end <- as.name("end")

        if (!is.na(start)) {
            new_start_expr <- call("greatest", old_start, as.integer(start))
        } else {
            new_start_expr <- old_start
        }

        if (!is.na(end)) {
            new_end_expr <- call("least", old_end, as.integer(end))
        } else {
            new_end_expr <- old_end
        }
    }

    # Apply mutations
    coord_mutate <- list(
        new_start = new_start_expr,
        new_end = new_end_expr)
    conn <- mutate(conn, !!!coord_mutate)

    # Calculate new width
    width_mutate <- list(
        new_width = call("+", call("-", as.name("new_end"), as.name("new_start")), 1L))
    conn <- mutate(conn, !!!width_mutate)

    # Filter out ranges that became invalid (new_end < new_start) unless keep.all.ranges
    if (!keep.all.ranges) {
        filter_expr <- list(call(">=", as.name("new_end"), as.name("new_start")))
        conn <- filter(conn, !!!filter_expr)
    }

    # Rename columns
    select_list <- setNames(
        lapply(c("seqnames", "new_start", "new_end", "new_width", "strand"), as.name),
        c("seqnames", "start", "end", "width", "strand"))
    conn <- select(conn, !!!select_list)

    # Add row_number
    rownum_mutate <- list(row_number = call("row_number"))
    conn <- mutate(conn, !!!rownum_mutate)

    datacols <- expression(
        seqnames = seqnames,
        start = start,
        end = end,
        width = width,
        strand = strand
    )

    keycols <- list(row_number = set_row_number(conn))

    new_frame <- new2("DuckDBDataFrame",
                      conn = conn,
                      datacols = datacols,
                      keycols = keycols,
                      dimtbls = new.env(parent = emptyenv()),
                      check = FALSE)

    new2("DuckDBGRanges",
         frame = new_frame,
         seqinfo = seqinfo(x),
         elementMetadata = new("DFrame", nrows = nrow(new_frame)),
         check = FALSE)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### reduce()
###
### Merge overlapping and adjacent ranges into single ranges per seqname/strand.
### Uses SQL window functions to identify merge groups via cumulative max of end.
###

# The lazy query of the reduced ranges of a lazy query of ranges (columns
# seqnames, start, end, strand): the merging of overlapping ranges, and of ranges
# that are less than 'min.gapwidth' apart, per sequence and strand. It builds no
# object, so that the operations that reduce their inputs (union, intersect,
# setdiff) build one object at the end and not one for each step.
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange case_when filter group_by mutate select summarize ungroup
.reduce_conn <- function(conn, drop.empty.ranges = FALSE, min.gapwidth = 1L,
                         ignore.strand = FALSE) {
    # Drop empty ranges if requested (width <= 0)
    if (drop.empty.ranges) {
        filter_expr <- list(call(">", as.name("end"), call("-", as.name("start"), 1L)))
        conn <- filter(conn, !!!filter_expr)
    }

    # Optimized reduce algorithm using consolidated window function passes:
    #
    # The algorithm uses cumulative max to correctly handle nested ranges:
    #   Range A: 100-500, Range B: 150-200, Range C: 400-600
    #   With LAG(end): C sees prev_end=200 (from B), thinks 400 > 200 = new group. WRONG!
    #   With cummax: C sees max_end_so_far=500 (from A), 400 <= 500 = same group. CORRECT!
    #
    # Optimizations applied:
    # 1. Single code path for ignore.strand=TRUE/FALSE (only group_cols differ)
    # 2. Consolidated window passes: cummax → lag+case_when → cumsum (3 passes instead of 4)
    # 3. Minimized group_by/ungroup cycles by keeping grouping where possible

    # Determine grouping columns based on ignore.strand
    if (ignore.strand) {
        strand_mutate <- list(strand = "*")
        conn <- mutate(conn, !!!strand_mutate)
        group_cols <- list(as.name("seqnames"))
    } else {
        group_cols <- list(as.name("seqnames"), as.name("strand"))
    }

    # Pass 1: Compute cumulative max of end (running max including current row)
    conn <- group_by(conn, !!!group_cols)
    conn <- window_order(conn, start, end)
    cummax_expr <- list(cummax_end = call("cummax", as.name("end")))
    conn <- mutate(conn, !!!cummax_expr)

    # Pass 2: LAG the cummax + compute new_group flag in single mutate
    # (LAG is a window function, case_when is not - they can share a mutate)
    # Must be separate from cummax because DuckDB doesn't allow nested window functions
    lag_and_group_expr <- list(
        max_end_so_far = call("lag", as.name("cummax_end")),
        new_group = call("case_when",
            call("~", call("is.na", call("lag", as.name("cummax_end"))), 1L),
            call("~", call(">", as.name("start"),
                           call("+", call("lag", as.name("cummax_end")), min.gapwidth)), 1L),
            call("~", TRUE, 0L))
    )
    conn <- mutate(conn, !!!lag_and_group_expr)

    # Pass 3: Cumulative sum to get group IDs
    cumsum_expr <- list(grp_id = call("cumsum", as.name("new_group")))
    conn <- mutate(conn, !!!cumsum_expr)
    conn <- ungroup(conn)

    # Aggregate by seqnames + strand + grp_id
    agg_group_cols <- list(as.name("seqnames"), as.name("strand"), as.name("grp_id"))
    agg_expr <- list(
        start = call("min", as.name("start"), na.rm = TRUE),
        end = call("max", as.name("end"), na.rm = TRUE)
    )
    conn <- group_by(conn, !!!agg_group_cols)
    conn <- summarize(conn, !!!agg_expr, .groups = "drop")

    # Compute width
    width_mutate <- list(
        width = call("+", call("-", as.name("end"), as.name("start")), 1L)
    )
    conn <- mutate(conn, !!!width_mutate)

    # Select final columns and build result
    select_cols <- list(
        seqnames = as.name("seqnames"),
        start = as.name("start"),
        end = as.name("end"),
        width = as.name("width"),
        strand = as.name("strand")
    )
    select(conn, !!!select_cols)
}

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom IRanges reduce
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange case_when filter group_by mutate select summarize ungroup
#' @importFrom S4Vectors new2
setMethod("reduce", "DuckDBGRanges",
function(x, drop.empty.ranges = FALSE, min.gapwidth = 1L,
         with.revmap = FALSE, with.inframe.attrib = FALSE,
         ignore.strand = FALSE)
{
    if (!isTRUEorFALSE(drop.empty.ranges))
        stop("'drop.empty.ranges' must be TRUE or FALSE")
    if (!isSingleNumber(min.gapwidth))
        stop("'min.gapwidth' must be a single integer")
    min.gapwidth <- as.integer(min.gapwidth)
    if (min.gapwidth < 0L)
        stop("'min.gapwidth' must be non-negative")
    if (!isTRUEorFALSE(with.revmap))
        stop("'with.revmap' must be TRUE or FALSE")
    if (with.revmap)
        warning("'with.revmap' is not supported for DuckDBGRanges, ignoring")
    if (!identical(with.inframe.attrib, FALSE))
        stop("'with.inframe.attrib' is not supported for DuckDBGRanges")
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    if (length(x) == 0L) {
        # Return empty DuckDBGRanges
        return(x)
    }

    conn <- .reduce_conn(tblconn(x@frame), drop.empty.ranges = drop.empty.ranges,
                         min.gapwidth = min.gapwidth, ignore.strand = ignore.strand)

    .build_DuckDBGRanges(conn, seqinfo(x))
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### gaps()
###
### Find gaps (uncovered regions) between ranges per seqname/strand.
### Uses coverage tracking: gaps are intervals where coverage == 0.
###

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom IRanges gaps
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange copy_to filter group_by inner_join mutate select summarize ungroup union_all
#' @importFrom S4Vectors new2
#' @importFrom Seqinfo seqlengths seqlevels
setMethod("gaps", "DuckDBGRanges",
function(x, start = 1L, end = seqlengths(x), ignore.strand = FALSE)
{
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    x <- .drop_empty_ranges(x)
    x_seqlevels <- seqlevels(x)
    x_seqlengths <- seqlengths(x)

    # Normalize start and end vectors
    start <- as.integer(.recycle_per_seqlevel(start, x_seqlevels))
    end <- as.integer(.recycle_per_seqlevel(end, x_seqlevels))
    names(start) <- x_seqlevels
    names(end) <- x_seqlevels

    # Build bounds data frame
    if (ignore.strand) {
        bounds_df <- data.frame(
            seqnames = x_seqlevels,
            strand = "*",
            bound_start = start,
            bound_end = end,
            stringsAsFactors = FALSE
        )
    } else {
        # Replicate bounds for each strand (+, -, *)
        bounds_list <- lapply(c("+", "-", "*"), function(str) {
            data.frame(
                seqnames = x_seqlevels,
                strand = str,
                bound_start = start,
                bound_end = end,
                stringsAsFactors = FALSE
            )
        })
        bounds_df <- do.call(rbind, bounds_list)
    }
    # A seqlevel with no known length has an open end
    open_end <- is.na(bounds_df$bound_end)
    bounds_df$bound_end[open_end] <- .Machine$integer.max - 1L
    bounds_df$open_end <- open_end
    bounds_df <- bounds_df[!is.na(bounds_df$bound_start) &
                           bounds_df$bound_end >= bounds_df$bound_start, ]

    if (nrow(bounds_df) == 0L) {
        # No valid bounds - return empty
        return(x[integer(0)])
    }

    # Handle empty input case
    if (length(x) == 0L) {
        # No ranges - gaps are the full bounds for each seqname/strand
        gap_data <- bounds_df[!bounds_df$open_end, ]
        if (nrow(gap_data) == 0L) {
            return(x[integer(0)])
        }
        gap_data$start <- gap_data$bound_start
        gap_data$end <- gap_data$bound_end
        gap_data$width <- gap_data$end - gap_data$start + 1L
        gap_data <- gap_data[, c("seqnames", "start", "end", "width", "strand")]

        gap_tf <- tempfile(fileext = ".parquet")
        arrow::write_parquet(gap_data, gap_tf)
        return(DuckDBGRanges(gap_tf, seqnames = "seqnames", start = "start",
                            end = "end", strand = "strand", seqinfo = seqinfo(x)))
    }

    # Optimized gaps algorithm using coverage tracking:
    #
    # 1. Create boundary events: bound_start = 0 (marker), bound_end+1 = 0 (marker)
    # 2. Create range events: range_start = +1, range_end+1 = -1
    # 3. Compute cumulative coverage at each position
    # 4. Create intervals between consecutive positions
    # 5. Keep intervals where coverage == 0 AND within bounds
    #
    # This avoids calling reduce() and eliminates the need for
    # three separate UNION ALL operations.

    frame <- x@frame
    conn <- tblconn(frame)
    db_conn <- dbconn(frame)

    # Upload bounds table
    bounds_tbl <- copy_to(db_conn, bounds_df,
                          name = .tempTableName("bounds_"),
                          temporary = TRUE, overwrite = TRUE)

    # Handle strand for grouping
    if (ignore.strand) {
        strand_mutate <- list(strand = "*")
        conn <- mutate(conn, !!!strand_mutate)
    }

    # Create range events: start = +1, end+1 = -1
    start_events <- select(conn, !!!list(
        seqnames = as.name("seqnames"),
        strand = as.name("strand"),
        bp = as.name("start")
    ))
    start_events <- mutate(start_events, !!!list(delta = 1L))

    end_events <- mutate(conn, !!!list(bp = call("+", as.name("end"), 1L)))
    end_events <- select(end_events, !!!list(
        seqnames = as.name("seqnames"),
        strand = as.name("strand"),
        bp = as.name("bp")
    ))
    end_events <- mutate(end_events, !!!list(delta = -1L))

    # Create boundary marker events (delta = 0, just to mark positions)
    bound_start_events <- select(bounds_tbl, !!!list(
        seqnames = as.name("seqnames"),
        strand = as.name("strand"),
        bp = as.name("bound_start")
    ))
    bound_start_events <- mutate(bound_start_events, !!!list(delta = 0L))

    bound_end_events <- mutate(bounds_tbl, !!!list(bp = call("+", as.name("bound_end"), 1L)))
    bound_end_events <- select(bound_end_events, !!!list(
        seqnames = as.name("seqnames"),
        strand = as.name("strand"),
        bp = as.name("bp")
    ))
    bound_end_events <- mutate(bound_end_events, !!!list(delta = 0L))

    # Combine all events
    all_events <- union_all(start_events, end_events)
    all_events <- union_all(all_events, bound_start_events)
    all_events <- union_all(all_events, bound_end_events)

    # Aggregate deltas at each position
    agg_group_cols <- list(as.name("seqnames"), as.name("strand"), as.name("bp"))
    all_events <- group_by(all_events, !!!agg_group_cols)
    all_events <- summarize(all_events, !!!list(delta = call("sum", as.name("delta"))), .groups = "drop")

    # Compute cumulative coverage using window function
    all_events <- group_by(all_events, !!!list(as.name("seqnames"), as.name("strand")))
    all_events <- window_order(all_events, !!as.name("bp"))
    all_events <- mutate(all_events, !!!list(
        coverage = call("cumsum", as.name("delta")),
        next_bp = call("lead", as.name("bp"))
    ))
    all_events <- ungroup(all_events)

    # Create intervals: [bp, next_bp - 1] where coverage == 0
    # Filter out: last position in group (next_bp is NULL), non-zero coverage
    result <- filter(all_events, !!!list(
        call("!", call("is.na", as.name("next_bp"))),
        call("==", as.name("coverage"), 0L)
    ))

    result <- mutate(result, !!!list(
        interval_start = as.name("bp"),
        interval_end = call("-", as.name("next_bp"), 1L)
    ))

    # Join with bounds to filter to valid gap regions
    result <- inner_join(result, bounds_tbl, by = c("seqnames", "strand"))

    # Clip gaps to bounds and filter valid ones
    result <- mutate(result, !!!list(
        start = call("greatest", as.name("interval_start"), as.name("bound_start")),
        end = call("least", as.name("interval_end"), as.name("bound_end"))
    ))

    # Keep only valid gaps (start <= end and within bounds)
    result <- filter(result, !!!list(
        call("<=", as.name("start"), as.name("end")),
        call(">=", as.name("start"), as.name("bound_start")),
        call("<=", as.name("end"), as.name("bound_end")),
        call("|", call("!", as.name("open_end")),
             call("<", as.name("end"), as.name("bound_end")))
    ))

    # Select final columns
    result <- select(result, !!!list(
        seqnames = as.name("seqnames"),
        start = as.name("start"),
        end = as.name("end"),
        strand = as.name("strand")
    ))

    # Compute width
    width_mutate <- list(
        width = call("+", call("-", as.name("end"), as.name("start")), 1L)
    )
    result <- mutate(result, !!!width_mutate)

    .build_DuckDBGRanges(result, seqinfo(x))
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### disjoin()
###
### Break ranges into non-overlapping pieces at all breakpoints.
### Creates new ranges between consecutive unique start/end positions.
###

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom IRanges disjoin
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange distinct filter group_by mutate select summarize ungroup union_all
#' @importFrom S4Vectors new2
setMethod("disjoin", "DuckDBGRanges",
function(x, with.revmap = FALSE, ignore.strand = FALSE)
{
    if (!isTRUEorFALSE(with.revmap))
        stop("'with.revmap' must be TRUE or FALSE")
    if (with.revmap)
        warning("'with.revmap' is not supported for DuckDBGRanges, ignoring")
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    if (length(x) == 0L) {
        return(x)
    }

    frame <- x@frame
    conn <- tblconn(frame)
    db_conn <- dbconn(frame)

    # Optimized disjoin algorithm using coverage tracking (no O(n²) join):
    #
    # 1. Create events: each range start is +1, each end+1 is -1
    # 2. At each unique position, compute net change in coverage
    # 3. Compute cumulative sum to get coverage at each position
    # 4. An interval is valid when coverage > 0 at its start
    #
    # This avoids the expensive join between intervals and original ranges.

    # Determine grouping columns based on ignore.strand
    if (ignore.strand) {
        strand_mutate <- list(strand = "*")
        conn <- mutate(conn, !!!strand_mutate)
        group_cols <- list(as.name("seqnames"))
    } else {
        group_cols <- list(as.name("seqnames"), as.name("strand"))
    }

    # Create start events (+1 coverage)
    start_events <- select(conn, !!!list(
        seqnames = as.name("seqnames"),
        strand = as.name("strand"),
        bp = as.name("start")
    ))
    start_events <- mutate(start_events, !!!list(delta = 1L))

    # Create end events (-1 coverage at end + 1)
    end_events <- mutate(conn, !!!list(bp = call("+", as.name("end"), 1L)))
    end_events <- select(end_events, !!!list(
        seqnames = as.name("seqnames"),
        strand = as.name("strand"),
        bp = as.name("bp")
    ))
    end_events <- mutate(end_events, !!!list(delta = -1L))

    # Combine all events
    all_events <- union_all(start_events, end_events)

    # Aggregate deltas at each position (multiple ranges may start/end at same pos)
    # Group by seqnames, strand, bp (strand always included for final select)
    agg_group_cols <- list(as.name("seqnames"), as.name("strand"), as.name("bp"))
    all_events <- group_by(all_events, !!!agg_group_cols)
    all_events <- summarize(all_events, !!!list(delta = call("sum", as.name("delta"))), .groups = "drop")

    # Compute cumulative coverage using window function
    all_events <- group_by(all_events, !!!group_cols)
    all_events <- window_order(all_events, !!as.name("bp"))
    all_events <- mutate(all_events, !!!list(
        coverage = call("cumsum", as.name("delta")),
        next_bp = call("lead", as.name("bp"))
    ))
    all_events <- ungroup(all_events)

    # Create intervals: [bp, next_bp - 1] where coverage > 0
    # Filter out: last position in group (next_bp is NULL) and zero coverage
    result <- filter(all_events, !!!list(
        call("!", call("is.na", as.name("next_bp"))),
        call(">", as.name("coverage"), 0L)
    ))

    result <- mutate(result, !!!list(
        start = as.name("bp"),
        end = call("-", as.name("next_bp"), 1L)
    ))

    result <- select(result, !!!list(
        seqnames = as.name("seqnames"),
        start = as.name("start"),
        end = as.name("end"),
        strand = as.name("strand")
    ))

    # Compute width
    width_mutate <- list(
        width = call("+", call("-", as.name("end"), as.name("start")), 1L)
    )
    result <- mutate(result, !!!width_mutate)

    .build_DuckDBGRanges(result, seqinfo(x))
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### coverage()
###
### Per-base coverage depth per seqname. Strand is ignored, matching
### GenomicRanges::coverage() (a position's read depth does not split by
### strand). Uses the same delta-event + window-function cumsum() sweep-line
### pattern as disjoin()/gaps(), but keeps the running sum itself instead of
### thresholding it, and turns the compact per-breakpoint result (bounded by
### the number of ranges, never by genome length) into a run-length encoding.
###

# Reconstruct a SimpleRleList from coverage()'s compact per-seqname breakpoint
# table (columns: seqnames, bp, depth; one row per position where the summed
# delta is non-zero-or-not, sorted by bp within seqname). By construction the
# last breakpoint for each seqname always has depth 0 (every start event has a
# matching end event), so it is used only to close the final run, never
# emitted itself; a leading zero run is added when the first breakpoint is
# after position 1. `width` is a named-by-seqlevel vector (NA entries mean
# "natural extent": stop exactly at the last covered position). `int_values`
# controls whether runs are stored as integer or numeric, matching
# GenomicRanges::coverage()'s own contract (integer unless a non-integer
# 'weight' is used) -- DuckDB's SUM()/cumsum() always return a double
# regardless of the input type, so this is not just cosmetic.
#' @importFrom IRanges RleList
#' @importFrom S4Vectors Rle window
.breakpoints_to_rlelist <- function(breakpoints, seqlevels, width, int_values) {
    zero <- if (int_values) 0L else 0
    rles <- lapply(seqlevels, function(sn) {
        w <- width[[sn]]
        rows <- breakpoints[breakpoints$seqnames == sn, , drop = FALSE]
        if (nrow(rows) == 0L)
            return(Rle(zero, if (is.na(w)) 0L else w))

        bp <- rows$bp
        depth <- rows$depth
        if (int_values) depth <- as.integer(depth)
        n <- length(bp)

        # bp is guaranteed >= 1 by the clipping done in .coverage_events_tbl().
        values <- depth[-n]
        lengths <- diff(bp)
        if (bp[1L] > 1L) {
            values <- c(zero, values)
            lengths <- c(bp[1L] - 1L, lengths)
        }
        rle <- Rle(values = values, lengths = lengths)

        if (!is.na(w)) {
            if (length(rle) < w) {
                rle <- c(rle, Rle(zero, w - length(rle)))
            } else if (length(rle) > w) {
                rle <- window(rle, start = 1L, end = w)
            }
        }
        rle
    })
    names(rles) <- seqlevels
    RleList(rles, compress = FALSE)
}

# Build the lazy per-(seqname, breakpoint) running-depth tbl for coverage(),
# without collecting it -- exposed separately so tests can inspect its query
# plan the same way .overlap_join_tbl() does for findOverlaps(). Ranges are
# clipped to positions >= 1 after 'shift' is applied (matching
# GenomicRanges::coverage(), which silently drops the portion of a shifted
# range that falls before position 1, rather than erroring): a range that
# lands entirely before 1 is dropped, and one that straddles 1 has its start
# event clipped up to 1.
.coverage_events_tbl <- function(x, x_seqlevels, shift, weight) {
    frame <- x@frame
    conn <- tblconn(frame)
    db_conn <- dbconn(frame)

    shift_df <- data.frame(seqnames = x_seqlevels, `__shift__` = shift,
                           stringsAsFactors = FALSE, check.names = FALSE)
    shift_tbl <- copy_to(db_conn, shift_df,
                         name = .tempTableName("coverage_shift_"),
                         temporary = TRUE, overwrite = TRUE)

    conn <- inner_join(conn, shift_tbl, by = "seqnames")

    # Drop ranges that land entirely before position 1 after shifting.
    conn <- filter(conn, !!!list(
        call(">=", call("+", as.name("end"), as.name("__shift__")), 1L)
    ))

    # Start events: +weight at max(start + shift, 1); end events: -weight at
    # (end + shift + 1).
    start_events <- mutate(conn, !!!list(
        bp = call("greatest", call("+", as.name("start"), as.name("__shift__")), 1L)
    ))
    start_events <- select(start_events, !!!list(
        seqnames = as.name("seqnames"),
        bp = as.name("bp")
    ))
    start_events <- mutate(start_events, !!!list(delta = weight))

    end_events <- mutate(conn, !!!list(
        bp = call("+", call("+", as.name("end"), as.name("__shift__")), 1L)
    ))
    end_events <- select(end_events, !!!list(
        seqnames = as.name("seqnames"),
        bp = as.name("bp")
    ))
    end_events <- mutate(end_events, !!!list(delta = -weight))

    all_events <- union_all(start_events, end_events)

    agg_group_cols <- list(as.name("seqnames"), as.name("bp"))
    all_events <- group_by(all_events, !!!agg_group_cols)
    all_events <- summarize(all_events,
        !!!list(delta = call("sum", as.name("delta"), na.rm = TRUE)),
        .groups = "drop")

    all_events <- group_by(all_events, !!!list(as.name("seqnames")))
    all_events <- window_order(all_events, !!as.name("bp"))
    all_events <- mutate(all_events,
        !!!list(depth = call("cumsum", as.name("delta"))))
    all_events <- ungroup(all_events)

    arrange(all_events, !!!list(as.name("seqnames"), as.name("bp")))
}

#' @export
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange collect copy_to filter group_by inner_join mutate
#' @importFrom dplyr select summarize ungroup union_all
#' @importFrom DuckDBDataFrame dbconn tblconn
#' @importFrom IRanges coverage
#' @importFrom S4Vectors Rle
#' @importFrom Seqinfo seqlengths seqlevels
setMethod("coverage", "DuckDBGRanges",
function(x, shift = 0L, width = NULL, weight = 1L,
         method = c("auto", "sort", "hash"), ...)
{
    if (!is.numeric(weight) || length(weight) != 1L || is.na(weight))
        stop("'weight' must be a single number for DuckDBGRanges ",
             "(a per-range or mcols-column 'weight' is not supported)")
    int_values <- is.integer(weight)

    x_seqlevels <- seqlevels(x)
    x_seqlengths <- seqlengths(x)

    shift <- as.integer(.recycle_per_seqlevel(shift, x_seqlevels))
    width <- if (is.null(width)) x_seqlengths
             else as.integer(.recycle_per_seqlevel(width, x_seqlevels))
    names(width) <- x_seqlevels

    if (length(x) == 0L) {
        zero <- if (int_values) 0L else 0
        rles <- lapply(width, function(w) Rle(zero, if (is.na(w)) 0L else w))
        names(rles) <- x_seqlevels
        return(RleList(rles, compress = FALSE))
    }

    all_events <- .coverage_events_tbl(x, x_seqlevels, shift, weight)

    breakpoints <- collect(select(all_events, !!!list(
        seqnames = as.name("seqnames"),
        bp = as.name("bp"),
        depth = as.name("depth")
    )))

    .breakpoints_to_rlelist(breakpoints, x_seqlevels, width, int_values)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Set operations: union(), intersect(), setdiff()
###
### These methods combine two DuckDBGRanges objects using SQL operations.
###

#' @export
#' @importClassesFrom DuckDBDataFrame DuckDBDataFrame
#' @importFrom DuckDBDataFrame set_row_number tblconn
#' @importFrom dplyr union_all
#' @importFrom S4Vectors new2
setMethod("union", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    # Union is simply: reduce(c(x, y), drop.empty.ranges=TRUE)
    # The two lazy queries are combined and reduced, with no object built between

    frame_x <- x@frame
    frame_y <- y@frame
    conn_x <- tblconn(frame_x)
    conn_y <- tblconn(frame_y)

    if (ignore.strand) {
        strand_mutate <- list(strand = "*")
        conn_x <- mutate(conn_x, !!!strand_mutate)
        conn_y <- mutate(conn_y, !!!strand_mutate)
    }

    # Select only the core columns from both
    core_cols <- lapply(c("seqnames", "start", "end", "strand"), as.name)
    conn_x <- select(conn_x, !!!core_cols)
    conn_y <- select(conn_y, !!!core_cols)

    # Combine using union_all
    combined <- union_all(conn_x, conn_y)

    # Reduce the ranges of both to merge the ones that overlap or touch, and build
    # the result once
    combined <- .reduce_conn(combined, drop.empty.ranges = TRUE, ignore.strand = ignore.strand)
    .build_DuckDBGRanges(combined, merge(seqinfo(x), seqinfo(y)))
})

#' @export
setMethod("union", c("DuckDBGRanges", "GRanges"),
function(x, y, ignore.strand = FALSE)
{
    y_ddb <- .granges_to_duckdb(y, x)
    union(x, y_ddb, ignore.strand = ignore.strand)
})

#' @export
setMethod("union", c("GRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    x_ddb <- .granges_to_duckdb(x, y)
    union(x_ddb, y, ignore.strand = ignore.strand)
})

# The overlapping pairs of two reduced lazy queries as a join on seqnames (and
# strand), with the columns x_start, x_end, y_start, y_end, seqnames and strand
#' @importFrom dplyr filter inner_join mutate select
.intersect_pairs_hash <- function(conn_x, conn_y, ignore.strand) {
    conn_x <- mutate(conn_x, x_start = start, x_end = end)
    conn_x <- select(conn_x, !!!lapply(c("seqnames", "strand", "x_start", "x_end"), as.name))
    conn_y <- mutate(conn_y, y_start = start, y_end = end)
    conn_y <- select(conn_y, !!!lapply(c("seqnames", "strand", "y_start", "y_end"), as.name))
    if (ignore.strand) {
        joined <- inner_join(conn_x, conn_y, by = "seqnames")
        joined <- mutate(joined, !!!setNames(list(as.name("strand.x")), "strand"))
    } else {
        joined <- inner_join(conn_x, conn_y, by = c("seqnames", "strand"))
    }
    filter(joined, !!!list(call("<=", as.name("x_start"), as.name("y_end")),
                           call(">=", as.name("x_end"), as.name("y_start"))))
}

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dplyr arrange distinct filter group_by inner_join mutate select summarize
#' @importFrom S4Vectors new2
setMethod("intersect", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    # Intersect approach:
    # 1. Find all overlapping pairs between reduced(x) and reduced(y)
    # 2. For each overlapping pair, compute intersection: [MAX(x.start, y.start), MIN(x.end, y.end)]
    # 3. Remove duplicates with distinct()
    #
    # Note: No final reduce() is needed because:
    # - x_reduced ranges are non-overlapping with each other
    # - y_reduced ranges are non-overlapping with each other
    # - Intersections from different x ranges can't overlap (bounded by non-overlapping x ranges)
    # - Intersections from different y ranges can't overlap (bounded by non-overlapping y ranges)
    # - The only potential duplicates are exact coordinate matches, handled by distinct()

    if (length(x) == 0L)
        return(x[integer(0)])  # Return empty

    # First reduce both inputs, without their ranges of no width, as lazy queries:
    # each is used once below, and the only object built is the result
    conn_x <- .reduce_conn(.drop_empty_conn(tblconn(x@frame)), ignore.strand = ignore.strand)
    conn_y <- .reduce_conn(.drop_empty_conn(tblconn(y@frame)), ignore.strand = ignore.strand)

    # Overlapping pairs of the reduced ranges, joined as two inequalities on
    # positions shifted by a block for each sequence (and strand), which DuckDB
    # runs as an IEJoin and not as a hash join on seqnames and strand that
    # compares every range with every range of the same sequence and strand
    merged_seqinfo <- merge(seqinfo(x), seqinfo(y))
    levels <- seqlevels(merged_seqinfo)
    if (length(levels) > 500L) {
        # the blocks of that many sequences would be a temporary table that is
        # never dropped: join on seqnames and strand
        joined <- .intersect_pairs_hash(conn_x, conn_y, ignore.strand)
    } else {
        ranks <- data.frame(seqnames = levels, `__block__` = seq_along(levels) - 1L,
                            stringsAsFactors = FALSE, check.names = FALSE)
        ranks_tbl <- .small_table(conn_x, ranks, "ovlrank_")
        side <- function(conn, pre) {
            conn <- inner_join(conn, ranks_tbl, by = "seqnames")
            blk <- if (ignore.strand) '"__block__"::BIGINT' else
                "(\"__block__\"::BIGINT * 3 + CASE strand WHEN '+' THEN 0 WHEN '-' THEN 1 ELSE 2 END)"
            conn <- mutate(conn, !!!setNames(list(
                dplyr::sql(sprintf('%s * 8589934592 + "start"', blk)),
                dplyr::sql(sprintf('%s * 8589934592 + "end"', blk)),
                as.name("start"), as.name("end")), paste0(pre, c("_lo", "_hi", "_start", "_end"))))
            sel <- c(paste0(pre, c("_lo", "_hi", "_start", "_end")), if (pre == "x") c("seqnames", "strand"))
            select(conn, !!!lapply(sel, as.name))
        }
        joined <- inner_join(side(conn_x, "x"), side(conn_y, "y"),
                             by = .overlap_join_by("x_lo", "x_hi", "y_lo", "y_hi"))
    }

    # Compute intersection coordinates: [MAX(x_start, y_start), MIN(x_end, y_end)]
    intersect_mutate <- list(
        start = call("greatest", as.name("x_start"), as.name("y_start")),
        end = call("least", as.name("x_end"), as.name("y_end"))
    )
    joined <- mutate(joined, !!!intersect_mutate)

    # GenomicRanges clips the result to the lengths of the sequences
    joined <- .clip_conn(joined, seqlengths(merged_seqinfo))

    # Compute width
    width_mutate <- list(
        width = call("+", call("-", as.name("end"), as.name("start")), 1L)
    )
    joined <- mutate(joined, !!!width_mutate)

    # Select final columns and remove duplicates
    final_select <- lapply(c("seqnames", "start", "end", "width", "strand"), as.name)
    result <- select(joined, !!!final_select)
    result <- distinct(result)

    .build_DuckDBGRanges(result, merged_seqinfo)
})

#' @export
setMethod("intersect", c("DuckDBGRanges", "GRanges"),
function(x, y, ignore.strand = FALSE)
{
    y_ddb <- .granges_to_duckdb(y, x)
    intersect(x, y_ddb, ignore.strand = ignore.strand)
})

#' @export
setMethod("intersect", c("GRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    x_ddb <- .granges_to_duckdb(x, y)
    intersect(x_ddb, y, ignore.strand = ignore.strand)
})

#' @export
#' @importFrom DuckDBDataFrame tblconn
#' @importFrom dbplyr window_order
#' @importFrom dplyr arrange case_when distinct filter group_by lag left_join mutate select summarize ungroup union_all
#' @importFrom S4Vectors new2
setMethod("setdiff", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    if (length(x) == 0L)
        return(x)

    .build_DuckDBGRanges(.setdiff_conn(x, y, ignore.strand),
                         merge(seqinfo(x), seqinfo(y)))
})

# The events of one source of a sweep over the ranges of a sequence and strand:
# +1 where a range starts and -1 where it ends, one row for each, from ONE scan
# of the source (a cross join with two rows gives both events). The ranges of no
# width are left out. 'clip' is the SQL of a table of the sequence lengths
# (seqnames, L): the ranges of the source are clipped to [1, L], and those that
# fall wholly outside are dropped. Returns the SQL, with the column 'dx' or 'dy'
# holding the change of the count of the source.
#' @importFrom dbplyr sql_render
#' @importFrom dplyr select
.sweep_events <- function(conn, source = c("x", "y"), ignore.strand = FALSE,
                          clip = FALSE) {
    source <- match.arg(source)
    sql <- as.character(sql_render(select(conn, !!!lapply(c("seqnames", "strand", "start", "end"),
                                                           as.name))))
    strand <- if (ignore.strand) "'*'" else "t.strand"
    if (clip) {
        lo <- 'GREATEST(t."start", 1)'
        hi <- 'LEAST(t."end", COALESCE(b.L, t."end"))'
        from <- sprintf("(%s) t LEFT JOIN bnd b ON t.seqnames = b.seqnames", sql)
    } else {
        lo <- 't."start"'
        hi <- 't."end"'
        from <- sprintf("(%s) t", sql)
    }
    delta <- if (source == "x") c("1 - 2 * k.k", "0") else c("0", "1 - 2 * k.k")
    sprintf(paste0("SELECT t.seqnames AS seqnames, %s AS strand, ",
                   "CASE k.k WHEN 0 THEN %s ELSE %s + 1 END AS bp, %s AS dx, %s AS dy ",
                   "FROM %s CROSS JOIN (VALUES (0), (1)) k(k) WHERE %s <= %s"),
            strand, lo, hi, delta[1L], delta[2L], from, lo, hi)
}

# The lazy query of setdiff(x, y): the parts of the ranges of x that no range of
# y covers, clipped to the lengths of the sequences that are known. It is a sweep
# over the starts and ends of both: the count of x ranges and of y ranges that
# cover each position, per sequence and strand, changes only at a start or an end,
# and the result is the runs where x is covered and y is not. Each of x and y is
# read once, and no step builds an object, so the whole is one query of three
# levels where a join of every x range with every y range took O(n_x * n_y).
#' @importFrom DBI dbQuoteString
#' @importFrom DuckDBDataFrame dbconn tblconn
#' @importFrom dplyr sql tbl
#' @importFrom Seqinfo seqlengths
.setdiff_conn <- function(x, y, ignore.strand = FALSE) {
    con <- dbconn(x@frame)
    lengths <- seqlengths(merge(seqinfo(x), seqinfo(y)))
    known <- !is.na(lengths)
    bounds <- if (any(known)) {
        sprintf("SELECT * FROM (VALUES %s) v(seqnames, L)",
                paste(sprintf("(%s, %d)", dbQuoteString(con, names(lengths)[known]),
                              as.integer(lengths[known])), collapse = ", "))
    } else {
        "SELECT CAST(NULL AS VARCHAR) AS seqnames, CAST(NULL AS INTEGER) AS L WHERE false"
    }
    ex <- .sweep_events(tblconn(x@frame), "x", ignore.strand, clip = TRUE)
    ey <- .sweep_events(tblconn(y@frame), "y", ignore.strand)
    query <- sprintf(paste0(
        'WITH bnd AS (%s), ev AS (%s UNION ALL %s), ',
        'agg AS (SELECT seqnames, strand, bp, SUM(dx) AS dx, SUM(dy) AS dy, ',
        'SUM(SUM(dx)) OVER w AS cx, SUM(SUM(dy)) OVER w AS cy ',
        'FROM ev GROUP BY seqnames, strand, bp ',
        'WINDOW w AS (PARTITION BY seqnames, strand ORDER BY bp)) ',
        'SELECT seqnames, strand, bp AS "start", ',
        'LEAD(bp) OVER (PARTITION BY seqnames, strand ORDER BY bp) - 1 AS "end", ',
        'LEAD(bp) OVER (PARTITION BY seqnames, strand ORDER BY bp) - bp AS width ',
        'FROM agg ',
        'WHERE (cx > 0 AND cy = 0) <> (cx - dx > 0 AND cy - dy = 0) ',
        'QUALIFY cx > 0 AND cy = 0'),
        bounds, ex, ey)
    tbl(con, sql(query))
}

#' @export
setMethod("setdiff", c("DuckDBGRanges", "GRanges"),
function(x, y, ignore.strand = FALSE)
{
    y_ddb <- .granges_to_duckdb(y, x)
    setdiff(x, y_ddb, ignore.strand = ignore.strand)
})

#' @export
setMethod("setdiff", c("GRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE)
{
    x_ddb <- .granges_to_duckdb(x, y)
    setdiff(x_ddb, y, ignore.strand = ignore.strand)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Nearest neighbor methods
###
### precede(), follow(), nearest(), and distanceToNearest() find the
### nearest range in a subject for each query range. These methods
### return integer vectors or Hits objects, requiring data collection.
###

# Helper function to add keycol-based row indices to a connection
# This ensures row indices match the iteration order of DuckDBGRanges
#' @importFrom DuckDBDataFrame has_row_number
#' @importFrom dbplyr window_order
#' @importFrom dplyr mutate
#' @importFrom stats setNames
.add_keycol_indices <- function(conn, frame, db_conn, idx_name, prefix = "") {
    keycol_name <- names(frame@keycols)[1L]
    keycol_vals <- frame@keycols[[1L]]

    if (has_row_number(frame)) {
        rank_expr <- call("row_number", as.name(keycol_name))
        return(mutate(conn, !!!setNames(list(rank_expr), idx_name)))
    }

    # Create mapping dataframe
    mapping_df <- data.frame(
        keycol_val = keycol_vals,
        idx = seq_along(keycol_vals),
        stringsAsFactors = FALSE
    )
    names(mapping_df) <- c(keycol_name, idx_name)
    
    # Copy mapping to DuckDB
    temp_name <- .tempTableName(paste0(prefix, "_keycol_map_"))
    mapping_tbl <- copy_to(db_conn, mapping_df, temp_name, overwrite = TRUE)
    
    # Join to add the index
    joined <- inner_join(conn, mapping_tbl, by = keycol_name)
    joined
}

# Helper to return empty results for nearest neighbor methods
#' @importFrom S4Vectors Hits
.empty_nearest_result <- function(n_x, n_subj, select, select_all_value) {
    if (select == select_all_value) {
        return(Hits(nLnode = n_x, nRnode = n_subj))
    }
    if (n_x == 0L) {
        return(integer(0))
    }
    return(rep(NA_integer_, n_x))
}

### The engine of precede(), follow(), nearest() and distanceToNearest().
###
### The nearest subjects of a range are found without joining every range to
### every subject. They are found in three steps, each a join that DuckDB runs
### in sorted order:
###
###   1. nearest() only: the subjects that overlap or touch the range (gap 0), by
###      an inequality join (s.start <= x.end + 1 AND s.end >= x.start - 1). A
###      range that has some is done.
###   2. For the others, the subject that starts nearest after the range ends
###      (to its right) and the one that ends nearest before it starts (to its
###      left), by an ASOF join for each side, separately for each strand that
###      the range is compatible with. The smaller gap wins.
###   3. The subjects that tie at the winning start (right) or end (left), by an
###      equality join.
###
### Strands: '+' pairs with '+' and '*', '-' with '-' and '*', and '*' with all,
### unless ignore.strand. precede() and follow() are directional: the side that
### counts is given by the strand of the query range, or for a '*' query by that
### of the subject ('-' counts to the left for precede()), and with
### ignore.strand everything counts as '+'.

# The compatible strand pairs (strand of x, strand of the subject) and, for
# precede(), the side on which the subject counts: R, it starts after x ends;
# L, it ends before x starts. follow() takes the other side.
.strand_probes <- function(ignore.strand) {
    if (ignore.strand) {
        return(data.frame(xstr = NA_character_, sk = "", dir = "R",
                          stringsAsFactors = FALSE))
    }
    data.frame(xstr = c("+", "+", "-", "-", "*", "*", "*"),
               sk   = c("+", "*", "-", "*", "+", "*", "-"),
               dir  = c("R", "R", "L", "L", "R", "R", "L"),
               stringsAsFactors = FALSE)
}

#' @importFrom DBI dbQuoteString
.values_sql <- function(df, con) {
    lit <- function(v) if (is.na(v)) "NULL::VARCHAR" else
        as.character(dbQuoteString(con, v))
    rows <- vapply(seq_len(nrow(df)), function(i)
        paste0("(", paste(vapply(df[i, ], lit, ""), collapse = ", "), ")"), "")
    paste(rows, collapse = ", ")
}

# The nearest subjects of each range of 'x', as a data frame of x_idx, subj_idx
# and distance (nearest(): the gap between the ranges, 0 when they overlap or
# touch; precede() and follow(): the positions from the end of x to the start
# of the subject, or the reverse). mode is "nearest", "precede" or "follow".
# 'reduce' keeps one subject for each range: the "min" or the "max" index of
# those at the smallest distance, or for nearest() "base", the choice that
# GenomicRanges makes (see below); NULL keeps them all.
#
# nearest() follows GenomicRanges: a range with subjects that overlap or touch
# it has those; the others have what precede() finds, or what follow() finds
# when that is nearer, and where the two are as near as each other only what
# precede() finds. Of arbitrary choices, it takes the first of precede() and
# the last of follow(), and of those two, on a tie, the smaller index.
#' @importFrom DBI dbGetQuery
#' @importFrom DuckDBDataFrame dbconn tblconn
#' @importFrom dbplyr sql_render
.nearest_hits <- function(x, subject, mode, ignore.strand, drop.self = FALSE,
                          reduce = NULL) {
    x_frame <- x@frame
    db_conn <- dbconn(x_frame)
    x_conn <- .add_keycol_indices(tblconn(x_frame), x_frame, db_conn, "x_idx", "x")
    s_frame <- subject@frame
    s_conn <- .add_keycol_indices(tblconn(s_frame), s_frame, db_conn, "subj_idx", "subj")
    x_sql <- as.character(sql_render(x_conn))
    s_sql <- as.character(sql_render(s_conn))

    probes <- .strand_probes(ignore.strand)
    nearest <- identical(mode, "nearest")
    if (identical(mode, "follow"))
        probes$dir <- ifelse(probes$dir == "R", "L", "R")
    sk <- if (ignore.strand) "''" else "strand"
    compat <- if (ignore.strand) "TRUE" else
        "(x.xstr = '*' OR s.sstr = '*' OR x.xstr = s.sstr)"
    drop <- function(alias)
        if (drop.self) sprintf(" AND s.si <> %s.x_idx", alias) else ""

    # the sequences that the ranges are on: up to 500 of them the touching
    # subjects are found by the join of blocks below, and above that by a hash
    # join on the sequence, which is as fast where few ranges share a sequence
    sq <- if (nearest) sort(unique(c(
        dplyr::pull(dplyr::distinct(dplyr::select(tblconn(x@frame, select = FALSE), !!!as.list("seqnames")))),
        dplyr::pull(dplyr::distinct(dplyr::select(tblconn(subject@frame, select = FALSE), !!!as.list("seqnames")))))),
        method = "radix")
    step1 <- if (nearest && length(sq) > 500L) {
        paste0("d0 AS (SELECT DISTINCT xp.x_idx, s.si, 0 AS distance FROM xp JOIN s ",
               "ON s.sq = xp.sq AND s.sk = xp.sk AND s.ss <= xp.xe + 1 AND s.se >= xp.xs - 1",
               " WHERE TRUE", drop("xp"), "),\n")
    } else if (nearest) {
        # The subjects that overlap or touch a range are found by a join with
        # two inequalities and no equality. Each (sequence, strand key) pair is
        # given a block of 2^33 positions so that the pairs of two blocks never
        # match, which DuckDB runs as an IEJoin (sort and scan) where a hash
        # join on (sq, sk) compares every range with every subject of its
        # sequence. The join is run as a statement of its own into a temporary
        # table: inside the CTE chain below, DuckDB plans it as a piecewise
        # merge join, which is as slow as the hash join.
        off <- function(a) sprintf(paste0(
            "(r.r * 4 + CASE %s.sk WHEN '+' THEN 0 WHEN '-' THEN 1 WHEN '*' THEN 2 ELSE 3 END)",
            "::BIGINT * 8589934592"), a)
        d0_name <- .tempTableName("nearest_d0_")
        on.exit(DBI::dbExecute(db_conn, paste("DROP TABLE IF EXISTS", d0_name)), add = TRUE)
        d0_head <- paste0(
            "WITH x AS (SELECT x_idx, seqnames AS sq, \"start\" AS xs, \"end\" AS xe, ",
            "strand AS xstr FROM (", x_sql, ")),\n",
            "s AS (SELECT subj_idx AS si, seqnames AS sq, \"start\" AS ss, \"end\" AS se, ",
            "strand AS sstr, ", sk, " AS sk FROM (", s_sql, ")),\n",
            "p(xstr, sk, dir) AS (VALUES ", .values_sql(probes, db_conn), "),\n",
            "xp AS (SELECT x.*, p.sk, p.dir FROM x JOIN p ON p.xstr IS NULL OR p.xstr = x.xstr),\n",
            "sqr(sq, r) AS (VALUES ",
            paste(sprintf("(%s, %d)", as.character(dbQuoteString(db_conn, sq)), seq_along(sq) - 1L),
                  collapse = ", "), ")\n")
        DBI::dbExecute(db_conn, paste0(
            "CREATE TEMPORARY TABLE ", d0_name, " AS ", d0_head,
            "SELECT DISTINCT xp.x_idx, s.si, 0 AS distance FROM ",
            "(SELECT xp.*, ", off("xp"), " AS off FROM xp JOIN sqr r ON r.sq = xp.sq) xp JOIN ",
            "(SELECT s.*, ", off("s"), " AS off FROM s JOIN sqr r ON r.sq = s.sq) s ",
            "ON xp.off + xp.xs - 1 <= s.off + s.se AND xp.off + xp.xe + 1 >= s.off + s.ss",
            " WHERE TRUE", drop("xp")))
        paste0("d0 AS (SELECT x_idx, si, distance FROM ", d0_name, "),\n")
    } else {
        "d0 AS (SELECT NULL::BIGINT AS x_idx, NULL::BIGINT AS si, 0 AS distance WHERE FALSE),\n"
    }
    # a range of no width is its own candidate on its left; when it is also the
    # only one, the next nearest are missing, and those few ranges are searched
    # in full, which takes every subject at the smallest distance
    fallback <- if (drop.self) paste0(
        ",\nfb AS (SELECT x.x_idx, s.si, ",
        "greatest(s.ss - x.xe - 1, x.xs - s.se - 1, 0) AS distance ",
        "FROM x JOIN s ON x.sq = s.sq ",
        "WHERE x.xe < x.xs AND x.x_idx NOT IN (SELECT x_idx FROM main) ",
        "AND s.si <> x.x_idx AND ", compat, "),\n",
        "fbh AS (SELECT x_idx, si, distance FROM (SELECT *, ",
        "min(distance) OVER (PARTITION BY x_idx) AS m FROM fb) WHERE distance = m)") else ""
    k <- if (nearest) 1L else 0L
    # which of the sides of each candidate is precede()'s: for precede() and
    # follow() only the side of the probe is looked at, and it is always it
    sides <- function(side, cmp, col, gap) {
        keep <- if (nearest) "TRUE" else sprintf("dir = '%s'", side)
        sprintf(paste0("  SELECT xr.x_idx, xr.sq, xr.sk, '%s' AS d, (xr.dir = '%s') AS isp, ",
                       "s.%s AS v, %s AS gap\n",
                       "  FROM (SELECT * FROM xr WHERE %s) xr\n",
                       "  ASOF LEFT JOIN s ON xr.sq = s.sq AND xr.sk = s.sk AND %s"),
                side, side, col, gap, keep, cmp)
    }
    tie <- function(side, col)
        paste0("SELECT w.x_idx, s.si, w.isp, w.gap, w.gap - ", k, " AS distance FROM win w JOIN s ",
               "ON s.sq = w.sq AND s.sk = w.sk AND s.", col, " = w.v WHERE w.d = '", side, "'",
               drop("w"))

    # the winners of each kind (precede's and follow's) are chosen on their own,
    # then by the rule of the comment above
    choose <- paste0(
        "sel AS (SELECT h.* FROM hb h JOIN (SELECT x_idx, ",
        "min(gap) FILTER (WHERE isp) AS pg, min(gap) FILTER (WHERE NOT isp) AS fg ",
        "FROM hb GROUP BY x_idx) m ON h.x_idx = m.x_idx ",
        "WHERE (h.isp AND (m.fg IS NULL OR m.pg <= m.fg)) ",
        "OR (NOT h.isp AND (m.pg IS NULL OR m.fg < m.pg))),\n")
    base_pick <- paste0(
        "SELECT x_idx, CASE WHEN p IS NULL THEN f WHEN f IS NULL THEN p ",
        "WHEN pg = fg THEN least(p, f) WHEN pg < fg THEN p ELSE f END AS subj_idx, ",
        "least(coalesce(pg, fg), coalesce(fg, pg)) - ", k, " AS distance FROM (",
        "SELECT x_idx, min(si) FILTER (WHERE isp) AS p, max(si) FILTER (WHERE NOT isp) AS f, ",
        "min(gap) FILTER (WHERE isp) AS pg, min(gap) FILTER (WHERE NOT isp) AS fg ",
        "FROM hb GROUP BY x_idx)")

    sql <- paste0(
        "WITH x AS (SELECT x_idx, seqnames AS sq, \"start\" AS xs, \"end\" AS xe, ",
        "strand AS xstr FROM (", x_sql, ")),\n",
        "s AS (SELECT subj_idx AS si, seqnames AS sq, \"start\" AS ss, \"end\" AS se, ",
        "strand AS sstr, ", sk, " AS sk FROM (", s_sql, ")),\n",
        "p(xstr, sk, dir) AS (VALUES ", .values_sql(probes, db_conn), "),\n",
        "xp AS (SELECT x.*, p.sk, p.dir FROM x JOIN p ON p.xstr IS NULL OR p.xstr = x.xstr),\n",
        step1,
        "xr AS (SELECT * FROM xp WHERE x_idx NOT IN (SELECT x_idx FROM d0)),\n",
        "cand AS (\n",
        sides("R", "xr.xe < s.ss", "ss", "s.ss - xr.xe"), "\n  UNION ALL\n",
        sides("L", "xr.xs > s.se", "se", "xr.xs - s.se"), "),\n",
        "best AS (SELECT x_idx, isp, min(gap) AS g FROM cand WHERE v IS NOT NULL GROUP BY x_idx, isp),\n",
        "win AS (SELECT DISTINCT c.x_idx, c.sq, c.sk, c.d, c.isp, c.v, c.gap FROM cand c ",
        "JOIN best b ON c.x_idx = b.x_idx AND c.isp = b.isp AND c.gap = b.g),\n",
        "hb AS (", tie("R", "ss"), " UNION ALL ", tie("L", "se"), "),\n",
        choose,
        "main AS (SELECT x_idx, si, distance FROM d0 UNION SELECT x_idx, si, distance FROM sel)",
        fallback, ",\n",
        "final AS (SELECT * FROM main", if (drop.self) " UNION SELECT * FROM fbh" else "", ")\n",
        switch(if (is.null(reduce)) "all" else reduce,
               all = "SELECT DISTINCT x_idx, si AS subj_idx, distance FROM final ORDER BY x_idx, si",
               min = paste("SELECT x_idx, min(si) AS subj_idx, min(distance) AS distance",
                           "FROM final GROUP BY x_idx ORDER BY x_idx"),
               max = paste("SELECT x_idx, max(si) AS subj_idx, min(distance) AS distance",
                           "FROM final GROUP BY x_idx ORDER BY x_idx"),
               base = paste0("SELECT x_idx, min(subj_idx) AS subj_idx, min(distance) AS distance FROM (",
                             "SELECT x_idx, si AS subj_idx, distance FROM d0 ",
                             "UNION ALL ", base_pick,
                             if (drop.self) " UNION ALL SELECT x_idx, si, distance FROM fbh",
                             ") GROUP BY x_idx ORDER BY x_idx")))
    dbGetQuery(db_conn, sql)
}

# Results of the engine as the objects that the methods return
.nearest_vector <- function(hits, n_x) {
    out <- rep(NA_integer_, n_x)
    if (nrow(hits) > 0L)
        out[as.integer(hits$x_idx)] <- as.integer(hits$subj_idx)
    out
}

#' @importFrom S4Vectors Hits
.nearest_hits_object <- function(hits, n_x, n_subj) {
    if (nrow(hits) == 0L)
        return(Hits(nLnode = n_x, nRnode = n_subj))
    Hits(from = as.integer(hits$x_idx), to = as.integer(hits$subj_idx),
         nLnode = n_x, nRnode = n_subj)
}

# nearest(x, subject) and nearest(x), where drop.self = TRUE excludes a range
# from being its own neighbour, as base GenomicRanges' nearest(x) does
.nearest_ddb <- function(x, subject, select, ignore.strand, drop.self = FALSE) {
    n_x <- length(x)
    n_subj <- length(subject)
    if (n_x == 0L || n_subj == 0L)
        return(.empty_nearest_result(n_x, n_subj, select, "all"))
    hits <- .nearest_hits(x, subject, "nearest", ignore.strand, drop.self = drop.self,
                          reduce = if (select == "arbitrary") "base")
    if (select == "arbitrary") .nearest_vector(hits, n_x)
    else .nearest_hits_object(hits, n_x, n_subj)
}

#' @importFrom S4Vectors DataFrame Hits mcols<-
.distanceToNearest_ddb <- function(x, subject, ignore.strand, select, drop.self = FALSE) {
    n_x <- length(x)
    n_subj <- length(subject)
    empty <- function() {
        hits <- Hits(nLnode = n_x, nRnode = n_subj, sort.by.query = TRUE)
        mcols(hits) <- DataFrame(distance = integer(0))
        hits
    }
    if (n_x == 0L || n_subj == 0L)
        return(empty())
    res <- .nearest_hits(x, subject, "nearest", ignore.strand, drop.self = drop.self,
                         reduce = if (select == "arbitrary") "base")
    if (nrow(res) == 0L)
        return(empty())
    hits <- Hits(from = as.integer(res$x_idx), to = as.integer(res$subj_idx),
                 nLnode = n_x, nRnode = n_subj, sort.by.query = TRUE)
    mcols(hits) <- DataFrame(distance = as.integer(res$distance))
    hits
}

#' @export
#' @importFrom IRanges precede
#' @importFrom dplyr mutate filter select arrange group_by summarize collect left_join inner_join copy_to distinct ungroup if_else
#' @importFrom S4Vectors isTRUEorFALSE
setMethod("precede", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, subject, select = c("first", "all"), ignore.strand = FALSE)
{
    select <- match.arg(select)
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")
    n_x <- length(x)
    n_subj <- length(subject)
    if (n_x == 0L || n_subj == 0L)
        return(.empty_nearest_result(n_x, n_subj, select, "all"))
    # Subjects that tie at the nearest start are all returned by select = "all"
    # and the one of the smallest index by "first", as base does
    hits <- .nearest_hits(x, subject, "precede", ignore.strand,
                          reduce = if (select == "first") "min")
    if (select == "first") .nearest_vector(hits, n_x)
    else .nearest_hits_object(hits, n_x, n_subj)
})

#' @export
setMethod("precede", c("DuckDBGRanges", "missing"),
function(x, subject, select = c("first", "all"), ignore.strand = FALSE)
{
    precede(x, x, select = select, ignore.strand = ignore.strand)
})

#' @export
setMethod("precede", c("DuckDBGRanges", "GRanges"),
function(x, subject, select = c("first", "all"), ignore.strand = FALSE)
{
    subject_ddb <- .granges_to_duckdb(subject, x)
    precede(x, subject_ddb, select = select, ignore.strand = ignore.strand)
})

#' @export
setMethod("precede", c("GRanges", "DuckDBGRanges"),
function(x, subject, select = c("first", "all"), ignore.strand = FALSE)
{
    x_ddb <- .granges_to_duckdb(x, subject)
    precede(x_ddb, subject, select = select, ignore.strand = ignore.strand)
})

#' @export
#' @importFrom IRanges follow
#' @importFrom dplyr mutate filter select arrange group_by summarize collect left_join inner_join copy_to distinct ungroup desc if_else
#' @importFrom S4Vectors isTRUEorFALSE
setMethod("follow", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, subject, select = c("last", "all"), ignore.strand = FALSE)
{
    select <- match.arg(select)
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")
    n_x <- length(x)
    n_subj <- length(subject)
    if (n_x == 0L || n_subj == 0L)
        return(.empty_nearest_result(n_x, n_subj, select, "all"))
    hits <- .nearest_hits(x, subject, "follow", ignore.strand,
                          reduce = if (select == "last") "max")
    if (select == "last") .nearest_vector(hits, n_x)
    else .nearest_hits_object(hits, n_x, n_subj)
})

#' @export
setMethod("follow", c("DuckDBGRanges", "missing"),
function(x, subject, select = c("last", "all"), ignore.strand = FALSE)
{
    follow(x, x, select = select, ignore.strand = ignore.strand)
})

#' @export
setMethod("follow", c("DuckDBGRanges", "GRanges"),
function(x, subject, select = c("last", "all"), ignore.strand = FALSE)
{
    subject_ddb <- .granges_to_duckdb(subject, x)
    follow(x, subject_ddb, select = select, ignore.strand = ignore.strand)
})

#' @export
setMethod("follow", c("GRanges", "DuckDBGRanges"),
function(x, subject, select = c("last", "all"), ignore.strand = FALSE)
{
    x_ddb <- .granges_to_duckdb(x, subject)
    follow(x_ddb, subject, select = select, ignore.strand = ignore.strand)
})

#' @export
#' @importFrom IRanges nearest
#' @importFrom dplyr mutate filter select arrange group_by summarize collect left_join inner_join copy_to distinct ungroup
#' @importFrom S4Vectors isTRUEorFALSE
setMethod("nearest", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, subject, select = c("arbitrary", "all"), ignore.strand = FALSE)
{
    select <- match.arg(select)
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")
    # An explicit subject keeps self-matches (matches base GenomicRanges).
    .nearest_ddb(x, subject, select, ignore.strand, drop.self = FALSE)
})

#' @export
setMethod("nearest", c("DuckDBGRanges", "missing"),
function(x, subject, select = c("arbitrary", "all"), ignore.strand = FALSE)
{
    select <- match.arg(select)
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")
    # No subject: a range is never its own nearest neighbour (base uses
    # drop.self=TRUE for nearest(x, missing)).
    .nearest_ddb(x, x, select, ignore.strand, drop.self = TRUE)
})

#' @export
setMethod("nearest", c("DuckDBGRanges", "GRanges"),
function(x, subject, select = c("arbitrary", "all"), ignore.strand = FALSE)
{
    subject_ddb <- .granges_to_duckdb(subject, x)
    nearest(x, subject_ddb, select = select, ignore.strand = ignore.strand)
})

#' @export
setMethod("nearest", c("GRanges", "DuckDBGRanges"),
function(x, subject, select = c("arbitrary", "all"), ignore.strand = FALSE)
{
    x_ddb <- .granges_to_duckdb(x, subject)
    nearest(x_ddb, subject, select = select, ignore.strand = ignore.strand)
})

#' @export
#' @importFrom IRanges distanceToNearest
#' @importFrom dplyr mutate filter select arrange group_by summarize collect left_join inner_join copy_to distinct ungroup
#' @importFrom S4Vectors DataFrame Hits isTRUEorFALSE mcols<-
setMethod("distanceToNearest", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, subject, ignore.strand = FALSE, select = c("arbitrary", "all"))
{
    select <- match.arg(select)
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")
    # An explicit subject keeps self-matches (matches base GenomicRanges).
    .distanceToNearest_ddb(x, subject, ignore.strand, select, drop.self = FALSE)
})

#' @export
setMethod("distanceToNearest", c("DuckDBGRanges", "missing"),
function(x, subject, ignore.strand = FALSE, select = c("arbitrary", "all"))
{
    select <- match.arg(select)
    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")
    # No subject: exclude self-hits (base uses drop.self=TRUE for x alone).
    .distanceToNearest_ddb(x, x, ignore.strand, select, drop.self = TRUE)
})

#' @export
setMethod("distanceToNearest", c("DuckDBGRanges", "GRanges"),
function(x, subject, ignore.strand = FALSE, select = c("arbitrary", "all"))
{
    subject_ddb <- .granges_to_duckdb(subject, x)
    distanceToNearest(x, subject_ddb, ignore.strand = ignore.strand, select = select)
})

#' @export
setMethod("distanceToNearest", c("GRanges", "DuckDBGRanges"),
function(x, subject, ignore.strand = FALSE, select = c("arbitrary", "all"))
{
    x_ddb <- .granges_to_duckdb(x, subject)
    distanceToNearest(x_ddb, subject, ignore.strand = ignore.strand, select = select)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### Tiling methods
###
### tile() and slidingWindows() divide ranges into sub-ranges.
### These return GRangesList objects since they create multiple output
### ranges per input range.
###

#' @export
#' @importFrom IRanges tile
#' @importFrom GenomicRanges GRangesList GRanges
#' @importFrom S4Vectors isTRUEorFALSE isSingleNumber
setMethod("tile", "DuckDBGRanges",
function(x, n, width)
{
    if (length(x) == 0L)
        return(GRangesList())
    
    # Validate arguments
    has_n <- !missing(n) && !is.null(n)
    has_width <- !missing(width) && !is.null(width)
    
    if (!has_n && !has_width)
        stop("either 'n' or 'width' must be specified")
    if (has_n && has_width)
        stop("only one of 'n' or 'width' can be specified")
    
    if (has_n) {
        if (!isSingleNumber(n) || n < 1)
            stop("'n' must be a single positive integer")
        n <- as.integer(n)
    }
    if (has_width) {
        if (!isSingleNumber(width) || width < 1)
            stop("'width' must be a single positive integer")
        width <- as.integer(width)
    }
    
    # For DuckDBGRanges, materialize and use GRanges tile implementation
    # This is a pragmatic approach since tile creates a 1-to-many relationship
    # that would require complex SQL generation
    gr <- as(x, "GRanges")
    if (has_n) {
        tile(gr, n = n)
    } else {
        tile(gr, width = width)
    }
})

#' @export
#' @importFrom IRanges slidingWindows
#' @importFrom GenomicRanges GRangesList GRanges
#' @importFrom S4Vectors isSingleNumber
setMethod("slidingWindows", "DuckDBGRanges",
function(x, width, step = 1L)
{
    if (length(x) == 0L)
        return(GRangesList())
    
    # Validate arguments
    if (!isSingleNumber(width) || width < 1)
        stop("'width' must be a single positive integer")
    if (!isSingleNumber(step) || step < 1)
        stop("'step' must be a single positive integer")
    
    width <- as.integer(width)
    step <- as.integer(step)
    
    # For DuckDBGRanges, materialize and use GRanges implementation
    # This creates a 1-to-many relationship best handled by GRanges
    gr <- as(x, "GRanges")
    slidingWindows(gr, width = width, step = step)
})

### - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
### pgap method
###
### pgap() computes pairwise gaps between ranges.
###

#' @export
#' @importFrom DuckDBDataFrame dbconn has_row_number tblconn
#' @importFrom IRanges pgap
#' @importFrom S4Vectors isTRUEorFALSE
#' @importFrom dplyr inner_join mutate pull select summarize
setMethod("pgap", c("DuckDBGRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE, ...)
{
    if (length(x) != length(y))
        stop("'x' and 'y' must have the same length")

    if (!isTRUEorFALSE(ignore.strand))
        stop("'ignore.strand' must be TRUE or FALSE")

    if (length(x) == 0L)
        return(x)

    if (has_row_number(x@frame) || has_row_number(y@frame))
        stop("pgap() requires 'x' and 'y' to have an explicit keycol; ",
             "row-number-keyed DuckDBGRanges are not supported")

    x_frame <- x@frame
    x_conn <- tblconn(x_frame)
    db_conn <- dbconn(x_frame)

    y_frame <- y@frame
    y_conn <- tblconn(y_frame)

    x_conn <- .add_keycol_indices(x_conn, x_frame, db_conn, "__row_idx__", "pgap_x")
    y_conn <- .add_keycol_indices(y_conn, y_frame, db_conn, "__row_idx__", "pgap_y")
    y_select_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "start", "end", "strand"), as.name),
        c("__row_idx__", "y_seqnames", "y_start", "y_end", "y_strand"))
    y_conn <- select(y_conn, !!!y_select_list)

    joined <- inner_join(x_conn, y_conn, by = "__row_idx__", copy = TRUE)

    # pgap()'s gap formula (matching IRanges:::pgap,IntegerRanges,IntegerRanges):
    # new_start = min(end(x), end(y)) + 1; the naive gap end, max(start(x),
    # start(y)) - 1, is clamped up to (new_start - 1) so an overlapping or
    # adjacent pair collapses to a zero-width range at the boundary instead of
    # a negative-width one.
    new_start_expr <- call("+", call("least", as.name("end"), as.name("y_end")), 1L)
    naive_end_expr <- call("-", call("greatest", as.name("start"), as.name("y_start")), 1L)
    new_end_expr <- call("greatest", naive_end_expr,
                         call("least", as.name("end"), as.name("y_end")))

    # pgap() requires x[i]/y[i] to have compatible seqnames (equal) and, unless
    # ignore.strand, compatible strand ('*' matches any strand). The strand
    # sub-expression is wrapped in an explicit call("(", .) because dbplyr's
    # SQL translation does not parenthesize a '|' operand of '&' on its own,
    # which would otherwise silently change AND/OR precedence in the rendered
    # SQL (verified against dbplyr::sql_render()).
    compat_expr <- call("==", as.name("seqnames"), as.name("y_seqnames"))
    if (!ignore.strand) {
        strand_ok <- call("(", call("|",
            call("|", call("==", as.name("strand"), "*"),
                     call("==", as.name("y_strand"), "*")),
            call("==", as.name("strand"), as.name("y_strand"))))
        compat_expr <- call("&", compat_expr, strand_ok)
    }

    coord_mutate <- list(new_start = new_start_expr, new_end = new_end_expr,
                         compatible = compat_expr)
    joined <- mutate(joined, !!!coord_mutate)

    n_bad_expr <- call("sum", call("as.integer", call("!", as.name("compatible"))), na.rm = TRUE)
    n_bad <- pull(summarize(joined, !!!setNames(list(n_bad_expr), "n_bad")))
    if (isTRUE(n_bad > 0L))
        stop("'x' and 'y' elements must have compatible 'seqnames' and 'strand' values")

    new_width_expr <- call("+", call("-", as.name("new_end"), as.name("new_start")), 1L)
    joined <- mutate(joined, new_width = !!new_width_expr)

    # Retain .row_idx so the result can be ordered to match the original
    # x[i]/y[i] pairing; .build_DuckDBGRanges()'s datacols expression below
    # doesn't name it, so it never becomes a visible column of the result.
    select_rename_list <- setNames(
        lapply(c("__row_idx__", "seqnames", "strand", "new_start", "new_end", "new_width"), as.name),
        c("__row_idx__", "seqnames", "strand", "start", "end", "width"))
    joined <- select(joined, !!!select_rename_list)

    # pgap() is positional (result[i] is the gap of x[i]/y[i]): order by the
    # pairing index rather than .build_DuckDBGRanges()'s default coordinate
    # sort, which would silently permute the result relative to x/y.
    .build_DuckDBGRanges(joined, seqinfo(x), order_by = list(as.name("__row_idx__")))
})

#' @export
setMethod("pgap", c("DuckDBGRanges", "GRanges"),
function(x, y, ignore.strand = FALSE, ...)
{
    y_ddb <- .granges_to_duckdb(y, x)
    pgap(x, y_ddb, ignore.strand = ignore.strand, ...)
})

#' @export
setMethod("pgap", c("GRanges", "DuckDBGRanges"),
function(x, y, ignore.strand = FALSE, ...)
{
    x_ddb <- .granges_to_duckdb(x, y)
    pgap(x_ddb, y, ignore.strand = ignore.strand, ...)
})
