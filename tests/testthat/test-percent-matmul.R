suppressWarnings(devtools::load_all())
library(testthat)
library(GenomicRanges)

## Skilift used to declare importFrom(gUtils, "%*%").
##
## gUtils 0.2.0 binds base::`%*%` into its namespace, setMethod's on it and then
## exports it; that makes R's implicit generic for the primitive fall back to a
## deferred default marker, so any package that imports gUtils's `%*%` sees every
## plain `x %*% y` return the symbol `__Deferred_Default_Marker__` instead of a
## product.  Inside Skilift that silently broke the matrix products in
## R/karyotype.R (`breakpoints %*% cyto`, `revents %*% cyto`).
##
## Dropping the import lets base `%*%` through.  The GRanges overlap join that
## Skilift uses elsewhere (R/highlights.R, R/filtered-events.R) still dispatches,
## because gUtils registers that method on the primitive when it loads, which it
## always does here since Skilift imports gUtils proper.

test_that('matrix multiplication in Skilift returns a product, not a marker symbol', {
    m = matrix(as.numeric(1:4), 2, 2)
    res = m %*% m
    ## the failure mode: `res` came back as quote(`__Deferred_Default_Marker__`)
    expect_false(identical(res, quote(`__Deferred_Default_Marker__`)))
    expect_true(is.matrix(res))
    expect_equal(unname(res), matrix(c(7, 10, 15, 22), 2, 2))
    ## the shape used by grl2bedpe / karyotype.R: a matrix times a data.table-style matrix
    cyto = matrix(as.numeric(c(1, 0, 0, 1)), 2, 2)
    expect_equal(unname(m %*% cyto), unname(m))
})

test_that('the GRanges %*% overlap join still dispatches', {
    gr1 = GRanges('1', IRanges(1:3 * 10, width = 20), score = 1:3)
    gr2 = GRanges('1', IRanges(c(5, 25), width = 10), name = c('a', 'b'))
    res = gr1 %*% gr2
    expect_true(is(res, 'GRanges'))
    expect_equal(length(res), 4)
    expect_true(all(c('score', 'name') %in% names(S4Vectors::mcols(res))))
})
