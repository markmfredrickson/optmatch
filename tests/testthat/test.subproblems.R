context("subproblems and subdim of a blocked distance")

## subproblemsByBlock() and subdimByBlock() are the methods as they were before
## #271, which test every entry against each block in turn. The one-pass
## methods have to give the same objects.
subproblemsByBlock <- optmatch:::subproblemsByBlock
subdimByBlock <- optmatch:::subdimByBlock

expect_same_subproblems <- function(d) {
  expect_identical(subproblems(d), subproblemsByBlock(d))
  expect_identical(subdim(d), subdimByBlock(d))
}

blockedData <- function(nblocks = 6, nt = 4, nc = 9) {
  set.seed(271)
  d <- data.frame(z = rep(rep(c(1, 0), c(nt, nc)), nblocks),
                  g = factor(rep(letters[seq_len(nblocks)], each = nt + nc)),
                  x = rnorm(nblocks * (nt + nc)))
  rownames(d) <- paste0("u", seq_len(nrow(d)))
  d[sample(nrow(d)), ]          # units of a block are not contiguous
}

test_that("one pass gives the subproblems and sizes the block by block scan gave", {
  d <- blockedData()
  em <- exactMatch(z ~ g, data = d)
  expect_is(em, "BlockedInfinitySparseMatrix")
  expect_same_subproblems(em)

  # distances inside the blocks
  within <- match_on(z ~ x, data = d, within = em)
  expect_same_subproblems(within)

  # a caliper removes entries inside the blocks
  expect_same_subproblems(within + caliper(within, 0.5))
})

test_that("blocks without entries, and blocks of one arm, are left out as before", {
  d <- blockedData()
  within <- match_on(z ~ x, data = d, within = exactMatch(z ~ g, data = d))

  # every entry of one block removed
  inb <- within@rownames[within@rows] %in% rownames(d)[d$g == "b"]
  emptied <- within
  emptied@.Data <- within@.Data[!inb]
  emptied@rows <- within@rows[!inb]
  emptied@cols <- within@cols[!inb]
  expect_false("b" %in% names(subproblems(emptied)))
  expect_same_subproblems(emptied)

  # a block with controls only
  d2 <- d[!(d$g == "c" & d$z == 1), ]
  expect_same_subproblems(match_on(z ~ x, data = d2, within = exactMatch(z ~ g, data = d2)))
})

test_that("units in no block, and entries across blocks, belong to no subproblem", {
  d <- blockedData()
  within <- match_on(z ~ x, data = d, within = exactMatch(z ~ g, data = d))

  # some units have no block
  loose <- within
  drop <- names(loose@groups) %in% c(within@rownames[1:2], within@colnames[1:3])
  loose@groups <- loose@groups[!drop]
  expect_same_subproblems(loose)

  # an entry between a treated unit of one block and a control of another
  r <- 1L
  cross <- which(within@groups[within@colnames] != within@groups[within@rownames[r]])[1]
  across <- within
  across@.Data <- c(within@.Data, 9)
  across@rows <- c(within@rows, r)
  across@cols <- c(within@cols, as.integer(cross))
  expect_same_subproblems(across)
  expect_equal(sum(vapply(subproblems(across), length, 1L)), length(within))
})

test_that("a blocked distance with no entry inside any block has no subproblems", {
  d <- blockedData()
  em <- exactMatch(z ~ g, data = d)
  none <- em
  none@.Data <- numeric(0)
  none@rows <- integer(0)
  none@cols <- integer(0)
  expect_false(subproblems(none))
  expect_identical(subproblems(none), subproblemsByBlock(none))
})

test_that("fullmatch gives the same match on a blocked distance", {
  d <- blockedData(nblocks = 8, nt = 5, nc = 12)
  within <- match_on(z ~ x, data = d, within = exactMatch(z ~ g, data = d))
  blocked <- fullmatch(within, data = d, max.controls = 3)
  # block by block on the unblocked subproblems
  parts <- subproblemsByBlock(within)
  byhand <- lapply(parts, function(p) fullmatch(p, data = d[c(rownames(p), colnames(p)), ], max.controls = 3))
  for (nm in names(parts)) {
    units <- names(byhand[[nm]])
    expect_equal(as.integer(table(blocked[units, drop = TRUE])),
                 as.integer(table(byhand[[nm]][, drop = TRUE])))
  }
})

test_that("a unit named under two blocks is in both, as before", {
  d <- blockedData()
  within <- match_on(z ~ x, data = d, within = exactMatch(z ~ g, data = d))
  twice <- within
  extra <- factor("b", levels = levels(within@groups))
  names(extra) <- names(within@groups)[within@groups == "a"][1]
  twice@groups <- unlist(list(within@groups, extra))
  expect_true(anyDuplicated(names(twice@groups)) > 0)
  ## the slower method is used, and the user is told so and how to avoid it
  expect_warning(parts <- subproblems(twice), "slower method")
  expect_warning(dims <- subdim(twice), "distinct name")
  expect_identical(parts, subproblemsByBlock(twice))
  expect_identical(dims, subdimByBlock(twice))
  ## a distance whose units are each named once is not warned about
  expect_silent(subproblems(within))
  expect_silent(subdim(within))
})
