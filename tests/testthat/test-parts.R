test_that("parts contain finite drawing data", {
  # Two siblings, each with a spouse and one child
  x = data.frame(id = 1:8, fid = c(0, 0, 1, 0, 1, 0, 3, 5),
                 mid = c(0, 0, 2, 0, 2, 0, 4, 6), sex = rep(1:2, 4))
  p = plotPed(x, draw = FALSE)$parts

  expect_equal(nrow(p$symbols), 8L)
  expect_true(all(is.finite(unlist(p$symbols[c("x", "y", "width", "height")]))))

  # 3 spouse lines, 4 child lines, 1 sibship bar and 9 parent segments
  expect_equal(nrow(p$segments), 17L)
  expect_true(all(is.finite(unlist(p$segments[c("x0", "y0", "x1", "y1")]))))
})


test_that("hiding a founder removes the symbol and spouse line", {
  # Nuclear family with the father hidden
  x = data.frame(id = 1:4, fid = c(0, 0, 1, 1),
                 mid = c(0, 0, 2, 2), sex = c(1, 2, 1, 2))
  res = plotPed(x, hideFounders = 1, draw = FALSE)
  p = res$parts

  expect_equal(sort(p$symbols$id), c("2", "3", "4"))
  expect_lt(res$scale$usr[3], res$scale$usr[4])
  expect_true(all(is.finite(unlist(p$symbols[c("x", "y", "width", "height")]))))

  # Six remaining segments and a side label for the mother
  expect_equal(nrow(p$segments), 6L)
  expect_false(any(p$segments$type == "spouse"))
  expect_equal(p$texts$id[p$texts$type == "labelSide"], "2")
  expect_true(all(is.finite(unlist(p$segments[c("x0", "y0", "x1", "y1")]))))
})


test_that("shapes can be overridden", {
  # Trio with a child of unknown sex
  x = data.frame(id = 1:3, fid = c(0, 0, 1), mid = c(0, 0, 2), sex = c(1, 2, 0))
  a = alignPed(x)
  s = scalePed(a)
  i = match(x$id, a$nodes$id) # Return shapes in input order

  # Defaults based on sex and miscarriage status
  expect_equal(partsPed(a, s)$symbols$shape[i], c("square", "circle", "diamond"))
  expect_equal(partsPed(a, s, miscarriage = 3)$symbols$shape[i], c("square", "circle", "triangle"))

  # Scalar, recycled vector and named vector
  expect_equal(partsPed(a, s, shape = "diamond")$symbols$shape[i], rep("diamond", 3))
  expect_equal(partsPed(a, s, shape = c("circle", "square"))$symbols$shape[i], c("circle", "square", "circle"))
  p = partsPed(a, s, miscarriage = 3, shape = c("1" = "diamond", "3" = "square"))
  expect_equal(p$symbols$shape[i], c("diamond", "circle", "square"))

  expect_error(partsPed(a, s, shape = "hexagon"), "Unknown shape")
  expect_error(partsPed(a, s, shape = list(diamond = 1)), "character vector")

  # The same ID in two pedigrees receives the same shape
  p = plotPed(list(x, x), shape = c("1" = "diamond"), draw = FALSE)$parts$symbols
  expect_equal(p$shape[p$id == "1"], c("diamond", "diamond"))
})


test_that("shape overrides apply to duplicated symbols", {
  # Father with three partners, requiring at least two copies of him
  x = data.frame(id = 1:7, fid = c(0, 0, 0, 0, 1, 1, 1),
                 mid = c(0, 0, 0, 0, 2, 3, 4), sex = c(1, 2, 2, 2, 1, 1, 1))
  p = plotPed(x, shape = c("1" = "diamond"), draw = FALSE)$parts$symbols

  expect_gt(sum(p$id == "1"), 1)
  expect_equal(unique(p$shape[p$id == "1"]), "diamond")
})
