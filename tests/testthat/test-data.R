# aggregated table of Example 2.1 of the specification (K = 2, N = 1000)
example_table <- function() {
  profiles <- data.frame(T1 = c(0, 1, 0, 1), T2 = c(0, 0, 1, 1))
  rbind(
    cbind(profiles, V = 1, D = 1, n = c(1, 8, 5, 30)),
    cbind(profiles, V = 1, D = 0, n = c(49, 22, 25, 15)),
    cbind(profiles, V = 0, D = NA, n = c(750, 70, 20, 5))
  )
}

test_that("baysesp_data counts the cells of aggregated data", {
  d <- baysesp_data(example_table(), tests = c("T1", "T2"), verified = "V",
                    reference = "D", counts = "n")
  expect_true(S7::S7_inherits(d, baysesp_data))
  expect_identical(d@tests, c("T1", "T2"))
  expect_identical(d@profiles,
                   matrix(c(0L, 1L, 0L, 1L, 0L, 0L, 1L, 1L), 4, 2,
                          dimnames = list(NULL, c("T1", "T2"))))
  expect_identical(d@n_positive, c(1L, 8L, 5L, 30L))
  expect_identical(d@n_negative, c(49L, 22L, 25L, 15L))
  expect_identical(d@n_unverified, c(750L, 70L, 20L, 5L))
  expect_identical(d@never_verified, rep(FALSE, 4))
})

test_that("individual and aggregated data give the same object", {
  agg <- example_table()
  ind <- agg[rep(seq_len(nrow(agg)), agg$n), c("T1", "T2", "D", "V")]
  # logical coding and a non-missing disease for unverified subjects are accepted
  ind$T2 <- ind$T2 == 1
  ind$D[ind$V == 0] <- 1
  expect_identical(
    baysesp_data(ind, tests = c("T1", "T2"), verified = "V", reference = "D"),
    baysesp_data(agg, tests = c("T1", "T2"), verified = "V", reference = "D",
                 counts = "n")
  )
})

test_that("profiles are in binary order with the first test fastest", {
  x <- data.frame(A = 1, B = 0, C = 1, V = 1, D = 1)
  d <- baysesp_data(x, tests = c("A", "B", "C"), verified = "V", reference = "D")
  expect_identical(nrow(d@profiles), 8L)
  # profile (1, 0, 1) is in row 1 + 1 + 4 = 6
  expect_identical(which(d@n_positive == 1L), 6L)
  expect_identical(unname(d@profiles[6, ]), c(1L, 0L, 1L))
  expect_identical(sum(d@never_verified), 7L)
})

test_that("a single test works", {
  x <- data.frame(T = c(0, 1, 1, 0), V = c(1, 1, 0, 0), D = c(0, 1, NA, NA))
  d <- baysesp_data(x, tests = "T", verified = "V", reference = "D")
  expect_identical(d@n_positive, c(0L, 1L))
  expect_identical(d@n_negative, c(1L, 0L))
  expect_identical(d@n_unverified, c(1L, 1L))
  expect_output(print(d), "1 test, 2 profiles, 4 subjects, 2 verified")
})

test_that("never-verified profiles are detected and printed", {
  x <- data.frame(T1 = c(1, 0, 1), T2 = c(1, 0, 0), V = c(1, 0, 1), D = c(1, NA, 0))
  d <- baysesp_data(x, tests = c("T1", "T2"), verified = "V", reference = "D")
  expect_identical(d@never_verified, c(TRUE, FALSE, TRUE, FALSE))
  expect_output(print(d), "never-verified profiles: \\(0,0\\) \\(0,1\\)")
  expect_identical(names(as.data.frame(d)),
                   c("T1", "T2", "positive", "negative", "unverified"))
  expect_output(print(d), "complete verification: no")
})

test_that("baysesp_data rejects invalid data", {
  x <- data.frame(T1 = c(0, 1), V = c(1, 0), D = c(1, NA))
  expect_error(baysesp_data(as.list(x), "T1", "D", "V"), "`data`")
  expect_error(baysesp_data(x, "T9", "D", "V"), "`T9`")
  expect_error(baysesp_data(x, c("T1", "T1"), "D", "V"), "`tests`")
  expect_error(baysesp_data(transform(x, T1 = c(0, 2)), "T1", "D", "V"), "0/1")
  expect_error(baysesp_data(transform(x, T1 = c("a", "b")), "T1", "D", "V"), "0/1")
  expect_error(baysesp_data(transform(x, T1 = c(0, NA)), "T1", "D", "V"), "missing")
  expect_error(baysesp_data(transform(x, V = c(1, NA)), "T1", "D", "V"), "missing")
  expect_error(baysesp_data(transform(x, D = c(NA, NA)), "T1", "D", "V"),
               "missing for verified")
  expect_error(baysesp_data(transform(x, V = c(0, 0)), "T1", "D", "V"),
               "at least one subject must be verified")
  expect_error(baysesp_data(transform(x, n = c(1.5, 2)), "T1", "D", "V", counts = "n"),
               "whole numbers")
  expect_error(baysesp_data(transform(x, n = c(-1, 2)), "T1", "D", "V", counts = "n"),
               "whole numbers")
})

test_that("verified is optional: a missing reference result means not verified", {
  agg <- example_table()
  with_v <- baysesp_data(agg, c("T1", "T2"), reference = "D", verified = "V", counts = "n")
  expect_message(
    without_v <- baysesp_data(agg[, -3], c("T1", "T2"), reference = "D", counts = "n"),
    "verified subjects [(]reference not NA[)]: 155"
  )
  expect_identical(without_v, with_v)
  # a given `verified` is checked against the reference
  x <- data.frame(T1 = c(0, 1), V = c(1, 1), D = c(1, NA))
  expect_error(baysesp_data(x, "T1", "D", "V"), "missing for verified")
})

test_that("complete_verification is TRUE only when every subject is verified", {
  x <- data.frame(T1 = c(0, 1, 1), D = c(0, 1, 0))
  expect_message(d <- baysesp_data(x, "T1", "D"), "3")
  expect_true(d@complete_verification)
  expect_output(print(d), "complete verification: yes")
  expect_false(baysesp_data(example_table(), c("T1", "T2"), "D", "V",
                            counts = "n")@complete_verification)
  expect_error(d@complete_verification <- FALSE)
})

test_that("no test may be called reference", {
  x <- data.frame(reference = c(0, 1), D = c(0, 1))
  expect_error(baysesp_data(x, "reference", "D"), "reserved")
})
