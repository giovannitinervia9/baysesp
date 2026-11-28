#' @include generics.R
NULL

# Study data --------------------------------------------------------------------
#
# The model only needs the counts of the 3J cells of the aggregated table
# (specification, section 2.3): for every response profile t, the verified
# subjects with a positive reference result n_{t,1}, those with a negative
# result n_{t,0} and the unverified u_t. With a perfect reference standard the
# result is the disease status.
# Profiles are in binary order: profile t is in row j(t) = 1 + sum_k t_k 2^(k-1),
# so the first row is "all tests negative" and the first test varies fastest.

#' Study data
#'
#' Summarizes a study in which `K` binary tests are performed on every subject
#' and the reference standard is applied only to the verified subjects (Begg
#' and Greenes, 1983; Baker, 1995). The data are reduced, without loss of
#' information, to the counts of verified subjects with a positive and with a
#' negative reference result and of unverified subjects for each of the
#' `J = 2^K` response profiles.
#'
#' @param data A data frame. By default one row per subject; with `counts`, one
#'   row per combination of test results, verification and reference result.
#' @param tests A character vector with the names of the columns with the test
#'   results, one per test, all different. No test may be called `reference`.
#' @param reference A single string, the name of the column with the result of
#'   the reference standard (`1` positive, `0` negative). With a reference
#'   standard without errors it is the disease status. A missing value (`NA`)
#'   always means that the subject was not verified.
#' @param verified A single string, the name of the column that says whether
#'   the subject was verified (`1` verified, `0` not), or `NULL` (the default).
#'   With `NULL`, a subject is verified when its `reference` is not missing, and
#'   a message reports the number of verified subjects. When the column is
#'   given, it must not be missing, and a verified subject must have a
#'   non-missing `reference`; the `reference` of an unverified subject is
#'   ignored.
#' @param counts A single string, the name of a column with the number of
#'   subjects in each row (non-negative whole numbers), for data that are
#'   already aggregated, or `NULL` (the default) for one row per subject.
#'
#' @details Test results, verification and the reference result must be coded
#'   as `0`/`1` or as logical values, with `1` (`TRUE`) meaning a positive test,
#'   a verified subject and a positive reference result.
#'
#'   The object has the properties `@tests`, `@profiles` (a `J x K` matrix of the
#'   response profiles, in binary order: the first row has all tests negative
#'   and the first test varies fastest), `@n_positive`, `@n_negative` and
#'   `@n_unverified` (counts for each profile of verified subjects with a
#'   positive and a negative reference result, and of unverified subjects), and
#'   the read-only `@never_verified` (profiles without any verified subject)
#'   and `@complete_verification` (`TRUE` when every subject is verified).
#'   `as.data.frame()` returns the aggregated table.
#'
#' @return An object of class `baysesp_data`.
#' @references
#' Baker, S. G. (1995). Evaluating multiple diagnostic tests with partial verification. *Biometrics*, 51(1), 330–337. \doi{10.2307/2533339}
#'
#' Begg, C. B. and Greenes, R. A. (1983). Assessment of diagnostic tests when disease verification is subject to selection bias. *Biometrics*, 39(1), 207–215. \doi{10.2307/2530820}
#' @examples
#' d <- simulate_study(n = 1000, prevalence = 0.1,
#'                     sensitivity = c(A = 0.9, B = 0.8),
#'                     specificity = c(A = 0.95, B = 0.9),
#'                     verification_prob = c(0.1, 0.8, 0.8, 1))
#' baysesp_data(d, tests = c("A", "B"), reference = "reference", verified = "verified")
#'
#' # without `verified`: a missing reference result means not verified
#' baysesp_data(d, tests = c("A", "B"), reference = "reference")
#'
#' # aggregated data
#' agg <- data.frame(T1 = c(0, 1, 0, 1, 0, 1),
#'                   V  = c(1, 1, 1, 1, 0, 0),
#'                   R  = c(0, 0, 1, 1, NA, NA),
#'                   n  = c(40, 5, 2, 30, 300, 20))
#' baysesp_data(agg, tests = "T1", reference = "R", verified = "V", counts = "n")
#' @export
baysesp_data <- S7::new_class(
  "baysesp_data",
  properties = list(
    tests = S7::class_character,
    profiles = S7::class_integer,
    n_positive = S7::class_integer,
    n_negative = S7::class_integer,
    n_unverified = S7::class_integer,
    never_verified = S7::new_property(
      S7::class_logical,
      getter = function(self) self@n_positive + self@n_negative == 0L
    ),
    complete_verification = S7::new_property(
      S7::class_logical,
      getter = function(self) all(self@n_unverified == 0L)
    )
  ),
  constructor = function(data, tests, reference, verified = NULL, counts = NULL) {
    if (!is.data.frame(data)) {
      stop("`data` must be a data frame.", call. = FALSE)
    }
    if (!is.character(tests) || length(tests) == 0L || anyDuplicated(tests)) {
      stop("`tests` must be a character vector of distinct column names.",
           call. = FALSE)
    }
    if ("reference" %in% tests) {
      stop("No test may be called `reference`: the name is reserved for the ",
           "reference standard.", call. = FALSE)
    }
    is_name <- function(x) is.character(x) && length(x) == 1L && !is.na(x)
    if (!is_name(reference)) {
      stop("`reference` must be a single column name.", call. = FALSE)
    }
    for (x in list(list(verified, "verified"), list(counts, "counts"))) {
      if (!is.null(x[[1]]) && !is_name(x[[1]])) {
        stop("`", x[[2]], "` must be a single column name or NULL.", call. = FALSE)
      }
    }
    columns <- c(tests, reference, verified, counts)
    missing_columns <- setdiff(columns, names(data))
    if (length(missing_columns) > 0L) {
      stop("Columns not found in `data`: ",
           paste0("`", missing_columns, "`", collapse = ", "), ".", call. = FALSE)
    }

    test_values <- vapply(tests, function(k) as_binary(data[[k]], k), integer(nrow(data)))
    test_values <- matrix(test_values, nrow = nrow(data))
    if (anyNA(test_values)) {
      stop("Test results must not be missing.", call. = FALSE)
    }
    if (is.null(verified)) {
      d <- as_binary(data[[reference]], reference)
      v <- as.integer(!is.na(d))
    } else {
      v <- as_binary(data[[verified]], verified)
      if (anyNA(v)) {
        stop("`", verified, "` must not be missing.", call. = FALSE)
      }
      # the reference of an unverified subject is ignored, whatever its value
      d <- rep(NA_integer_, length(v))
      d[v == 1L] <- as_binary(data[[reference]][v == 1L], reference)
      if (anyNA(d[v == 1L])) {
        stop("`", reference, "` must not be missing for verified subjects.", call. = FALSE)
      }
    }

    if (is.null(counts)) {
      w <- rep(1, nrow(data))
    } else {
      w <- data[[counts]]
      if (!is.numeric(w) || anyNA(w) || any(!is.finite(w)) || any(w < 0) ||
          any(w != round(w))) {
        stop("`", counts, "` must contain non-negative whole numbers.", call. = FALSE)
      }
    }

    K <- length(tests)
    J <- 2L^K
    profile <- 1L + drop(test_values %*% 2L^(seq_len(K) - 1L))
    # cell: 1 = verified positive, 2 = verified negative, 3 = unverified
    cell <- ifelse(v == 0L, 3L, ifelse(d == 1L, 1L, 2L))
    table <- stats::xtabs(w ~ factor(profile, levels = seq_len(J)) +
                            factor(cell, levels = 1:3))
    if (any(table > .Machine$integer.max)) {
      stop("The counts of a cell exceed the largest integer of R.", call. = FALSE)
    }

    profiles <- as.matrix(expand.grid(rep(list(0:1), K)))
    dimnames(profiles) <- list(NULL, tests)

    out <- S7::new_object(
      S7::S7_object(),
      tests = tests,
      profiles = profiles,
      n_positive = as.integer(table[, 1]),
      n_negative = as.integer(table[, 2]),
      n_unverified = as.integer(table[, 3])
    )
    if (is.null(verified)) {
      message("verified subjects (reference not NA): ",
              sum(out@n_positive + out@n_negative))
    }
    out
  },
  validator = function(self) {
    J <- as.integer(2^length(self@tests))
    n <- list(self@n_positive, self@n_negative, self@n_unverified)
    if (!identical(dim(self@profiles), c(J, length(self@tests)))) {
      "@profiles must be a 2^K x K matrix"
    } else if (any(lengths(n) != J)) {
      "the counts must have one value per profile"
    } else if (anyNA(unlist(n)) || any(unlist(n) < 0L)) {
      "the counts must be non-negative"
    } else if (sum(self@n_positive + self@n_negative) == 0L) {
      "at least one subject must be verified"
    } else if ("reference" %in% self@tests) {
      "no test may be called `reference`"
    }
  }
)

# Converts 0/1 or logical values to integer, keeping NA; anything else is an error.
as_binary <- function(x, name) {
  if (is.logical(x)) {
    return(as.integer(x))
  }
  if (!is.numeric(x) || !all(x %in% c(0, 1, NA))) {
    stop("`", name, "` must be coded as 0/1 or as logical values.", call. = FALSE)
  }
  as.integer(x)
}

S7::method(as.data.frame, baysesp_data) <- function(x, ...) {
  data.frame(x@profiles, positive = x@n_positive, negative = x@n_negative,
             unverified = x@n_unverified, check.names = FALSE)
}

# Profiles written as "(0,1)".
profile_labels <- function(data) {
  paste0("(", apply(data@profiles, 1, paste, collapse = ","), ")")
}

S7::method(print_generic, baysesp_data) <- function(x, ...) {
  K <- length(x@tests)
  n_verified <- sum(x@n_positive + x@n_negative)
  never <- if (!any(x@never_verified)) "none" else
    paste(profile_labels(x)[x@never_verified], collapse = " ")
  cat("<baysesp_data> ", K, if (K == 1L) " test, " else " tests, ",
      2L^K, " profiles, ",
      sum(x@n_positive, x@n_negative, x@n_unverified), " subjects, ",
      n_verified, " verified\n",
      "never-verified profiles: ", never, "\n",
      "complete verification: ", if (x@complete_verification) "yes" else "no",
      "\n\n", sep = "")
  print(as.data.frame(x), row.names = FALSE)
  invisible(x)
}
