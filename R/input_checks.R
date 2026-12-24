#' Position of each observation on a common time scale
#'
#' Numeric and Date values are placed on an equally spaced scale when every
#' step between distinct values is a multiple of the smallest one. Otherwise
#' the ordered distinct values are taken as consecutive periods.
#'
#' @param time Time variable.
#' @return Integer vector of periods.
#' @keywords internal
#' @noRd
time_index <- function(time) {
  u <- sort(unique(time))
  pos <- seq_along(u)
  if (length(u) > 1L && (is.numeric(u) || inherits(u, "Date"))) {
    d <- diff(as.numeric(u))
    k <- d / min(d)
    if (all(abs(k - round(k)) < 1e-6)) pos <- c(1, 1 + cumsum(round(k)))
  }
  pos[match(time, u)]
}


#' Check the panel structure and report gaps and missing values
#'
#' @param data Data frame.
#' @param id,time Names of the identifiers.
#' @param vars Names of the variables of the model.
#' @return NULL, invisibly.
#' @keywords internal
#' @noRd
check_panel_input <- function(data, id, time, vars) {
  if (anyNA(data[[id]]) || anyNA(data[[time]])) {
    stop("'", id, "' and '", time, "' must not contain missing values",
         call. = FALSE)
  }
  if (anyDuplicated(data[c(id, time)]) > 0L) {
    stop("Some pairs of '", id, "' and '", time, "' occur more than once",
         call. = FALSE)
  }
  for (v in unique(vars)) {
    if (!is.numeric(data[[v]]) && !is.logical(data[[v]])) {
      stop("Variable '", v, "' must be numeric", call. = FALSE)
    }
    if (any(is.infinite(data[[v]]))) {
      stop("Variable '", v, "' contains infinite values", call. = FALSE)
    }
  }

  tt <- time_index(data[[time]])
  gaps <- tapply(tt, as.character(data[[id]]), function(z) any(diff(sort(z)) > 1))
  if (any(gaps)) {
    warning(sum(gaps), " unit(s) have gaps in '", time, "'. Lags are missing ",
            "after a gap, and these rows are not used.", call. = FALSE)
  }
  n_na <- sum(!stats::complete.cases(data[unique(vars)]))
  if (n_na > 0L) {
    warning(n_na, " row(s) have missing values. They, and the rows whose lags ",
            "need them, are not used.", call. = FALSE)
  }
  invisible(NULL)
}
