# Reproduce Tables 1 and 2 for the single-year simulation study.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), mustWork = TRUE))
source(file.path(script_dir, "gini_bounds.R"))
source(file.path(script_dir, "simulation_designs.R"))

write_bootstrap_input <- function(path, header, cutoff, fit_start, cap, draws) {
  con <- file(path, "wb")
  on.exit(close(con))
  writeBin(as.integer(header), con, size = 4L, endian = "little")
  writeBin(c(cutoff, fit_start, cap), con, size = 8L, endian = "little")
  for (s in draws) {
    top <- s$R == 1L
    writeBin(as.integer(sum(top)), con, size = 4L, endian = "little")
    writeBin(c(s$Y[!top], s$Y[top]), con, size = 8L, endian = "little")
  }
}

sample_intervals <- function(s, cutoff, cap, with_confidence) {
  n <- length(s$Y)
  prim <- compute_primitives_and_if(s$Y, s$R, cutoff)
  th <- prim$theta
  ci <- c(NA_real_, NA_real_)
  if (is.finite(cap)) {
    fit <- single_year_bounds_bounded(th[1L], th[2L], th[3L], cutoff, cap, th[4L], th[5L])
    mean_bounds <- c(fit$L_M_B, fit$U_M_B)
    mv_bounds <- c(fit$L_MV_B, fit$U_MV_B)
    if (with_confidence) {
      stopifnot(isTRUE(check_bounded_regularity(th, cutoff, cap)$regular))
      gradients <- endpoint_gradients_bounded(th, cutoff, cap)
      jacobian <- cbind(gradients$gL_MV_B, gradients$gU_MV_B)
    }
  } else {
    fit <- single_year_bounds(th[1L], th[2L], th[3L], cutoff, th[4L], th[5L])
    mean_bounds <- c(fit$L, fit$U_M)
    mv_bounds <- c(fit$L, fit$U_MV)
    if (with_confidence) {
      gradients <- endpoint_gradients(th, cutoff)
      jacobian <- cbind(gradients$gL, gradients$gU_MV)
    }
  }
  stopifnot(all(is.finite(c(mean_bounds, mv_bounds))), mean_bounds[1L] <= mv_bounds[1L] + 1e-12,
            mv_bounds[2L] <= mean_bounds[2L] + 1e-12, mv_bounds[1L] <= mv_bounds[2L])
  if (with_confidence) {
    se <- sqrt(apply(prim$psi %*% jacobian, 2L, var) / n)
    ci <- mv_bounds + c(-1, 1) * qnorm(0.975) * se
    stopifnot(all(is.finite(ci)), ci[1L] <= ci[2L])
  }
  c(mean_bounds, mv_bounds, ci)
}

summarize_widths <- function(intervals) {
  mean_only_width <- mean(intervals[2L, ] - intervals[1L, ])
  mean_variance_width <- mean(intervals[4L, ] - intervals[3L, ])
  lower_lift <- mean(intervals[3L, ] - intervals[1L, ])
  upper_drop <- mean(intervals[2L, ] - intervals[4L, ])
  stopifnot(mean_only_width > 0, mean_variance_width >= 0,
            abs(mean_only_width - mean_variance_width - lower_lift - upper_drop) < 1e-12)
  data.frame(Mean_ID_Width_M = mean_only_width, Mean_ID_Width_MV = mean_variance_width,
             Mean_Lower_Lift = lower_lift, Mean_Upper_Drop = upper_drop,
             Reduction_pct = 100 * (1 - mean_variance_width / mean_only_width))
}

summarize_population_widths <- function(group, half_line) {
  if (half_line) {
    truth <- group$dgp$truth
    endpoints <- c(truth$L, truth$U_M, truth$L, truth$U_MV)
  } else {
    truth <- group$dgp$tr
    endpoints <- c(truth$L_M_B, truth$U_M_B, truth$L_MV_B, truth$U_MV_B)
  }
  widths <- summarize_widths(matrix(endpoints, ncol = 1L))
  names(widths) <- c("Pop_ID_Width_M", "Pop_ID_Width_MV", "Pop_Lower_Lift",
                     "Pop_Upper_Drop", "Pop_Reduction_pct")
  widths
}

order_table_rows <- function(table) {
  distribution_order <- match(table$DGP, unique(table$DGP))
  table[order(distribution_order, table$p_pct, table$n), , drop = FALSE]
}

summarize_intervals <- function(method, type, lower, upper, true_gini, n_boot = NA_integer_) {
  valid <- is.finite(lower) & is.finite(upper)
  data.frame(Method = method, Interval = type, R_valid = sum(valid),
             Coverage = mean(valid & lower <= true_gini & true_gini <= upper, na.rm = FALSE),
             Mean_Width = if (any(valid)) mean(upper[valid] - lower[valid]) else NA_real_,
             Bootstrap_Replications = n_boot)
}

evaluate_cell <- function(group, n, cell, repetitions, bootstrap_count, half_line, executable, work) {
  tr <- group$dgp$truth
  if (half_line) {
    cutoff <- tr$c
    cap <- Inf
    fit_start <- tr$u_fixed
    true_gini <- tr$G_true
  } else {
    cutoff <- group$dgp$c_pub
    cap <- group$dgp$c_int
    fit_start <- 0
    true_gini <- group$dgp$G_true
  }

  draws <- lapply(seq_len(repetitions), function(i) group$dgp$sampler(n))
  intervals <- vapply(draws, sample_intervals, numeric(6L), cutoff = cutoff, cap = cap,
                      with_confidence = !is.null(executable))
  cell_info <- data.frame(Group_ID = group$gid, DGP = group$label, p_pct = group$p * 100,
                          n = n, R = repetitions)
  widths <- cbind(cell_info, summarize_widths(intervals), summarize_population_widths(group, half_line))
  if (is.null(executable)) return(list(widths = widths))
  bootstrap_input <- file.path(work, "sample.bin")
  bootstrap_output <- file.path(work, "bootstrap.csv")
  write_bootstrap_input(bootstrap_input, c(n, repetitions, bootstrap_count, cell, as.integer(half_line)),
                        cutoff, fit_start, cap, draws)
  result <- system2(executable, c(shQuote(bootstrap_input), shQuote(bootstrap_output)),
                    stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(result, "status"))) stop(paste(result, collapse = "\n"), call. = FALSE)
  boot <- read.csv(bootstrap_output, header = FALSE,
                   col.names = c("Replication", "Method_ID", "Lower", "Upper", "N_fits"))
  point_names <- if (half_line) c("Naive", "PCM", "Stoppa", "Pareto-MLE") else c("Naive", "PCM", "Capped Stoppa")
  stopifnot(nrow(boot) == repetitions * length(point_names),
            all(boot$N_fits >= 0 & boot$N_fits <= bootstrap_count))
  points <- lapply(seq_along(point_names), function(j) {
    draws_j <- boot[boot$Method_ID == j, ]
    stopifnot(identical(draws_j$Replication, seq_len(repetitions)),
              identical(is.finite(draws_j$Lower), draws_j$N_fits == bootstrap_count),
              identical(is.finite(draws_j$Upper), draws_j$N_fits == bootstrap_count))
    summarize_intervals(point_names[j], "Percentile Bootstrap", draws_j$Lower, draws_j$Upper,
                        true_gini, n_boot = bootstrap_count)
  })

  bounds_method <- if (half_line) "HL-MV" else "B-MV"
  bounds <- summarize_intervals(bounds_method, "Outer confidence", intervals[5L, ], intervals[6L, ], true_gini)
  list(widths = widths, coverage = cbind(cell_info, True_G = true_gini,
                                        do.call(rbind, c(list(bounds), points))))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  smoke <- "--smoke" %in% args
  bounded_only <- "--bounded-only" %in% args
  widths_only <- "--widths-only" %in% args
  repetitions <- if (smoke) 6L else 500L
  bootstrap_count <- if (smoke) 9L else 499L
  work <- exe <- NULL
  if (!widths_only) {
    compiler <- Sys.which("g++")
    if (compiler == "") stop("A g++ compiler with OpenMP support is required.")
    work <- tempfile("gini-point-bootstrap-")
    stopifnot(dir.create(work))
    work <- normalizePath(work, winslash = "/", mustWork = TRUE)
    stopifnot(dirname(work) == normalizePath(tempdir(), winslash = "/", mustWork = TRUE))
    on.exit(unlink(work, recursive = TRUE))
    local_source <- file.path(work, "bootstrap_estimators.cpp")
    stopifnot(file.copy(file.path(script_dir, "bootstrap_estimators.cpp"), local_source))
    exe <- file.path(work, if (.Platform$OS.type == "windows") "boot.exe" else "boot")
    cmd <- c("-std=c++17", "-O3", "-fopenmp", shQuote(local_source), "-o", shQuote(exe))
    status <- system2(compiler, cmd)
    if (status != 0L) stop("Could not compile the bootstrap engine.")
  }

  results_dir <- file.path(script_dir, "results")
  if (!smoke && !dir.exists(results_dir) && !dir.create(results_dir)) {
    stop("Could not create the results directory.")
  }
  cell <- 0L
  for (half in if (bounded_only) FALSE else c(TRUE, FALSE)) {
    if (!half) cell <- 18L
    # Match the original Monte Carlo streams so comparisons use the same outer samples.
    set.seed(if (half) 20261121L else 20261122L)
    groups <- if (half) single_year_hl_groups() else single_year_bd_groups()
    rows <- list()
    for (group in groups) {
      sizes <- if (smoke) group$ns[1L] else group$ns
      for (n in sizes) {
        cell <- cell + 1L
        t0 <- proc.time()[3L]
        rows[[length(rows) + 1L]] <- evaluate_cell(group, n, cell, repetitions, bootstrap_count, half, exe, work)
        cat(sprintf("%s n=%d completed in %.1f s\n", group$gid, n, proc.time()[3L] - t0))
        flush.console()
      }
    }
    table_name <- if (half) "table_1" else "table_2"
    widths <- order_table_rows(do.call(rbind, lapply(rows, function(row) row$widths)))
    if (smoke) {
      print(widths, row.names = FALSE)
    } else {
      panel_b <- widths[widths$n == 5000L, , drop = FALSE]
      write.csv(panel_b, file.path(results_dir, paste0(table_name, "_panel_b.csv")), row.names = FALSE)
    }

    if (!widths_only) {
      coverage <- order_table_rows(do.call(rbind, lapply(rows, function(row) row$coverage)))
      if (smoke) {
        print(coverage, row.names = FALSE)
      } else {
        write.csv(coverage, file.path(results_dir, paste0(table_name, "_panel_a.csv")), row.names = FALSE)
      }
    }
  }
}
if (sys.nframe() == 0L) main()
