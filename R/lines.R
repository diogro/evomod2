#' Found inbred lines from a population
#'
#' Samples founders from a population and runs each set through a new life
#' cycle, usually [sib_mating()] or [selfing()], to make many inbred lines, as
#' in the classical experiments that compare the phenotypic variance of
#' inbred lines with that of an outbred base population.
#'
#' Each line starts from `size` individuals drawn at random, without
#' replacement, from `pop` (founders keep their genomes and phenotypes), and
#' inherits the model, generation count and optimum of `pop`; only the life
#' cycle changes. Each line then evolves through `regimes` with its own
#' records, which start with the founders. Every line gets its own seed, drawn
#' from R's generator after `set.seed(seed)`, so results do not depend on
#' `cores`.
#'
#' * `line_variances()`: one row per line, recorded generation and trait, with
#'   the line's trait mean (`mean_z`), phenotypic (`P`), genetic (`G`) and mean
#'   environmental (`Ve`) variances, the homozygosity of the architecture's
#'   and of the variance-control loci, and, with variance-control loci, the
#'   mean of `m`.
#' * `line_summary()`: per generation and trait, averages over lines of the
#'   within-line variances (`P_within`, `G_within`, `Ve_within`), the variance
#'   among line means (`among`), the mean homozygosities and the number of
#'   lines.
#'
#' @param pop an `evomod_population` (the base population).
#' @param lines number of lines.
#' @param size number of individuals per line in every generation.
#' @param regimes a regime or a list of regimes, see [regimes]; often
#'   [drift()] or [stabilizing()].
#' @param life_cycle the life cycle of the lines, see [life_cycles].
#' @param record_every record statistics every this many generations.
#' @param seed optional seed passed to `set.seed()` before founding.
#' @param cores number of processes for [parallel::mclapply()] (1: no
#'   parallelism; more than 1 does not work on Windows).
#' @param x an `evomod_lines` object.
#' @param ... unused.
#' @return `found_lines()`: an `evomod_lines` object, a list with `lines` (the
#'   line populations), `base` (the generation of `pop` at founding), `size`
#'   and `life_cycle`. `line_variances()` and `line_summary()`: data frames.
#' @seealso [homozygosity()], [environmental_variances()].
#' @examples
#' model <- evomod_model(additive(10, 1), mutation(0.01, 0.1), env_sd = 1, init_sd = 0.3,
#'                       environment = variance_control(5, rate = 0.01, sd = 0.1,
#'                                                      init_sd = 0.3, dominance = 0.2))
#' base <- evolve(model, stabilizing(50, omega = 5), n = 200, seed = 1)
#' lines <- found_lines(base, lines = 20, size = 10, regimes = drift(10), seed = 2)
#' line_summary(lines)
#' @export
found_lines <- function(pop, lines, size, regimes, life_cycle = sib_mating(),
                        record_every = 1, seed = NULL, cores = 1) {
  if (!inherits(pop, "evomod_population"))
    stop("`pop` must be an evomod_population", call. = FALSE)
  check_count(lines, "lines")
  check_count(size, "size")
  check_count(record_every, "record_every")
  check_count(cores, "cores")
  if (size > pop$n)
    stop("`size` (", size, ") is larger than the population (", pop$n, ")", call. = FALSE)
  if (!inherits(life_cycle, "evomod_life_cycle"))
    stop("`life_cycle` must be created with sib_mating(), selfing(), ...", call. = FALSE)
  if (life_cycle$type == "viability_selection" && size %% 2 != 0)
    stop("viability_selection() needs an even line size (half females)", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  seeds <- sample.int(.Machine$integer.max, lines)
  base <- pop
  base$model$life_cycle <- life_cycle
  base$records <- NULL
  base$regimes <- list()
  base$n <- as.integer(size)
  base$record_every <- as.integer(record_every)
  one_line <- function(i) {
    set.seed(seeds[i])
    founders <- sort(sample.int(pop$n, size))
    line <- base
    line$alleles <- pop$alleles[, , founders, drop = FALSE]
    if (!is.null(pop$x)) line$x <- pop$x[, founders, drop = FALSE]
    if (!is.null(pop$z)) line$z <- pop$z[, founders, drop = FALSE]
    run_regimes(line, regimes, record_start = TRUE)
  }
  out <- if (cores > 1) {
    parallel::mclapply(seq_len(lines), one_line, mc.cores = cores, mc.set.seed = FALSE)
  } else {
    lapply(seq_len(lines), one_line)
  }
  failed <- vapply(out, inherits, TRUE, "try-error")
  if (any(failed)) stop("line ", which(failed)[1], " failed: ", out[[which(failed)[1]]],
                        call. = FALSE)
  structure(list(lines = out, base = pop$generation, size = as.integer(size),
                 life_cycle = life_cycle),
            class = "evomod_lines")
}

#' @rdname found_lines
#' @export
line_variances <- function(x) {
  if (!inherits(x, "evomod_lines")) stop("`x` must come from found_lines()", call. = FALSE)
  do.call(rbind, lapply(seq_along(x$lines), function(i) {
    pop <- x$lines[[i]]
    r <- pop$records
    p <- pop$model$traits
    gens <- length(r$generation)
    each <- function(v) rep(v, each = p)
    out <- data.frame(line = i, generation = each(r$generation),
                      trait = rep(trait_names(pop), gens),
                      mean_z = as.vector(r$mean_z),
                      P = as.vector(apply(r$P, 3, diag)),
                      G = as.vector(apply(r$G, 3, diag)),
                      Ve = as.vector(r$mean_ve),
                      homozygosity_trait = each(r$homozygosity[1, ]),
                      homozygosity_variance = each(r$homozygosity[2, ]))
    if (!is.null(r$mean_m)) {
      idx <- if (nrow(r$mean_m) == p) seq_len(p) else rep(1L, p)
      out$m_mean <- as.vector(r$mean_m[idx, , drop = FALSE])
    }
    out
  }))
}

#' @rdname found_lines
#' @export
line_summary <- function(x) {
  v <- line_variances(x)
  groups <- split(v, list(v$generation, v$trait), drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(d) {
    data.frame(generation = d$generation[1], trait = d$trait[1],
               P_within = mean(d$P), G_within = mean(d$G), Ve_within = mean(d$Ve),
               among = if (nrow(d) > 1) stats::var(d$mean_z) else NA_real_,
               homozygosity_trait = mean(d$homozygosity_trait),
               homozygosity_variance = mean(d$homozygosity_variance),
               lines = nrow(d))
  }))
  out <- out[order(out$generation, out$trait), ]
  rownames(out) <- NULL
  out
}

#' @rdname found_lines
#' @export
print.evomod_lines <- function(x, ...) {
  gens <- x$lines[[1]]$generation - x$base
  cat("<evomod_lines>", length(x$lines), "lines of", x$size, "individuals,",
      x$life_cycle$type, "for", gens, "generations from generation", x$base, "\n")
  invisible(x)
}
