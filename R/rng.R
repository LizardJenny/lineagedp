# The random number generators of the samplers. The default is R's Mersenne
# Twister, seeded for each run of a sampler, whatever generator the session
# uses. "mulberry32" is the generator of the package's first versions and of the
# earlier JavaScript, kept so that their fits can be repeated.

sampler_rngs <- c("mersenne-twister", "mulberry32")

# Stops unless `seed`, and the seed of the last of `restarts` runs, is one the
# generator takes: set.seed() takes R's integers, mulberry32 32-bit unsigned
# ones.
check_seed <- function(seed, rng, restarts = 1) {
  bits <- if (rng == "mulberry32") 32 else 31
  stop_unless(
    is_whole(seed) && seed >= 0 && seed < 2^bits,
    "`seed` must be a whole number from 0 to 2^",
    bits,
    " - 1"
  )
  stop_unless(
    max(restart_seeds(seed, restarts)) < 2^bits,
    "`seed + 100000 * (restarts - 1)` must stay below 2^",
    bits
  )
}

# Restart r runs from seed + 100000 (r - 1), so restart 1 is the fit at `seed`
# itself.
restart_seeds <- function(seed, restarts) {
  seed + 100000 * (seq_len(restarts) - 1)
}

# Runs `code`, which calls a sampler, with its generator started from `start`: a
# seed, or the state an earlier fit ended in (sampler_rng_state()). mulberry32
# is started by the sampler itself, from mulberry_seed(). The caller's own
# random number stream is left as it was, also after an error.
with_sampler_rng <- function(rng, start, code) {
  caller <- session_rng()
  on.exit(restore_session_rng(caller))
  if (rng == "mersenne-twister") {
    if (length(start) == 1) {
      # The kinds are named so that a seed gives the same fit in every session.
      set.seed(
        start,
        kind = "Mersenne-Twister",
        normal.kind = "Inversion",
        sample.kind = "Rejection"
      )
    } else {
      assign(".Random.seed", start, envir = globalenv())
    }
  }
  code
}

# The seed the samplers take: mulberry32's, or NA to draw from R's generator.
mulberry_seed <- function(rng, seed) {
  if (rng == "mulberry32") seed else NA_real_
}

# The state of R's generator, 626 integers. Only inside with_sampler_rng().
sampler_rng_state <- function() {
  get(".Random.seed", envir = globalenv(), inherits = FALSE)
}

# The session's generator: its kinds, and its state if it has been used.
session_rng <- function() {
  list(
    kinds = RNGkind(),
    state = get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  )
}

restore_session_rng <- function(session) {
  if (!is.null(session$state)) {
    # The state names its kinds too.
    assign(".Random.seed", session$state, envir = globalenv())
    return(invisible())
  }
  # R keeps the kinds even when no state is stored. Setting them stores a state,
  # and the old "Rounding" kind warns.
  suppressWarnings(do.call(RNGkind, as.list(session$kinds)))
  rm(list = ".Random.seed", envir = globalenv())
}
