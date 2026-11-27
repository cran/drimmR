## Metrics Functions
## =======================================================




#' Stationary laws for a range of positions between <start> and <end>
#'
#' @param x An object of class \code{dmm}
#' @param start Start position :  a positive integer giving the start position along the sequence from which the stationary laws of the DMM should be computed
#' @param end End position : a positive integer giving the end position along the sequence until which the stationary laws of the DMM should be computed
#' @param step Default=1. A step (integer)
#' @param output_file (Optional) A file containing matrix of stationary laws (e.g, "C:/.../SL.txt")
#' @param plot \code{FALSE} (default); \code{TRUE} (display a figure plot of stationary distribution probabilities by position)
#' @author Alexandre Seiller
#'
#' @return A matrix with positions and stationary laws of states
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @importFrom utils write.table
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getStationaryLaw}
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq",fit.method="sum")
#' stationary_distributions(dmm,start=1,end=1000,step=100, plot=TRUE)

stationary_distributions <- function(x, start = 1, end = NULL, step = 1, output_file=NULL, plot=FALSE){

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}
  if (is.null(step)) step <- 1
  if (is.null(end)) end <- x$length
  if (!(.is_count(start) && .is_count(end) && .is_count(step) && step > 0))
    stop("<start>, <end> and <step> must be non-negative integers (step > 0)")
  if (start > end) stop("<start> must not exceed <end>")

  states <- x$states
  positions <- seq(from=start, to=end, by=step)

  stat_law <- if (x$order == 0L) {
    t(vapply(positions, function(p) as.vector(getTransitionMatrix(x, p)), numeric(length(states))))
  } else .stationary_laws(x, positions)
  stat_law <- cbind(positions, stat_law)
  colnames(stat_law) <-  c("position",states)

  if (!is.null(output_file))
    utils::write.table(stat_law, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)){
    tab <- data.frame(pos = rep(positions, length(states)),
                      States = rep(states, each = length(positions)),
                      values = c(stat_law[, -1]))
    fig <- ggplot(tab, aes(x=pos, y=values, group=States, colour=States)) +
      geom_line() + geom_point() + theme_bw() +
      labs(x = "Position", y = "Stationary laws", title = "Evolution of stationary laws along the sequence")
  }

  return(list(stat_law,if(isTRUE(plot)){fig}))
}

#' Distributions for a range of positions between <start> and <end>
#'
#' @param x An object of class \code{dmm}
#' @param start  Start position :  a positive integer giving the start position along the sequence from which the distributions of the DMM should be computed
#' @param end  End position :  a positive integer giving the end position along the sequence until which the distributions of the DMM should be computed
#' @param step Default=1. A step (integer)
#' @param output_file (Optional) A file containing matrix of distributions (e.g, "C:/.../DIST.txt")
#' @param plot \code{FALSE} (default); \code{TRUE} (display a figure plot of distribution probabilities by position)
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author Alexandre Seiller
#'
#' @return A matrix with positions and distributions of states
#' @import  ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getDistribution}, \link[drimmR]{getStationaryLaw}
#' @examples
#' \donttest{
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
#' distributions(dmm,start=1,end=1000,step=100, plot=TRUE)
#' }

distributions <- function(x, start = 1, end = NULL, step = 1, output_file=NULL, plot=FALSE, ncpu=2) {

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}
  if (is.null(step)) step <- 1
  if (is.null(end)) end <- x$length
  if (!(.is_count(start) && .is_count(end) && .is_count(step) && step > 0))
    stop("<start>, <end> and <step> must be non-negative integers (step > 0)")
  if (start > end) stop("<start> must not exceed <end>")
  if (end > x$length) stop("<end> must not exceed the model length")

  states <- x$states
  s <- length(states)
  k <- x$order
  positions <- seq(from=start, to=end, by=step)

  # law of X_t for t = k..n, by recursion from the initial law x$init
  laws <- getDistribution(x, all.pos = TRUE)
  law_at <- function(t) {
    if (k == 0L) return(laws[t + 1L, ])
    if (t >= k) return(laws[t - k + 1L, ])
    # t < k: marginal of the (t+1)-th state of the initial word of length k
    idx <- ((seq_len(s^k) - 1L) %/% s^(k - 1L - t)) %% s + 1L
    as.vector(rowsum(as.vector(x$init), idx, reorder = TRUE))
  }
  distrib <- cbind(positions, t(vapply(positions, law_at, numeric(s))))
  colnames(distrib) <-  c("position",states)

  if (!is.null(output_file))
    utils::write.table(distrib, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)){
    tab <- data.frame(pos = rep(positions, s), States = rep(states, each = length(positions)),
                      values = c(distrib[, -1]))
    fig <- ggplot(tab, aes(x=pos, y=values, group=States, colour=States)) +
      geom_line() + geom_point() + theme_bw() +
      labs(x = "Position", y = "Distributions", title = "Evolution of distributions along the sequence")
  }

  return(list(distrib,if(isTRUE(plot)){fig}))
}

#' Availability function
#'
#' @description The pointwise (or instantaneous) availability of a system \eqn{S_{ystem}} at time \eqn{k \in N} is the probability
#' that the system is operational at time k (independently of the fact that the system has failed or not
#' in \eqn{[0; k)}).
#'
#' @details Consider a system (or a component) System whose possible states during its evolution in time are
#' \eqn{E = \{1 \ldots s \}}. Denote by \eqn{U = \{1 \ldots s_1 \}} the subset of operational states of the system (the upstates) and by \eqn{D =\{s_{1}+1 \ldots s \}} the subset of failure states (the down states), with 0 < s1 < s(obviously, \eqn{E = U \cup D and U \cap D = \emptyset, U \neq \emptyset, D \neq \emptyset}). One can think of the states of U as
#' different operating modes or performance levels of the system, whereas the states of D can be seen as failures of the systems with different modes.
#' @param x An object of class \code{dmm}
#' @param k1  Start position (default value=0):  a positive integer giving the start position along the sequence from which the availabilities of the DMM should be computed, such that \code{k1}<\code{k2}
#' @param k2 End position :  a positive integer giving the end position along the sequence until which the availabilities of the DMM should be computed, such that \code{k2}>\code{k1}
#' @param upstates Character vector giving the subset of operational states U.
#' @param output_file (Optional) A file containing matrix of availability probabilities (e.g, "C:/.../AVAL.txt")
#' @param plot \code{FALSE} (default); \code{TRUE} (display a figure plot of availability probabilities by position)
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author Alexandre Seiller
#'
#' @return A vector of length k+1 giving the values of the availability for the period \eqn{[0 \ldots k]}
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' @export
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}, \link[drimmR]{reliability}, \link[drimmR]{maintainability}
#'
#' @examples
#' data(lambda, package = "drimmR")
#' length(lambda) <- 1000
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq",
#'  fit.method="sum")
#' k1 <- 1
#' k2 <- 200
#' upstates <- c("c","t")  # vector of working states
#' getA <- availability(dmm,k1,k2,upstates,plot=TRUE)

availability <- function(x, k1=0L,k2, upstates, output_file=NULL, plot=FALSE, ncpu=2) {

  if (missing(k2)) stop("<End> not specified.")
  .check_frame(x, k1, k2)

  U <- .upstates(x, upstates)
  # A(t) = P(X_{t+k-1} in U): the last state of the word of length k is in U
  last <- .last_state_index(length(x$states), x$order)
  f <- as.numeric(x$states[last] %in% U)

  getA <- .frame_table(.measure_path(x, k2, names(x$init), f), k1, k2, "availability")

  if (!is.null(output_file))
    utils::write.table(getA, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getA, "Availability", k2)

  return(list(getA,if(isTRUE(plot)){fig}))
}

#' Reliability function
#'
#' @description Reliability or the survival function of a system at time \eqn{k \in N}
#'
#' @details The reliability at time \eqn{k \in N} is the probability that the system has functioned without failure in the period \eqn{[0, k]}
#'
#' @param x An object of class \code{dmm}
#' @param k1 Start position (default value=0) :  a positive integer giving the start position along the sequence from which the reliabilities of the DMM should be computed, such that \code{k1}<\code{k2}
#' @param k2 End position :  a positive integer giving the end position along the sequence until which the reliabilities of the DMM should be computed, such that \code{k2}>\code{k1}
#' @param upstates Character vector of the subspace working states among the state space vector such that upstates < s
#' @param output_file (Optional) A file containing matrix of reliability probabilities (e.g, "C:/.../REL.txt")
#' @param plot \code{FALSE} (default); \code{TRUE} (display a figure plot of reliability probabilities by position)
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author Alexandre Seiller
#'
#' @return A vector of length k + 1 giving the values of the reliability for the period \eqn{[0 \ldots k]}
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' @export
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq",
#' fit.method="sum")
#' k1 <- 1
#' k2 <- 200
#' upstates <- c("c","t")  # vector of working states
#' reliability(dmm,k1,k2,upstates,plot=TRUE)

reliability <- function(x, k1=0L,k2, upstates, output_file=NULL, plot=FALSE, ncpu=2) {

  if (missing(k2)) stop("<End> not specified.")
  if (is.null(k1)) k1 <- 0L
  .check_frame(x, k1, k2)

  # R(t) = P(all the states up to X_{t+k-1} are in U)
  U <- .upstates(x, upstates)
  getR <- .frame_table(.measure_path(x, k2, .words_in(x, U)), k1, k2, "reliability")

  if (!is.null(output_file))
    utils::write.table(getR, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getR, "Reliability", k2)

  return(list(getR,if(isTRUE(plot)){fig}))
}

#' Maintainability function
#'
#' @description Maintainability of a system at time \eqn{k \in N} is the probability that the system is repaired up to time \eqn{k},
#' given that is has failed at time \eqn{k=0}.
#'
#'
#' @details Consider a system (or a component) System whose possible states during its evolution in time are
#' \eqn{E = \{1 \ldots s \}}. Denote by \eqn{U = \{1 \ldots s_1 \}} the subset of operational states of the system (the upstates) and by \eqn{D =\{s_{1}+1 \ldots s \}} the subset of failure states (the down states), with 0 < s1 < s(obviously, \eqn{E = U \cup D and U \cap D = \emptyset, U \neq \emptyset, D \neq \emptyset}). One can think of the states of U as
#' different operating modes or performance levels of the system, whereas the states of D can be seen as failures of the systems with different modes.
#'
#' @param x An object of class \code{dmm}
#' @param k1 Start position (default value=0) :  a positive integer giving the start position along the sequence from which the maintainabilities of the DMM should be computed, such that \code{k1}<\code{k2}
#' @param k2 End position :  a positive integer giving the end position along the sequence until which the maintainabilities of the DMM should be computed, such that \code{k2}>\code{k1}
#' @param upstates Character vector of the subspace working states among the state space vector such that upstates < s
#' @param output_file (Optional) A file containing matrix of maintainability probabilities (e.g, "C:/.../MAIN.txt")
#' @param plot \code{FALSE} (default); \code{TRUE} (display a figure plot of maintainability probabilities by position)
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author Alexandre Seiller
#'
#' @return A vector of length k + 1 giving the values of the maintainability for the period \eqn{[0 \ldots k]}
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' @export
#'
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}

#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'),
#' init.estim = "freq", fit.method="sum")
#' k1 <- 1
#' k2 <- 200
#' upstates <- c("c","t")  # vector of working states
#' maintainability(dmm,k1,k2,upstates,plot=TRUE)

maintainability <- function(x, k1=0L,k2, upstates, output_file=NULL, plot=FALSE, ncpu=2) {

  if (missing(k2)) stop("<End> not specified.")
  .check_frame(x, k1, k2)

  # M(t) = 1 - P(all the states up to X_{t+k-1} are in D)
  U <- .upstates(x, upstates)
  D <- setdiff(x$states, U)
  getM <- .frame_table(1 - .measure_path(x, k2, .words_in(x, D)), k1, k2, "maintainability")

  if (!is.null(output_file))
    utils::write.table(getM, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getM, "Maintainability", k2)

  return(list(getM,if(isTRUE(plot)){fig}))
}

#' Failure rates function
#'
#' @description Computation of two different definition of the failure rate : the BMP-failure rate and RG-failure rate.
#'
#' As for BMP-failure rate, consider a system S starting to work at time \eqn{k = 0}. The BMP-failure rate at time \eqn{k \in N} is
#' the conditional probability that the failure of the system occurs at time \eqn{k}, given that the system has
#' worked until time \eqn{k - 1}. The BMP-failure rate denoted by \eqn{\lambda(k), k \in N} is usually considered for
#' continuous time systems.
#'
#' The RG-failure rate is a discrete-time adapted failure-rate proposed by D. Roy and R. Gupta. Classification of discrete
#' lives. \emph{Microelectronics Reliability}, 32(10):1459–1473, 1992. The RG-failure rate is denoted by \eqn{r(k), k \in N}.
#'
#'
#' @details Consider a system (or a component) System whose possible states during its evolution in time are
#' \eqn{E = \{1 \ldots s \}}. Denote by \eqn{U = \{1 \ldots s_1 \}} the subset of operational states of the system (the upstates) and by \eqn{D =\{s_{1}+1 \ldots s \}} the subset of failure states (the down states), with 0 < s1 < s(obviously, \eqn{E = U \cup D and U \cap D = \emptyset, U \neq \emptyset, D \neq \emptyset}). One can think of the states of U as
#' different operating modes or performance levels of the system, whereas the states of D can be seen as failures of the systems with different modes.
#'
#'
#' @param x An object of class \code{dmm}
#' @param k1 Start position (default value=0) :  a positive integer giving the start position along the sequence from which the failure rates of the DMM should be computed, such that \code{k1}<\code{k2}
#' @param k2 End position :  a positive integer giving the end position along the sequence until which the failure rates of the DMM should be computed, such that \code{k2}>\code{k1}
#' @param failure.rate Default="BMP", then BMP-failure-rate is the method used to compute the failure rate. If \code{failure.rate}= "RG",
#' then RG-failure rate is the method used to compute the failure rate.
#' @param upstates Character vector of the subspace working states among the state space vector such that upstates < s
#' @param output_file (Optional) A file containing matrix of failure rates at each position (e.g, "C:/.../ER.txt")
#' @param plot \code{FALSE} (default); \code{TRUE} (display a figure plot of failure rates by position)
#' @author Alexandre Seiller
#'
#' @return A vector of length k + 1 giving the values of the BMP (or RG) -failure rate for the period \eqn{[0 \ldots k]}
#' @import ggplot2
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{roygup1992}{drimmR}
#' @export
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}, \link[drimmR]{reliability}
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq",
#'  fit.method="sum")
#' k1 <- 1
#' k2 <- 200
#' upstates <- c("c","t")  # vector of working states
#' failureRate(dmm,k1,k2,upstates,failure.rate="BMP",plot=TRUE)

failureRate <- function(x, k1=0L,k2, upstates,failure.rate=c("BMP","RG"), output_file=NULL, plot=FALSE) {

  if(is.null(failure.rate)){
    # BMP failure rate as default method
    failure.rate <- "BMP"
  }
  failure.rate <- match.arg(failure.rate)
  if (missing(k2)) stop("<End> not specified.")
  .check_frame(x, k1, k2)

  # BMP: lambda(t) = 1 - R(t)/R(t-1), RG: r(t) = -log(R(t)/R(t-1)), with R(-1) = 1
  R <- reliability(x, k1 = 0L, k2 = k2, upstates = upstates)[[1]][, 2]
  Rprev <- c(1, R[-length(R)])
  ratio <- ifelse(Rprev > 0, R / Rprev, 0)
  values <- if (failure.rate == "BMP") 1 - ratio else -log(ratio)

  getFR <- .frame_table(values, k1, k2, failure.rate)

  if (!is.null(output_file))
    utils::write.table(getFR, file=output_file, row.names=FALSE, col.names=TRUE,sep = "\t")

  if(isTRUE(plot)) fig <- .plot_measure(getFR, paste(failure.rate, "failure rate"), k2)

  return(list(getFR,if(isTRUE(plot)){fig}))
}

# upstates given as a vector of states or as a string of states ("ac")
.upstates <- function(x, upstates) {
  up <- unlist(strsplit(upstates, split = ""))
  if (!all(up %in% x$states)) stop("'upstates' must be states of the model")
  if (length(setdiff(x$states, up)) == 0L) stop("'upstates' must not contain all the states")
  x$states[x$states %in% up]
}

# words of length k (rows of the transition matrices) made only of states of U
.words_in <- function(x, U) {
  words <- names(x$init)
  s <- length(x$states)
  k <- x$order
  digits <- matrix(vapply(seq_len(k), function(j) ((seq_len(s^k) - 1L) %/% s^(k - j)) %% s + 1L,
                          numeric(s^k)), ncol = k)
  words[apply(digits, 1L, function(d) all(x$states[d] %in% U))]
}

# Checks shared by availability, reliability, maintainability and failureRate
.check_frame <- function(x, k1, k2) {
  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}
  if (!(.is_count(k1) && .is_count(k2))) stop("<Start> and <end> positions of the frame must be non-negative integers")
  if (k1 >= k2) stop("k1 must be stricly inferior to k2")
  if (x$order == 0L) stop("This measure is not relevant for DMM of order 0")
  if (k2 + x$order - 1L > x$length) stop("k2 + order - 1 must not exceed the model length")
}

# Values at steps 0..k2 of v_0 = init[W], v_t = v_{t-1} P_t[W, W], where P_t is
# the transition matrix on the words of length k that generates X_{t+k-1}.
# Returns sum(v_t), or sum(v_t * f) when f is given.
.measure_path <- function(x, k2, W, f = NULL) {
  rows <- names(x$init)
  shift <- .shift_index(length(x$states), x$order)
  v <- x$init[W]
  val <- function(v) if (is.null(f)) sum(v) else sum(v * f)
  out <- numeric(k2 + 1L)
  out[1L] <- val(v)
  t <- 0L
  .for_positions(x, seq_len(k2) + x$order - 1L, function(P, p) {
    t <<- t + 1L
    Q <- .word_matrix(matrix(P, length(rows)), shift, rows)
    v <<- as.vector(v %*% Q[W, W, drop = FALSE])
    out[t + 1L] <<- val(v)
  })
  out
}

.plot_measure <- function(tab, name, k2) {
  tab <- data.frame(positions = tab[, 1], value = tab[, 2])
  ggplot2::ggplot(tab, aes(positions, value)) +
    geom_path() + theme_bw() + geom_point() +
    scale_y_continuous(name = name) +
    scale_x_continuous(name = "Position", breaks = if (k2 <= 20) {seq(0, k2, by = 1)}
                       else {seq(0, k2, by = 10^floor(log10(k2)))})
}

.frame_table <- function(values, k1, k2, name) {
  tab <- cbind(0:k2, values)[(k1 + 1L):(k2 + 1L), , drop = FALSE]
  colnames(tab) <- c("positions", name)
  tab
}
