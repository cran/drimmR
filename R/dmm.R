

## Model fitting functions
## =====================================================================



#' Point by point estimates of a k-th order drifting Markov Model
#'
#'@description Estimation of d+1 points of support transition matrices and \eqn{|E|^{k}} initial law of a k-th
#'   order drifting Markov Model starting from one or several sequences.
#'
#' @details The \link[drimmR]{fitdmm} function creates a drifting Markov model object \code{dmm}.
#'
#' Let \eqn{E={1,\ldots, s}}, s < \eqn{\infty} be random system with finite state space,
#' with a time evolution governed by discrete-time stochastic process of values in \eqn{E}.
#' A sequence \eqn{X_0, X_1, \ldots, X_n} with state space \eqn{E= {1, 2, \ldots, s}} is said to be a
#' linear drifting Markov chain (of order 1) of length \eqn{n} between the Markov transition matrices
#' \eqn{\Pi_0} and  \eqn{\Pi_1} if the distribution of \eqn{X_t}, \eqn{t = 1, \ldots, n}, is defined by
#' \eqn{P(X_t=v \mid X_{t-1}	= u, X_{t-2}, \ldots ) = \Pi_{\frac{t}{n}}(u, v), ; u, v \in E}, where
#' \eqn{\Pi_{\frac{t}{n}}(u, v) = ( 1 - \frac{t}{n}) \Pi_0(u, v) + \frac{t}{n} \Pi_1(u, v), \; u, v \in E}.
#' The linear drifting Markov model of order \eqn{1} can be generalized to polynomial drifting Markov model of
#' order \eqn{k} and degree \eqn{d}.Let \eqn{\Pi_{\frac{i}{d}} = (\Pi_{\frac{i}{d}}(u_1, \dots, u_k, v))_{u_1, \dots, u_k,v \in E}}
#' be \eqn{d} Markov transition matrices (of order \eqn{k}) over a state space \eqn{E}.
#'
#'
#' The estimation of DMMs is carried out for 4 different types of data :
#' \describe{
#'    \item{One can observe one sample path :}{It is denoted by \eqn{H(m,n):= (X_0,X_1, \ldots,X_{m})},
#'     where m denotes the length of the sample path and \eqn{n} the length of the drifting Markov chain.
#'     Two cases can be considered: \enumerate{
#'     \item m=n (a complete sample path),
#'     \item m < n (an incomplete sample path).}}
#'     \item{One can also observe \eqn{H} i.i.d. sample paths :}{It is denoted by \eqn{H_i(m_i,n_i), i=1, \ldots, H}.
#'      Two cases cases are considered : \enumerate{
#'     \item \eqn{m_i=n_i=n \forall i=1, \ldots, H} (complete sample paths of drifting Markov chains of the same length),
#'     \item \eqn{n_i=n  \forall i=1, \ldots, H} (incomplete sample paths of drifting Markov chains of the same length).
#'     In this case, an usual LSE over the sample paths is used.}}
#'  }
#'
#'
#'  The initial distribution of a k-th order drifting Markov Model is defined as
#'  \eqn{\mu_i = P(X_1 = i)}. The initial distribution of the k first letters is freely
#'  customisable by the user, but five methods are proposed for the estimation
#'  of the latter :
#'  \describe{
#'    \item{Estimation based on the Maximum Likelihood Estimator:}{
#'      The Maximum Likelihood Estimator for the initial distribution. The
#'      formula is: \eqn{\widehat{\mu_i} = \frac{Nstart_i}{L}}, where
#'      \eqn{Nstart_i} is the number of occurences of the word \eqn{i} (of
#'      length \eqn{k}) at the beginning of each sequence and \eqn{L} is the
#'      number of sequences. This estimator is reliable when the number of
#'      sequences \eqn{L} is high.}
#'    \item{Estimation based on the frequency:}{The initial distribution is
#'      estimated by taking the frequences of the words of length k for all
#'      sequences. The formula is \eqn{\widehat{\mu_i} = \frac{N_i}{N}}, where
#'      \eqn{N_i} is the number of occurences of the word \eqn{i} (of length \eqn{k})
#'      in the sequences and \eqn{N} is the sum of the lengths of the sequences.}
#'    \item{Estimation based on the product of the frequences of each state:}{
#'      The initial distribution is estimated by using the product of the
#'      frequences of each state (for all the sequences) in the word of length
#'      \eqn{k}.}
#'       \item{Estimation based on the stationary law of point of support
#'       transition matrix for a word of length k :}{
#'      The initial distribution is estimated using \eqn{\mu(\Pi_{\frac{k-1}{n}})
#'      }}
#'       \item{Estimation based on the uniform law :}{
#'       \eqn{\frac{1}{s}}}
#'  }
#'
#' @param sequences A list of character vector(s) representing one (several) sequence(s)
#' @param order Order of the Markov chain
#' @param degree Degree of the polynomials (e.g., linear drifting if \code{degree}=1, etc.)
#' @param states Vector of states space of length s > 1. The states are sorted in alphabetical order
#'   in the returned object (the rows and columns of the transition matrices follow this order).
#' @param init.estim Default="mle". Method used to estimate the initial law.
#'   If \code{init.estim} = "mle", then the classical Maximum Likelihood Estimator
#'   is used, if \code{init.estim} = "freq", then, the initial distribution \code{init.estim}
#'   is estimated by taking the frequences of the words of length k for all
#'   sequences. If \code{init.estim} = "prod", then, \code{init.estim} is estimated by using
#'   the product of the frequences of each letter (for all the sequences) in
#'   the word of length k. If \code{init.estim} = "stationary", then \code{init.estim} is
#'   estimated by using the stationary law of the point of support transition
#'   matrices of each letter. If \code{init.estim} = "unif",
#'   then, \code{init.estim} of each letter is estimated by using \eqn{\frac{1}{s}}. Or
#'   `init.estim`= customisable vector of length \eqn{|E|^k} (named, or in the order of the words of
#'   length k built from `states` as given). See Details for the formulas.
#' @param fit.method Default="sum". If \code{sequences} is a list of several character vectors,
#'   \code{fit.method}="sum" gives the usual LSE over all the sample paths (a list of a single character
#'   vector is its special case) and \code{fit.method}="mean" gives the mean of the estimators
#'   computed on each sequence.
#' @param ncpu Default=2. Kept for compatibility: the estimation is sequential.
#' @author  Geoffray Brelurut, Alexandre Seiller
#'
#' @return An object of class \code{dmm}
#' @export
#' @import seqinr
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @examples
#' data(lambda, package = "drimmR")
#' states <- c("a","c","g","t")
#' order <- 1
#' degree <- 1
#' fitdmm(lambda,order,degree,states, init.estim = "freq",fit.method="sum")

fitdmm <- function(sequences, order, degree, states,  init.estim = c("mle", "freq", "prod", "stationary", "unif"), fit.method=c("sum", "mean"), ncpu=2){


  # ----------------------------------------------------------- Test input parameters

  if(is.null(fit.method)){
    # default fit method
    fit.method <- "sum"
  }
  fit.method <- match.arg(fit.method)

  ############################
  # Test input sequences
  ############################

  sequences <- .check_sequences(sequences)

  ############################
  # Checking parameter states
  ############################

  if (is.null(states) || !is.character(states))
    stop("The state space states is a character vector with no default value")

  s <- length(states)
  if (!(is.vector(states) && (length(unique(states)) == s))) {
    stop("The state space states is not a vector of unique elements")
  }

  # the rows and columns of the transition matrices follow the alphabetical
  # order of the states (the estimation below relies on it)
  user.states <- states
  states <- sort(states)

  if (!all(unlist(sequences) %in% states))
    stop("The sequences contain states that are not in 'states'")

  if (!(.is_count(order) && .is_count(degree)))
    stop("'order' and 'degree' must be non-negative integers")


  # ----------------------------------------------------------- Set model


  ############################
  # Checking parameter degree
  ############################

  if (degree==0L)
    stop("DMM of degree 0 not allowed")


  #######
  # size
  #######

  # model size = length of the sequence - 1 since the model if of length n and starts at (X_0, ..., X_n)
  model.length<-max(sapply(sequences, length))-1



  ## calculate model
  #matrices------------------------------------------------ Get Polynomials

  ##############
  # coefficients
  ##############

  pCoef <- .Polynomials_coeff(degree)

  # Initialize matrices
  matrices <- NULL

  # Get all order +1 mers
  mers <- .get_mers(order + 1, states)
  mers <- mers[order(mers)]

  # Get all observed mers
  listS <- lapply(sequences, .to_mers, k = order+1)



  ## Solve by row == for each order mer
  # Get all order mers + 1 positions

  output <- unlist(lapply(seq(from = 1, to = length(mers), by = length(states)), function(i) {
    row.mers <- mers[i:(i + length(states) - 1)]
    if(fit.method=="sum"){
      R <- 0
      M <- 0
      ## Sum the Result and Coefficient matrices of the sequences
      for (seq.mers in listS) {
        pos <- lapply(row.mers, .get_pos, sequence = seq.mers, size = order + 1)
        R <- R + .result_matrix(pos, degree, pCoef, model.length)
        M <- M + .coef_matrix(pos, degree, pCoef, model.length)
      }
      colnames(R) <- states
      # Calculate result probabilities
      X <- .correct(solve(M, R), degree, states)
    }
    if(fit.method=="mean"){
      # mean of the solutions computed on each sequence (with its own length)
      X <- 0
      for (h in seq_along(listS)) {
        pos <- lapply(row.mers, .get_pos, sequence = listS[[h]], size = order + 1)
        seq.length <- length(sequences[[h]]) - 1
        R <- .result_matrix(pos, degree, pCoef, seq.length)
        colnames(R) <- states
        M <- .coef_matrix(pos, degree, pCoef, seq.length)
        X <- X + .correct(solve(M, R), degree, states)
      }
      X <- X / length(listS)
    }
    X
  }))


  # Distribute results on corresponding matrices

  seq.from <- Vectorize(seq.default, vectorize.args = c("from","to"))

  if(is.null(matrices)){
    matrices <- lapply(lapply(split(seq.from(from = c(1:c(degree+1)), to = length(output), by =c(degree+1)),
                                    cut(seq_len(length(output)), c(degree+1))),
                              function(w) output[w]), matrix, ncol=length(states), byrow=TRUE)
  }

  # Set names
  if (order > 0) {
    rows <- unique(sapply(mers, function(word, size) {
      splt <- unlist(strsplit(word, ""))[1:size]
      return(paste(splt, collapse = ""))
    }, size = order))
    matrices <- lapply(matrices, function(mat, rowNames, colNames) {
      rownames(mat) <- rowNames
      colnames(mat) <- colNames
      return(mat)
    }, rowNames = rows, colNames = states)
  } else {
    matrices <- lapply(matrices, function(mat, colNames) {
      names(mat) <- colNames
      return(mat)
    }, colNames = states)
  }
  names(matrices) <- paste0("Pi", 0:(length(matrices) - 1))



  # ----------------------------------------------------------- initial law

  # temporary model output for internal use of getStationaryLaw function
  temp.res <- list(states = states, order = as.integer(order),
                   degree = as.integer(degree), Polynomials = pCoef, length = as.integer(model.length),
                   matrices = matrices)
  class(temp.res) <- c("dmm")

  # default (or partial) method name; a numeric vector is a custom initial law
  if (is.character(init.estim)) {
    init.estim <- match.arg(init.estim)
    init.method <- init.estim
  } else {
    init.method <- "custom"
  }

  if(order==0L){init <-NULL}
    else if (init.method == "mle") {
    Nstart <- seqinr::count(seq = unlist(lapply(sequences, function(x) x[1:order])), wordsize = order, by = order, alphabet = states)
    init <- Nstart / sum(Nstart)
  } else if (init.method == "freq") {
    Nstart <- seqinr::count(seq = unlist(sequences), wordsize = order, alphabet = states)
    init <- Nstart / sum(Nstart)
  } else if (init.method == "stationary") {
    init <- getStationaryLaw(temp.res, pos=c(order-1), all.pos=FALSE, internal=TRUE)
  } else if (init.method == "prod"){
    Nstart <- seqinr::count(seq = unlist(sequences), wordsize = 1, alphabet = states)
    prob <- Nstart / sum(Nstart)
    init <- .productProb(length = order, prob = prob)
    names(init) <- rownames(temp.res$matrices$Pi0)
  }  else if (init.method=="unif"){
    init <- rep(1/c(length(states)^order), length(states)^order)
  } else {  # custom initial law
    if (!is.numeric(init.estim) || anyNA(init.estim)){stop("'init.estim' must be a numeric vector")}
    if (length(init.estim) != length(states)^order){stop("Length of 'init.estim' is not equal to : number of states ^ order")}
    if (!(all(init.estim >= 0) && all(init.estim <= 1))) {stop("Probabilities in 'init.estim' must be between [0, 1]")}
    if (abs(sum(init.estim) - 1) > sqrt(.Machine$double.eps)){ stop("The sum of 'init.estim' is not equal to one")}
      init <- init.estim
      # without names, the law follows the words built from the user's order of the states
      if (order > 0L && is.null(names(init))) names(init) <- .get_mers(order, user.states)
  }

  # initial law as a named vector, in the same order as the rows of the matrices
  if (order != 0L) {
    init <- c(init)
    if (is.null(names(init))) names(init) <- rownames(matrices$Pi0)
    else init <- init[rownames(matrices$Pi0)]
  }





  # ----------------------------------------------------------- construct dmm object

  res <- list(states = states, order = as.integer(order),
              degree = as.integer(degree), Polynomials = pCoef, length = as.integer(model.length),
              matrices = matrices, init = init)
  class(res) <- c("dmm")

  return(res)
  }




#' Drifting Markov model specification
#'
#' @description Creates a drifting Markov model object \code{dmm} from parameters given by the user.
#'
#' @details This function creates a drifting Markov model object \code{dmm} without estimation,
#' starting from the points of support transition matrices and the initial law specified by the user.
#' The resulting object has the same structure as the one returned by \link[drimmR]{fitdmm}, so that
#' it can be used with all the functions of the package (e.g., \link[drimmR]{simulate.dmm},
#' \link[drimmR]{getTransitionMatrix}, \link[drimmR]{reliability}, etc.).
#'
#' A polynomial drifting Markov chain of order \eqn{k}, degree \eqn{d} and length \eqn{n}
#' is defined by \eqn{d+1} Markov transition matrices (of order \eqn{k})
#' \eqn{\Pi_{\frac{i}{d}}}, \eqn{i = 0, \ldots, d}, called points of support. The transition matrix
#' at position \eqn{t}, \eqn{t = 1, \ldots, n}, is
#' \eqn{\Pi_{\frac{t}{n}} = \sum_{i=0}^d A_i(t) \Pi_{\frac{i}{d}}}, where \eqn{A_i} are the Lagrange
#' polynomials of degree \eqn{d} such that \eqn{A_i(\frac{nj}{d}) = 1_{\{i=j\}}}.
#' For a linear drifting Markov chain (\eqn{d = 1}), we have
#' \eqn{\Pi_{\frac{t}{n}} = ( 1 - \frac{t}{n}) \Pi_0 + \frac{t}{n} \Pi_1}.
#'
#' Each matrix of `matrices` has \eqn{s^k} rows (one for each word of length \eqn{k}) and
#' \eqn{s} columns (one for each state). Without names, the columns are in the order of `states`
#' and the rows are the words of length \eqn{k} built from `states` in this order (for
#' \code{states = c("u", "d")} and \eqn{k = 2}: uu, ud, du, dd); with names, they are reordered
#' according to their names. The same applies to `init`. In the returned object, the states are
#' sorted in alphabetical order, as in \link[drimmR]{fitdmm}, and the rows of the matrices and the
#' initial law are reordered accordingly.
#'
#' @param states Vector of states space of length s > 1
#' @param init Initial law of the \eqn{k} first states: a numeric vector of length \eqn{s^k}
#'   (named, or in the order of the words of length \eqn{k} built from `states`), or "unif" for the uniform
#'   law, or "stationary" for the stationary law of \eqn{\Pi_{\frac{k-1}{n}}}.
#' @param matrices A list of \code{degree}+1 transition matrices of dimension \eqn{(s^k, s)}
#'   (the points of support \eqn{\Pi_0, \ldots, \Pi_1})
#' @param order Order of the Markov chain
#' @param degree Default=\code{length(matrices) - 1}. Degree of the polynomials (e.g., linear drifting if \code{degree}=1, etc.)
#' @param length Length \eqn{n} of the drifting Markov chain (the sequence is \eqn{X_0, \ldots, X_n})
#' @author Georges Sadaka
#'
#' @return An object of class \code{dmm}
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{simulate.dmm}, \link[drimmR]{getTransitionMatrix}
#' @examples
#' states <- c("a", "c", "g", "t")
#'
#' # Points of support transition matrices
#' Pi0 <- matrix(c(0.25, 0.25, 0.25, 0.25,
#'                 0.10, 0.40, 0.40, 0.10,
#'                 0.30, 0.20, 0.20, 0.30,
#'                 0.40, 0.10, 0.10, 0.40),
#'               nrow = 4, byrow = TRUE)
#' Pi1 <- matrix(c(0.70, 0.10, 0.10, 0.10,
#'                 0.10, 0.70, 0.10, 0.10,
#'                 0.10, 0.10, 0.70, 0.10,
#'                 0.10, 0.10, 0.10, 0.70),
#'               nrow = 4, byrow = TRUE)
#'
#' model <- dmm(states = states, init = c(0.25, 0.25, 0.25, 0.25),
#'              matrices = list(Pi0, Pi1), order = 1, degree = 1, length = 1000)
#' getTransitionMatrix(model, pos = 500)

dmm <- function(states, init, matrices, order, degree = length(matrices) - 1, length) {

  ############################
  # Checking parameter states
  ############################

  if (is.null(states) | !is.character(states))
    stop("The state space states is a character vector with no default value")

  s <- length(states)
  if (!(is.vector(states) && (length(unique(states)) == s) && s > 1)) {
    stop("The state space states is not a vector of unique elements of length s > 1")
  }

  ############################
  # Checking parameters order, degree and length
  ############################

  if (!.is_count(order))
    stop("'order' must be a non-negative integer")

  if (!.is_count(degree))
    stop("'degree' must be a non-negative integer")

  if (degree == 0L)
    stop("DMM of degree 0 not allowed")

  if (!(.is_count(length) && length > 0))
    stop("'length' must be a positive integer")

  ############################
  # Checking parameter matrices
  ############################

  if (is.matrix(matrices) || !is.list(matrices))
    stop("'matrices' must be a list of transition matrices")

  if (length(matrices) != degree + 1)
    stop("'matrices' must contain degree + 1 transition matrices")

  # states sorted as in fitdmm; columns given without names follow the user's order
  user.states <- states
  states <- sort(states)

  # words of length order, in the same order as in fitdmm
  rows <- NULL
  if (order > 0L) {
    mers <- .get_mers(order + 1, states)
    mers <- mers[order(mers)]
    rows <- unique(sapply(mers, function(word, size) {
      splt <- unlist(strsplit(word, ""))[1:size]
      return(paste(splt, collapse = ""))
    }, size = order))
  }

  matrices <- lapply(seq_along(matrices), function(i) {
    mat <- matrices[[i]]
    if (order == 0L && is.vector(mat)) mat <- matrix(mat, nrow = 1L)
    if (!(is.numeric(mat) && is.matrix(mat) && !anyNA(mat)))
      stop(paste0("'matrices[[", i, "]]' is not a matrix with numeric values"))
    if (!(nrow(mat) == s^order && ncol(mat) == s))
      stop(paste0("The dimension of 'matrices[[", i, "]]' must be equal to (s^order, s)"))
    if (!(all(mat >= 0) && all(mat <= 1)))
      stop(paste0("Probabilities in 'matrices[[", i, "]]' must be between [0, 1]"))
    if (!all(abs(rowSums(mat) - 1) <= sqrt(.Machine$double.eps)))
      stop(paste0("'matrices[[", i, "]]' is not a stochastic matrix (the sum of each row must be equal to one)"))

    if (is.null(colnames(mat))) colnames(mat) <- user.states
    if (!setequal(colnames(mat), states))
      stop(paste0("The column names of 'matrices[[", i, "]]' must be the states"))
    mat <- mat[, states, drop = FALSE]
    if (order > 0L) {
      # without row names, the rows follow the order of the words of length order
      # built from the states in the order given by the user (as the columns)
      if (is.null(rownames(mat))) rownames(mat) <- .get_mers(order, user.states)
      if (!setequal(rownames(mat), rows))
        stop(paste0("The row names of 'matrices[[", i, "]]' must be the words of length order"))
      mat <- mat[rows, , drop = FALSE]
      rownames(mat) <- rows
      colnames(mat) <- states
    } else {
      mat <- as.vector(mat)
      names(mat) <- states
    }
    return(mat)
  })
  names(matrices) <- paste0("Pi", 0:(length(matrices) - 1))

  res <- list(states = states, order = as.integer(order),
              degree = as.integer(degree), Polynomials = .Polynomials_coeff(degree),
              length = as.integer(length), matrices = matrices)
  class(res) <- c("dmm")

  ############################
  # Checking parameter init
  ############################

  if (order == 0L) {
    init <- NULL
  } else if (identical(init, "unif")) {
    init <- rep(1 / s^order, s^order)
    names(init) <- rows
  } else if (identical(init, "stationary")) {
    init <- getStationaryLaw(res, pos = c(order - 1), all.pos = FALSE, internal = TRUE)
  } else {
    # a table is converted to a named vector
    if (is.numeric(init) && is.table(init)) init <- c(init)
    if (!(is.numeric(init) && is.vector(init) && !anyNA(init) && length(init) == s^order))
      stop("'init' must be \"unif\", \"stationary\" or a numeric vector of length s^order")
    if (!(all(init >= 0) && all(init <= 1)))
      stop("Probabilities in 'init' must be between [0, 1]")
    if (abs(sum(init) - 1) > sqrt(.Machine$double.eps))
      stop("The sum of 'init' is not equal to one")
    # without names, init follows the order of the words built from the user's states
    if (is.null(names(init))) names(init) <- .get_mers(order, user.states)
    if (!setequal(names(init), rows))
      stop("The names of 'init' must be the words of length order")
    init <- init[rows]
    names(init) <- rows
  }

  res$init <- init

  return(res)
}






## Getting Transition Matrices and Steady State
## =====================================================

#' Get transition matrix of the drifting Markov Model
#'
#' @description Evaluate the transition matrix of the DMM at a given position
#'
#' @param x An object of class \code{dmm}
#' @param pos  A positive integer giving the position along the sequence on which the transition matrix of the DMM should be computed
#' @author Victor Mataigne, Alexandre Seiller
#'
#' @return A transition matrix at a given position
#' @export
#'
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'),init.estim = "freq", fit.method="sum")
#' t <- 10
#' getTransitionMatrix(dmm,pos=t)

getTransitionMatrix.dmm <- function(x, pos) {

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  if (!(.is_valid_integer(pos) )){stop("Position must not have decimal parts")}

  if(pos<0){ stop("pos < 0 does not exist")}

  # model size  is of length n :
  if(pos>x$length){stop("Position outside model size")}

  # negative probabilities (possible when degree > 1) are set to 0, then each row is normalized
  getTransitionMatrix <- matrix(.transition_array(x, pos)[1, , ], ncol = length(x$states))
  if (x$order > 0L) rownames(getTransitionMatrix) <- rownames(x$matrices$Pi0)
  colnames(getTransitionMatrix) <- x$states
  return(getTransitionMatrix)
}







#' Get the stationary laws of the DMM
#'
#' @description Evaluate the stationary law of the DMM at a given position or at every position
#'
#' @details Stationary law at position t is evaluated by solving \eqn{\mu_t \ \pi_{\frac{t}{n}} = \mu}

#'
#' @param x An object of class \code{dmm}
#' @param pos A positive integer giving the position along the sequence on which the stationary law of the DMM should be computed
#' @param all.pos `FALSE` (default, evaluation at position index) ; `TRUE` (evaluation for all position indices)
#' @param internal `FALSE` (default). For internal use only (the value \code{TRUE} may change without
#'   notice): returns the stationary law of the words of length \code{order} instead of that of the states
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author Alexandre Seiller

#' @return With \code{all.pos = FALSE}, the stationary law at position \code{pos}; with
#'   \code{all.pos = TRUE}, a matrix giving the stationary law of the states at each position
#'   from 0 to n (for order 0, the law of the state at each position)
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}, \link[drimmR]{stationary_distributions}, \link[drimmR]{getDistribution}
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
#' t <- 10
#' getStationaryLaw(dmm,pos=t)

getStationaryLaw.dmm <- function(x, pos, all.pos=FALSE, internal=FALSE, ncpu=2){

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  seq.from <- Vectorize(seq.default, vectorize.args = c("from"))

  # Treating order 0: the law of the next state does not depend on the past
  if (x$order == 0L) {
    if (isTRUE(all.pos)) {
      res <- matrix(.transition_array(x, 0:x$length)[, 1, ], ncol = length(x$states),
                    dimnames = list(paste0("pos ", 0:x$length), x$states))
      return(res)
    }
    return(getTransitionMatrix(x, pos))
  }

  if(isFALSE(all.pos)){

    # Get transition matrix
    m <- getTransitionMatrix(x, pos)
    names_states <- colnames(m)

    # Test if matrix is square
    if (!.is_square(m))
      m <- .overlap_states(m)

    # Get coefficient matrix
    size <- nrow(m)
    M <- t(m) - diag(size)
    M[size,] <- rep(1, size)

    # Get result vector
    R <- c(rep(0, size-1), 1)

    # Get stationary law
    res <- solve(M, R)
    getStationaryLaw <- res

    if(x$order>1L && isFALSE(internal)){
      getStationaryLaw <- apply(seq.from(from = c(1:length(x$states)), to = size, by = length(x$states)),2,function(j) sum(res[j]))

      # Return result
      names(getStationaryLaw) <- names_states

    }
  }

  if(isTRUE(all.pos)){
    getStationaryLaw <- .stationary_laws(x, 0:x$length)
    colnames(getStationaryLaw) <- x$states
    rownames(getStationaryLaw) <- paste0("pos ", 0:x$length)
  }

  return(getStationaryLaw)
}




#' Get the distributions of the DMM
#'
#' @description Evaluate the distribution of the DMM at a given position or at every position
#'
#' @details Distribution at position l is evaluated by \eqn{\mu_{l} =\mu_0 \prod_{t=k}^{l} \ \pi_{\frac{t}{n}}}, \eqn{\forall l \ge k, k \in N^*} order of the DMM

#'
#' @param x An object of class \code{dmm}
#' @param pos A positive integer giving the position along the sequence on which the distribution of the DMM should be computed
#' @param all.pos `FALSE` (default, evaluation at position index) ; `TRUE` (evaluation for all position indices)
#' @param internal `FALSE` (default). For internal use only (the value \code{TRUE} may change without
#'   notice): returns only the product of the transition matrices from position k to \code{pos}
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author Alexandre Seiller
#'
#' @return With \code{all.pos = FALSE}, the law at position \code{pos} of the state (order 1) or of the
#'   word of length k ending at \code{pos} (order k > 1). With \code{all.pos = TRUE}, a matrix giving
#'   the law of the state at each position from k to n.
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @export
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}, \link[drimmR]{distributions}, \link[drimmR]{getStationaryLaw}
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
#' t <- 10
#' getDistribution(dmm,pos=t)

getDistribution.dmm <- function(x, pos, all.pos=FALSE, internal=FALSE, ncpu=2){

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  order <- x$order
  states <- x$states
  init.law <- x$init
  mod.length <- x$length

  # Treating order 0
  if (order == 0L) {
    if (isTRUE(all.pos)) {
      res <- t(vapply(0:mod.length, function(t) as.vector(getTransitionMatrix(x, t)), numeric(length(states))))
      colnames(res) <- states
      rownames(res) <- paste0("pos ", 0:mod.length)
      return(res)
    }
    return(getTransitionMatrix(x, pos))
  }

  if(isFALSE(all.pos)){

    if (!.is_count(pos)) stop("'pos' must be a non-negative integer")
    if(order>pos){stop("Order> position")}
    if(pos>mod.length){stop("Position outside model size")}

    if(order>4L){warning("The getDistribution function is time consuming beyond order 4")}

    # transition matrices on the words of length k, from position k to pos
    output <- lapply(order:pos, .word_transition_matrix, x = x)

    # get distribution (product with initial law of k first states)

    if(isFALSE(internal)){
      getDistribution <- init.law %*% Reduce(`%*%`, output)

      # set names
      if(order==1L){colnames(getDistribution) <- states}
      else{colnames(getDistribution) <- names(init.law)}
      rownames(getDistribution) <- paste0("pos ", pos)
    }

    # recursive product of the transition matrices only (no initial law)
    if(isTRUE(internal)){
      getDistribution <-  Reduce(`%*%`, output)
    }
  }


  if(isTRUE(all.pos)){

    # law of the states at positions k, ..., n (marginal of the last state of
    # the word of length k), computed recursively
    positions <- order:mod.length
    s <- length(states)
    last <- .last_state_index(s, order)
    shift <- .shift_index(s, order)
    getDistribution <- matrix(NA_real_, nrow = length(positions), ncol = s)
    v <- as.vector(init.law)
    j <- 0L
    .for_positions(x, positions, function(P, p) {
      j <<- j + 1L
      if (order == 1L) {
        v <<- as.vector(v %*% P)
        getDistribution[j, ] <<- v
      } else {
        v <<- .word_step(v, matrix(P, s^order), shift)
        getDistribution[j, ] <<- .last_state_law(v, s)
      }
    })
    colnames(getDistribution) <- states
    rownames(getDistribution) <- paste0("pos ", positions)
  }

  return(getDistribution)
}




#' Evaluate the log-likelihood of a drifting Markov Model
#'
#' @param x An object of class \code{dmm}
#' @param sequences A character vector or a list of character vectors representing the sequence
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @details The log-likelihood of a sequence \eqn{X_0, \ldots, X_{L-1}} is
#'   \eqn{\log \mu(X_0 \ldots X_{k-1}) + \sum_{t=k}^{L-1} \log \Pi_{\frac{t}{n}}(X_{t-k} \ldots X_{t-1}, X_t)},
#'   where \eqn{\mu} is the initial law \code{x$init}.
#' @author Annthomy Gilles, Alexandre Seiller
#'
#' @return A list of log-likelihood (numeric), one for each sequence
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}
#' @examples
#' data(lambda, package = "drimmR")
#' sequence <- c("a","g","g","t","c","g","a","t","a","a","a")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
#' loglik(dmm,sequence)

loglik.dmm <- function(x, sequences, ncpu=2){

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  sequences <- .check_sequences(sequences)

  if(max(sapply(sequences, length)) > x$length +1){
    stop("Length of parameter sequences > Model length +1")
  }

  lapply(sequences, function(seq) .loglik_sequence(x, seq))
}


# Log-likelihood of one sequence X_0, ..., X_{L-1} (seq[t+1] = X_t):
# log mu(X_0 ... X_{k-1}) + sum_{t=k}^{L-1} log Pi_{t/n}(X_{t-k} ... X_{t-1}, X_t)
.loglik_sequence <- function(x, seq) {
  k <- x$order
  states <- x$states
  L <- length(seq)
  if (!all(seq %in% states)) stop("The sequence contains states that are not in the model")
  if (L < max(k, 1L)) stop("The sequence is shorter than the order of the model")

  ll <- 0
  if (k > 0L) {
    first <- paste(seq[seq_len(k)], collapse = "")
    ll <- log(unname(x$init[first]))
  }
  if (L == k) return(ll)

  t <- k:(L - 1L)
  col <- match(seq[t + 1L], states)
  if (k > 0L) {
    ctx <- vapply(t, function(i) paste(seq[(i - k + 1L):i], collapse = ""), character(1))
    row <- match(ctx, rownames(x$matrices$Pi0))
  } else {
    row <- rep(1L, length(t))
  }
  coefs <- .Polynomials_coeff(x$degree) %*% .powers_pos(t / x$length, x$degree)

  # rows of Pi_{t/n} for the observed contexts, as in getTransitionMatrix():
  # negative values set to 0, then each row normalized
  rowsP <- 0
  for (i in seq_len(x$degree + 1L)) {
    M <- matrix(.get_support_matrices(x, i), ncol = length(states))
    rowsP <- rowsP + M[row, , drop = FALSE] * coefs[i, ]
  }
  rowsP <- pmax(rowsP, 0)
  p <- rowsP[cbind(seq_along(t), col)] / rowSums(rowsP)

  ll + sum(log(p))
}


#' Evaluate the AIC of a drifting Markov Model
#'
#' @description Computation of the Akaike Information Criterion.
#'
#' @param x An object of class \code{dmm}
#' @param sequences A character vector or a list of character vector representing the sequences for which the AIC will be computed based on \code{x}.
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author  Victor Mataigne, Alexandre Seiller
#' @return A list of AIC (numeric)
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}, \link[drimmR]{loglik}, \link[drimmR]{aic}
#' @examples
#' data(lambda, package = "drimmR")
#' sequence <- c("a","g","g","t","c","g","a","t","a","a","a")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
#' aic(dmm,sequence)

aic.dmm <- function(x, sequences, ncpu=2) {

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  sequences <- .check_sequences(sequences)
  nb.param <- .nb_param(x)
  lapply(loglik(x, sequences), function(ll) -2 * ll + 2 * nb.param)
}

#' Evaluate the BIC of a drifting Markov Model
#'
#' @description Computation of the Bayesian Information Criterion.
#'
#' @param x An object of class \code{dmm}
#' @param sequences A character vector or a list of character vector representing the sequences for which the BIC will be computed based on \code{x}.
#' @param ncpu Default=2. Kept for compatibility: the computation is sequential.
#' @author  Victor Mataigne, Alexandre Seiller
#' @return  A list of BIC (numeric).
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}, \link[drimmR]{loglik}, \link[drimmR]{bic}
#' @examples
#' data(lambda, package = "drimmR")
#' sequence <- c("a","g","g","t","c","g","a","t","a","a","a")
#' dmm<- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
#' bic(dmm,sequence)

bic.dmm <- function(x, sequences, ncpu=2) {

  if(isFALSE(inherits(x, "dmm"))){stop("'x' parameter must be of class 'dmm'")}

  sequences <- .check_sequences(sequences)
  nb.param <- .nb_param(x)
  ll <- loglik(x, sequences)
  lapply(seq_along(sequences), function(h) -2 * ll[[h]] + nb.param * log(length(sequences[[h]])))
}


#' Simulate a sequence under a drifting Markov model
#'
#' @description Simulate one or several sequences under a k-th order DMM
#'   (method of \code{\link[stats]{simulate}}).
#'
#' @param object An object of class \code{dmm}
#' @param nsim Default=1. Number of sequences to simulate
#' @param seed (Optional) Seed of the random number generator (passed to \code{\link[base]{set.seed}})
#' @param output_file (Optional) File containing the simulated sequence(s) in FASTA format (e.g, "C:/.../SIM.txt")
#' @param model_size Default=\code{object$length + 1}. Length of the simulated sequence(s), that is the
#'   number of states \eqn{X_0, \ldots, X_n} of a complete sequence; at most \code{object$length + 1}
#' @param ... Not used
#' @details The \code{order} first states are drawn according to the initial law \code{object$init};
#'   then each state is drawn conditionally on the \code{order} previous states.
#'
#'   The former call \code{simulate(x, output_file, model_size)}, with positional arguments, still works
#'   but is deprecated: name the arguments \code{output_file} and \code{model_size}.
#' @author  Annthomy Gilles, Alexandre Seiller
#' @importFrom stats simulate
#' @export
#' @importFrom Rdpack reprompt
#' @references
#' \insertRef{BaVe2018}{drimmR}
#' \insertRef{Ver08}{drimmR}
#' @seealso \link[drimmR]{fitdmm}, \link[drimmR]{getTransitionMatrix}, \link[drimmR]{getStationaryLaw}
#' @return The vector of the simulated sequence, or a list of \code{nsim} vectors if \code{nsim > 1}
#' @examples
#' data(lambda, package = "drimmR")
#' dmm <- fitdmm(lambda, 1, 1, c('a','c','g','t'), init.estim = "freq", fit.method="sum")
#' simulate(dmm, model_size = 100, seed = 1)
#' simulate(dmm, nsim = 2, model_size = 50)

simulate.dmm <- function(object, nsim = 1, seed = NULL, output_file = NULL, model_size = NULL, ...) {

  if(isFALSE(inherits(object, "dmm"))){stop("'object' parameter must be of class 'dmm'")}

  # former call simulate(x, output_file, model_size) with positional arguments
  if (is.character(nsim) || is.null(nsim)) {
    warning("simulate(x, output_file, model_size) is deprecated: use simulate(x, output_file = ..., model_size = ...)")
    output_file <- nsim
    if (!is.null(seed)) model_size <- seed
    nsim <- 1
    seed <- NULL
  }
  if (!(.is_count(nsim) && nsim >= 1)) stop("'nsim' must be a positive integer")
  if (!is.null(seed)) set.seed(seed)

  if (is.null(model_size)) model_size <- object$length + 1L
  if (!(.is_count(model_size) && model_size >= 1)) stop("'model_size' must be a positive integer")
  if (model_size > object$length + 1) {
    stop("Simulated sequence is greater than model size")
  }
  if (model_size > 100000) {
    warning("The model size is greater than 100000. The simulate function could be time consuming!")
  }

  sims <- lapply(seq_len(nsim), function(i) .simulate_one(object, model_size))

  if(!is.null(output_file)){
    seqinr::write.fasta(sequences = sims, names = paste0("simulation_", seq_len(nsim)),
                        nbchar = 80, file.out = output_file)
  }

  if (nsim == 1L) sims[[1L]] else sims
}


# One sequence of length model_size simulated under the model x
.simulate_one <- function(x, model_size) {

  states <- x$states
  order <- x$order

  s <- length(states)
  nbl <- s^order
  simulated <- integer(model_size)

  #  first k states : a word of length k drawn according to the initial law
  ctx <- 1L
  if (order > 0L) {
    ctx <- sample.int(nbl, 1, prob = x$init[rownames(x$matrices$Pi0)])
    first <- ((ctx - 1L) %/% s^((order - 1L):0)) %% s + 1L
    simulated[seq_len(min(order, model_size))] <- first[seq_len(min(order, model_size))]
  }

  #  other states : each state depends on the k previous ones (index ctx of
  #  the word of length k), so the simulation is sequential
  if (model_size > order) {
    idx <- seq(order + 1L, model_size)
    j <- 0L
    # X_t is simulated[t + 1], drawn with the transition matrix at position t
    .for_positions(x, idx - 1L, function(P, p) {
      j <<- j + 1L
      st <- sample.int(s, 1, prob = matrix(P, nbl)[ctx, ])
      simulated[idx[j]] <<- st
      if (order > 0L) ctx <<- ((ctx - 1L) * s + st - 1L) %% nbl + 1L
    })
  }
  simulated_sequence <- states[simulated]

  return(simulated_sequence)
}


