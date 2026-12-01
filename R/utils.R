# Test for integer values Author : Geoffray Brelurut

.is_valid_integer <- function(num) {
  return(num >= 0 & (num - as.integer(num)) == 0)
}

# TRUE for a single non-negative integer value
.is_count <- function(num) {
  is.numeric(num) && length(num) == 1L && !is.na(num) && num >= 0 && num == round(num)
}

# Check the parameter 'sequences' and return a list of character vectors
.check_sequences <- function(sequences) {
  if (is.matrix(sequences) || is.array(sequences))
    stop("The parameter 'sequences' should be a list of character vector(s), not a matrix or an array")
  if (is.character(sequences)) sequences <- list(sequences)
  if (!is.list(sequences) || length(sequences) == 0L ||
      !all(vapply(sequences, is.character, logical(1))))
    stop("The parameter 'sequences' should be a character vector or a list of character vectors")
  sequences
}

# Index of the last state of each word of length k (words in the order of the
# rows of the transition matrices, states sorted)
.last_state_index <- function(s, k) {
  ((seq_len(s^k) - 1L) %% s) + 1L
}

# Transition matrix on the words of length k (order 1 matrix) at position pos
.word_transition_matrix <- function(x, pos) {
  P <- getTransitionMatrix(x, pos)
  if (x$order > 1L) P <- .overlap_states(P)
  P
}

# Function testing square matrices Author : Geoffray Brelurut
.is_square <- function(matrix) {
  if ( !is.matrix( matrix ) )
    stop( "argument matrix is not a matrix" )
  return(ncol(matrix) == nrow(matrix))
}


# Function defining coefficients of the polynome
.Polynomials_coeff <- function(degree) {
  pos <- seq(0, degree) / degree
  pos <- sapply(pos, function(pos, degree) {
    pow <- c()
    for (i in seq(0, degree)) {
      pow <- c(pow, pos^i)
    }
    return(pow)
  }, degree = degree)
  res <- solve(pos)
  colnames(res) <- paste0("t^", seq(0, degree))
  rownames(res) <- paste0("A_", seq(0, degree))
  return(res)
}




#  Author : Geoffray Brelurut,
# Function returning a vector of all possible kmers from an states
#
.get_mers <- function(size, states) {
  if (size == 1)
    return(states) else return(c(sapply(states, paste0, .get_mers(size - 1, states))))
}


#  Author : Alexandre Seiller
# Function correcting negative probabilities in transition matrix
.correct <- function(mat, degree, states){
  d <- degree
  S <- length(states)
  # values below 0 only by rounding errors are set to 0 without warning
  neg <- mat[mat < -sqrt(.Machine$double.eps)]
  if (length(neg) > 0) {
    warning(sprintf(paste0("%d negative estimated probabilit%s (minimum %.4g) set to 0; ",
                           "the rows of the transition matrices were normalized"),
                    length(neg), if (length(neg) > 1) "ies" else "y", min(neg)),
            call. = FALSE)
  }

  seq.from <- Vectorize(seq.default, vectorize.args = c("from","to"))
  temp <- as.vector(seq.from(from = c(1:c(d+1)), to = length(mat), by =c(d+1)))
  res <- pmax(mat[temp],0)

  normfunc <- function(vect_tm, n) {
    l_vect_tm = length(vect_tm)
    i <- c(seq_len(l_vect_tm %/% n) * n, if (l_vect_tm %% n) l_vect_tm else NULL)
    Sum <-diff(c(0L, cumsum(vect_tm)[i]))
    return(vect_tm/rep(Sum, each=S))
  }

  mat2 <- normfunc(res, S)
  mat2 <- mat2[order(temp)]

  return(mat2)
}







# Function giving powers of positions. Return A matrix of size [degree+1:1] : Anthomy Gilles
#
.powers_pos<-function(pos,degree) {
  l<-rep(pos,each=degree+1)
  p<-0:degree
  m<-matrix(l,nrow = degree+1)^p
  return(m)
}



## Functions for point estimate
## ---------------------------------------------------------------------

# Get position of a state (end) Author : Geoffray Brelurut
.get_pos <- function(word, sequence, size = NULL) {
  if (is.null(size))
    size <- nchar(word)
  pos <- which(sequence == word)
  pos <- pos + size - 1
  return(pos)
}

# Sequence into k mers Author : Geoffray Brelurut
.to_mers <- function(k, sequence) {
  # if size == 1 return seq
  seq <- sequence
  # else paste successive letters extra indices return NA
  if (k >= 2) {
    for (i in 2:k) {
      seq <- paste0(seq, sequence[i:(length(sequence) + i - 1)])
    }
  }
  return(seq)
}


# Get result matrix for point estimate
# Author :  Brelurut Geoffray, Alexandre Seiller
.result_matrix <- function(pos, degree, coef, model.length){
  # apply to each element of the list
  R <- sapply(pos, function(p, degree, coef, model.length) {
    if (length(p) == 0) return(rep(0, degree + 1))
    # Get Polynomials for every positions
    # p is the R index of the last letter of the word, i.e. t + 1 for X_t:
    # position of X_t normalized as t / n, as in getTransitionMatrix()
    p <- (p - 1) / model.length
    Polynomials <- coef %*% .powers_pos(p, degree)
    # Return sums
    return(rowSums(Polynomials))
  }, degree = degree, coef = coef, model.length = model.length)

  return(R)
}

# Get coefficient matrix for point estimate
# Author :  Brelurut Geoffray, Alexandre Seiller
.coef_matrix<-function(pos, degree, coef, model.length) {

  # Get all order mers
  pos <- (unlist(pos) - 1) / model.length
  # If some are found
  if(length(pos) != 0) {
    M <- coef %*% .powers_pos(pos, degree)
    M <- M %*% t(M)
    # Else all coeffs are 0
  } else {
    M <-matrix(rep(0, (degree+1)^2), nrow=degree+1)
  }

  return(M)
}


# Iternal function adding zeros to non square matrix Author : Geoffray Brelurut
.add_zeros <- function(vector, alphaSize, n, index) {
  # Get line modulo
  modulo <- index%%n
  # Set modulo to |A|^order-1 if equal to 0
  if(modulo == 0) modulo <- n
  # Add zeros to vector
  return(c(rep(0, alphaSize*(modulo - 1)), vector, rep(0, alphaSize*(n - modulo))))
}



# Function changing states to get order 1 square matrix Author : Geoffray Brelurut
.overlap_states <- function(mat) {
  # Get rownames
  rwnms <- rownames(mat)
  # Get states size |A|
  alphaSize <- ncol(mat)
  # Get |A|^order-1
  n <- nrow(mat)/alphaSize

  # Change states in matrix
  res <- sapply(1:nrow(mat), function(i, n, alphaSize, mat){
    .add_zeros(vector = mat[i,], n = n, alphaSize = alphaSize, index = i)
  }, n = n, alphaSize = alphaSize, mat = mat)

  # Set dim names
  rownames(res) <- rwnms
  colnames(res) <- rwnms
  # Return matrix
  return(t(res))
}



# Support Matrices getter (x = "Dmm" object)
.get_support_matrices <- function(x, pos = NULL) {
  if (is.null(pos)) {
    return(x$matrices)
  }
  if (pos > 0 & pos <= x$degree + 1) {
    return(x$matrices[[pos]])
  }
}



## .productProb: used to compute the initial distribution when init.estim == "prod"

.productProb <- function(length = 2, prob) {
  if (length == 1) {
    return(prob)
  } else {
    return(kronecker(prob, .productProb(length - 1, prob)))
  }
}





## Vectorized transition matrices
## ---------------------------------------------------------------------

# Transition matrices at the given positions, as an array
# [position, context (word of length k), state]: Pi_{t/n} = sum_i A_i(t/n) Pi_{i/d},
# negative values set to 0, then each row normalized (as getTransitionMatrix).
.transition_array <- function(x, positions) {
  s <- length(x$states)
  nbl <- s^x$order
  S <- t(vapply(seq_len(x$degree + 1L), function(i) as.vector(.get_support_matrices(x, i)),
                numeric(nbl * s)))
  coefs <- .Polynomials_coeff(x$degree) %*% .powers_pos(positions / x$length, x$degree)
  P <- pmax(crossprod(coefs, S), 0)
  P <- array(P, c(length(positions), nbl, s))
  P / as.vector(rowSums(P, dims = 2L))
}

# Apply f(P, position) to the transition matrices of the positions, computed by
# blocks (to bound the memory used by the array)
.for_positions <- function(x, positions, f) {
  size <- length(x$states)^(x$order + 1)
  block <- max(1L, floor(2e6 / size))
  for (b in split(seq_along(positions), ceiling(seq_along(positions) / block))) {
    A <- .transition_array(x, positions[b])
    for (j in seq_along(b)) f(A[j, , ], positions[b[j]])
  }
  invisible(NULL)
}

# Index (in the words of length k) of the word obtained by shifting the word r
# and adding the state c: used to build the order 1 matrix on the words
.shift_index <- function(s, k) {
  nbl <- s^k
  r <- rep(seq_len(nbl) - 1L, times = s)
  c <- rep(seq_len(s) - 1L, each = nbl)
  (r * s + c) %% nbl + 1L
}

# One step of the law v of the words of length k with the transition matrix P
# (rows: words of length k, columns: states)
.word_step <- function(v, P, shift) {
  s <- ncol(P)
  m <- length(v) / s
  # word r = (first state a, suffix u) -> word (u, c): sum over a of v[r] P[r, c]
  contrib <- array(v * P, c(m, s, s))
  out <- contrib[, 1, ]
  for (a in seq_len(s)[-1]) out <- out + contrib[, a, ]
  as.vector(t(matrix(out, m, s)))
}

# Law of the last state of the words of length k from the law v of the words
.last_state_law <- function(v, s) {
  rowSums(matrix(v, nrow = s))
}

# Order 1 transition matrix on the words of length k built from P (rows: words
# of length k, columns: states), with the words as row and column names
.word_matrix <- function(P, shift, rows) {
  nbl <- length(rows)
  Q <- matrix(0, nbl, nbl, dimnames = list(rows, rows))
  Q[cbind(rep(seq_len(nbl), times = ncol(P)), shift)] <- as.vector(P)
  Q
}

# Stationary law of the words of length k for the transition matrix P
.stationary_words <- function(P, shift, nbl) {
  Q <- .word_matrix(P, shift, seq_len(nbl))
  M <- t(Q) - diag(nbl)
  M[nbl, ] <- 1
  solve(M, c(rep(0, nbl - 1), 1))
}

# Stationary laws at the given positions: of the words of length k
# (words = TRUE) or of the states (marginal of the last state of the word)
.stationary_laws <- function(x, positions, words = FALSE) {
  s <- length(x$states)
  k <- x$order
  nbl <- s^k
  shift <- .shift_index(s, k)
  last <- .last_state_index(s, k)
  res <- matrix(NA_real_, length(positions), if (words) nbl else s)
  j <- 0L
  .for_positions(x, positions, function(P, p) {
    j <<- j + 1L
    v <- .stationary_words(matrix(P, nbl), shift, nbl)
    res[j, ] <<- if (words) v else as.vector(rowsum(v, last, reorder = TRUE))
  })
  res
}

# Probabilities of the words words[i] at the positions positions[i]: the k
# first states are drawn from the stationary law of Pi_{p/n}, the next ones
# with the transition matrices at their positions (as word_probability)
.word_probs_pairs <- function(x, words, positions) {
  k <- x$order
  states <- x$states
  s <- length(states)
  lett <- strsplit(words, "")
  L <- lengths(lett)
  if (!all(unlist(lett) %in% states)) stop("State is not in the state space")
  if (any(positions < 0)) stop("pos < 0 does not exist")
  if (any(positions + pmax(L - 1L, 0L) > x$length)) stop("Position outside model size")
  prob <- numeric(length(words))
  # blocks of pairs, to bound the memory used by the arrays
  for (b in split(seq_along(words), ceiling(seq_along(words) / 5000))) {
    pb <- positions[b]
    Lb <- L[b]
    lb <- lett[b]
    need <- sort(unique(unlist(lapply(seq_along(b), function(i) pb[i] + seq_len(max(Lb[i], 1L)) - 1L))))
    A <- .transition_array(x, need)
    at <- function(p) match(p, need)
    letter_at <- function(sel, j) match(vapply(lb[sel], `[`, "", j), states)
    if (k == 0L) {
      pr <- rep(1, length(b))
      for (j in seq_len(max(Lb))) {
        sel <- Lb >= j
        pr[sel] <- pr[sel] * A[cbind(at(pb[sel] + j - 1L), 1L, letter_at(sel, j))]
      }
    } else {
      rows <- rownames(x$matrices$Pi0)
      up <- unique(pb)
      shift <- .shift_index(s, k)
      stat <- t(vapply(up, function(p) .stationary_words(matrix(A[at(p), , ], s^k), shift, s^k),
                       numeric(s^k)))
      stat <- matrix(stat, ncol = s^k, dimnames = list(NULL, rows))
      si <- match(pb, up)
      pr <- numeric(length(b))
      long <- Lb >= k
      first <- vapply(lb, function(l) paste(l[seq_len(min(k, length(l)))], collapse = ""), "")
      pr[long] <- stat[cbind(si[long], match(first[long], rows))]
      for (i in which(!long)) pr[i] <- sum(stat[si[i], substr(rows, 1, Lb[i]) == first[i]])
      if (max(Lb) > k) for (j in (k + 1):max(Lb)) {
        sel <- Lb >= j
        ctx <- vapply(lb[sel], function(l) paste(l[(j - k):(j - 1)], collapse = ""), "")
        pr[sel] <- pr[sel] * A[cbind(at(pb[sel] + j - 1L), match(ctx, rows), letter_at(sel, j))]
      }
    }
    prob[b] <- pr
  }
  prob
}

# Number of free parameters of a drifting Markov model (without the initial law)
.nb_param <- function(x) {
  (x$degree + 1) * length(x$states)^x$order * (length(x$states) - 1)
}
