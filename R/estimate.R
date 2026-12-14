#' Estimate spatial covariance matrices
#'
#' This function estimates the spatial covariance parameter from  
#' matrix-variate observation data over multiple sessions. 
#'
#' @param data List with length `m` of 3-dimensional array (`p*q*n.l`) containing `n.l` matrix observations of dimension `p*q` over sessions `l` = 1, ..., m.
#' @param lambdas Sequence of group lasso penalty hyperparameters. Default is determined by `p`, `q`, `m`, and `n.l`'s. 
#' @param eps Threshold value for convergence. Default is 1e-4.
#' @param maxit Maximum number of iteration. Default is 10,000.
#' @param verbose Boolean with default `FALSE`.
#' @return List output containing the spatial estimation result
#' 
#'   `W.hat.S` List of Omega.hat.S, the estimate of the spatial precision matrix, at each session.
#'
#'   `S.hat.S` List of Sigma.hat.S, the estimate of the spatial covariance matrix, at each session.
#'
#'   `b.hat.S` List of beta.hat.S, the estimate of the spatial regression parameters, at each session.
#'
#'   `P.hat.S` List of Phi.hat.S, the estimate of the spatial residual covariance, at eachs ession.
#' @export
est.spatial<- function(data, lambdas=NULL, eps=1e-4, maxit=1e+4, verbose=FALSE){
    # Dimension of data
    m = length(data) # No. of sessions
    p = dim(data[[1]])[1] # No. of timesteps
    q = dim(data[[1]])[2] # No. of spatial channels
    
    # No. of trials in each session
    ns = unlist(lapply(data, function(x){dim(x)[3]}))
    sess.id = unlist(lapply(1:m, function(l){rep(l,ns[l])}))

    # Default lambda
    if(is.null(lambdas)){
        lambdas = c(sqrt((m+log(q*m*min(ns)*p))/(min(ns)*p)))
    }
    num.lambda = length(lambdas)

    e.hat.S = array(0, dim=c(q,p,sum(ns),num.lambda))    # epsilon.hat.S
    b.hat.S = array(-1, dim=c(q,q,m,num.lambda))         # beta.hat.S
    for(j in 1:q){
        if(verbose){ 
            cat('spatial group lasso at i=', j,'\n') 
            flush.console()
        }

        # Stack spatial observations across trials and times
        sd.X.group = lapply(data, function(x){
            sqrt(apply(x[,-j,]**2, 2, mean))})
        X.tilde.group = matrix(bdiag(lapply(1:m, function(l){
            matrix(aperm(data[[l]][,-j,], c(2,1,3)), 
                   nrow=q-1, ncol=p*ns[l]) / sd.X.group[[l]]})), 
            nrow=(q-1)*m, ncol=p*sum(ns))
        Y.group = matrix(unlist(lapply(data, function(x){c(x[,j,])})),
                         nrow=1, ncol=p*sum(ns))
        
        # gglasso requires contiguous column blocks for the groups.
        # The original design is ordered by session, then predictor.
        group.session <- rep(seq_len(q - 1L), times = m)
        column.order <- order(group.session)
        inverse.order <- order(column.order)
        X.grouped <- t(X.tilde.group)[, column.order, drop = FALSE]

        # Group the same predictor's coefficients across sessions.
        ret.gglasso = gglasso::gglasso(
            x=X.grouped, y=t(Y.group),
            group=group.session[column.order], lambda=lambdas,
            eps = eps, maxit = maxit, intercept=FALSE)

        # Predictions must use the same column order as the fitted object.
        e.hat.S[j,,,] = c(Y.group) - predict(ret.gglasso, X.grouped)
        # Restore session order before scaling and array reconstruction.
        beta.session <- ret.gglasso$beta[inverse.order, , drop = FALSE]
        b.hat.S[-j,j,,] = beta.session / unlist(sd.X.group)
    }    
    
    # List epsilon.hat.S and beta.hat.S across sessions
    e.hat.S = lapply(1:m, function(l){
        array(e.hat.S[,,sess.id==l,], c(q,p,ns[l],num.lambda))
    })
    b.hat.S = lapply(1:m, function(l){
        array(b.hat.S[,,l,], c(q,q,num.lambda))
    })
    
    #Phi.bar.S
    P.bar.S = lapply(1:m, function(l){
        array(apply(array(e.hat.S[[l]], c(q,p*ns[l],num.lambda)), 3,
            function(x){x %*% t(x) / (p*ns[l])}), c(q,q,num.lambda))
    })
    #Phi.hat.S
    P.hat.S = lapply(1:m, function(l){
        dgPb.S = array(rep(apply(P.bar.S[[l]],3,diag),q), c(q,num.lambda,q))
        bhPb.S = b.hat.S[[l]] * aperm(dgPb.S, c(1,3,2))

        return(- P.bar.S[[l]] - bhPb.S - aperm(bhPb.S, c(2,1,3)))
    })
    
    #Omega.hat.S
    W.hat.S = lapply(P.hat.S, function(x){
        dgPh.S = array(rep(apply(x,3,diag),q), c(q,num.lambda,q))

        return(x / aperm(dgPh.S,c(1,3,2)) / aperm(dgPh.S,c(3,1,2)))
    })
    #Sigma.hat.S
    S.hat.S = lapply(W.hat.S, function(x){
        array(apply(x,3,solve), c(q,q,num.lambda))
    })
    
    return(list(W.hat.S=W.hat.S, S.hat.S=S.hat.S, b.hat.S=b.hat.S, P.hat.S=P.hat.S))
}

#' Estimate MMGE spatial matrices with a CV-selected penalty for each node
#'
#' @param data List of numeric arrays: time x channel x independent trial.
#'   Time and channel dimensions must agree across sessions.
#' @param lambdas Positive candidate penalties, sorted internally in decreasing
#'   order. NULL uses gglasso's automatically generated path for each node.
#' @param eps,maxit Solver controls, with the same defaults as est.spatial.
#' @param verbose Print progress for each node.
#' @param nfolds Number of trial folds (at least 3). When folds are generated,
#'   this is reduced to the smallest session's trial count if necessary.
#' @param foldid Optional LIST of trial-fold labels, one vector per session,
#'   each of length dim(data[[l]])[3]. Every session must contain every label
#'   1,...,K, with K >= 3. This overrides nfolds. All time points of a trial
#'   stay together; the same folds are reused for all nodes.
#' @param rule "lambda.min" minimizes held-out squared prediction error.
#'   "lambda.1se" uses gglasso's one-SE choice (see Details).
#' @param seed Optional seed for generating folds, preserving the caller's RNG
#'   state. Ignored when foldid is supplied.
#' @param keep.cv Retain cv.gglasso objects for plotting or inspection.
#'
#' @details One lambda is selected for each response node j, shared across all
#'   sessions in that node's group regression. Coefficients come from the
#'   full-data path stored in cv.gglasso; no second fit is needed. Selected
#'   residuals and coefficients are assembled BEFORE MMGE's bias correction.
#'
#'   Original session-specific RMS predictor scaling and intercept=FALSE are
#'   preserved. Consequently scaling is computed on the full data, not inside
#'   each training fold. Strict fold-specific preprocessing requires a manual
#'   CV loop rather than this direct cv.gglasso adaptation.
#'
#'   Trials must be independent. If trials are dependent, supply valid grouped
#'   trial folds. The optional lambda.1se rule uses the package's observation-
#'   level SE, not a trial-cluster SE. CV minimizes prediction loss; it neither
#'   maximizes graph AUC nor enforces nominal FPR. Inferential calibration with
#'   these data-selected node-specific penalties requires separate assessment.
#'
#' @return W.hat.S, S.hat.S, b.hat.S and P.hat.S have the original MMGE format:
#'   lists of q x q x 1 arrays, one per session. The last dimension denotes the
#'   single assembled fit, not a common lambda across nodes. b.hat.S[[l]][i,j,1]
#'   is predictor i's coefficient in response j's regression; diagonal = -1.
#'   Extra fields: lambda.selected, lambda.min, lambda.1se (length q), cv.curves,
#'   trial.foldid, foldid (expanded regression-row labels), nfolds, rule,
#'   lambdas (the supplied sorted grid, or NULL), and optionally cv.fits.
#'   The raw cv.fits use columns ordered by predictor, then session. Each
#'   retained object's column.order maps its columns to the original
#'   session-ordered design: X.grouped = X.session[, column.order].
#'   Returned b.hat.S arrays retain the original channel/session indexing.
est.spatial.cv <- function(data, lambdas = NULL, eps = 1e-4, maxit = 1e4,
                           verbose = FALSE, nfolds = 5L, foldid = NULL,
                           rule = c("lambda.min", "lambda.1se"),
                           seed = NULL, keep.cv = FALSE) {
    rule <- match.arg(rule)
    if (!requireNamespace("gglasso", quietly = TRUE))
        stop("Install gglasso first: install.packages('gglasso').")
    if (!is.list(data) || !length(data))
        stop("data must be a nonempty list of time x channel x trial arrays.")
    valid <- vapply(data, function(z) is.numeric(z) &&
        length(dim(z)) == 3L && all(dim(z) > 0L) && all(is.finite(z)), logical(1))
    if (!all(valid)) stop("Each session must be a finite numeric 3D array.")
    m <- length(data)
    p <- dim(data[[1L]])[1L]
    q <- dim(data[[1L]])[2L]
    ns <- vapply(data, function(z) dim(z)[3L], integer(1))
    if (q < 2L || !all(vapply(data, function(z)
        identical(dim(z)[1:2], c(p, q)), logical(1))))
        stop("Sessions must share time and channel dimensions, with q >= 2.")
    positive.scalar <- function(z) is.numeric(z) && length(z) == 1L &&
        is.finite(z) && z > 0
    if (!positive.scalar(eps) || !positive.scalar(maxit) ||
        maxit != floor(maxit) || maxit > .Machine$integer.max)
        stop("eps must be positive; maxit must be a positive integer.")
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose) ||
        !is.logical(keep.cv) || length(keep.cv) != 1L || is.na(keep.cv))
        stop("verbose and keep.cv must each be TRUE or FALSE.")
    if (!is.null(lambdas)) {
        if (!is.numeric(lambdas) || any(!is.finite(lambdas)) || any(lambdas <= 0))
            stop("lambdas must contain finite positive numbers.")
        lambdas <- sort(unique(lambdas), decreasing = TRUE)
        # if (length(lambdas) < 2L) stop("Supply at least two distinct lambdas for CV.")
    }

    if (is.null(foldid)) {
        if (!positive.scalar(nfolds) || nfolds != floor(nfolds) || nfolds < 3L)
            stop("nfolds must be an integer >= 3.")
        K <- as.integer(min(nfolds, min(ns)))
        if (K < 3L) stop("Whole-trial CV requires at least 3 trials per session.")
        if (K < nfolds) warning("Reducing nfolds to ", K,
                               ", the smallest session's trial count.")
        if (!is.null(seed)) {
            if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                seed < 0 || seed > .Machine$integer.max || seed != floor(seed))
                stop("seed must be NULL or a nonnegative integer seed.")
            had.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
            if (had.seed) old.seed <- get(".Random.seed", envir = .GlobalEnv)
            on.exit({
                if (had.seed) assign(".Random.seed", old.seed, envir = .GlobalEnv)
                else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
                    rm(".Random.seed", envir = .GlobalEnv)
            }, add = TRUE)
            set.seed(seed)
        }
        trial.foldid <- lapply(ns, function(n) sample(rep(seq_len(K), length.out = n)))
    } else {
        if (!is.list(foldid) || length(foldid) != m ||
            !all(vapply(seq_len(m), function(l) {
                f <- foldid[[l]]
                is.numeric(f) && length(f) == ns[l] && all(is.finite(f)) &&
                    all(f >= 1 & f == floor(f))
            }, logical(1))))
            stop("foldid must be a list of positive integer trial labels, one vector per session.")
        K <- max(unlist(foldid, use.names = FALSE))
        if (K < 3L || K > min(ns) || !all(vapply(foldid, function(f)
            setequal(f, seq_len(K)), logical(1))))
            stop("Every session must contain every fold label 1,...,K, with K >= 3.")
        K <- as.integer(K)
        trial.foldid <- lapply(foldid, as.integer)
    }
    row.foldid <- unlist(lapply(trial.foldid, rep, each = p), use.names = FALSE)

    # Rows: session, then trial, then time (time varies fastest).
    observations <- lapply(data, function(z)
        matrix(aperm(z, c(1L, 3L, 2L)), ncol = q))
    rms <- lapply(observations, function(z) sqrt(colMeans(z^2)))
    if (any(!is.finite(unlist(rms))) || any(unlist(rms) <= 0))
        stop("Every channel must have a positive finite RMS in every session.")
    ends <- cumsum(p * ns)
    starts <- c(1L, head(ends, -1L) + 1L)
    row.indices <- lapply(seq_len(m), function(l) seq.int(starts[l], ends[l]))
    residuals <- lapply(observations, function(z) matrix(0, nrow(z), q))
    b.hat.S <- lapply(seq_len(m), function(l) array(-diag(q), c(q, q, 1L)))
    lambda.selected <- lambda.min <- lambda.1se <- numeric(q)
    cv.curves <- vector("list", q)
    if (keep.cv) cv.fits <- vector("list", q)

    for (j in seq_len(q)) {
        if (verbose) message("Spatial CV at node ", j, " / ", q)
        predictors <- setdiff(seq_len(q), j)
        X <- matrix(0, nrow = sum(p * ns), ncol = (q - 1L) * m)
        scales <- unlist(lapply(rms, function(s) s[predictors]), use.names = FALSE)
        for (l in seq_len(m)) {
            columns <- (l - 1L) * (q - 1L) + seq_len(q - 1L)
            X[row.indices[[l]], columns] <- sweep(
                observations[[l]][, predictors, drop = FALSE],
                2L, rms[[l]][predictors], "/")
        }
        y <- unlist(lapply(observations, function(z) z[, j]), use.names = FALSE)

        # Make each predictor's across-session group contiguous for gglasso.
        group.session <- rep(seq_len(q - 1L), times = m)
        column.order <- order(group.session)
        inverse.order <- order(column.order)

        # gglasso 1.6 PRINTS some convergence failures instead of issuing
        # warnings. Capture those as well; incomplete fold paths must not
        # silently determine lambda. Increase maxit if convergence fails.
        solver.output <- utils::capture.output(cv <- withCallingHandlers(
            gglasso::cv.gglasso(x = X[, column.order, drop = FALSE], y = y,
                group = group.session[column.order], lambda = lambdas,
                loss = "ls", pred.loss = "L2", intercept = FALSE,
                foldid = row.foldid, nfolds = K, eps = eps, maxit = maxit),
            warning = function(w) stop("cv.gglasso warning at node ", j, ": ",
                                       conditionMessage(w), call. = FALSE)))
        if (any(grepl("gglasso fortran code", solver.output, fixed = TRUE)) ||
            !isTRUE(cv$gglasso.fit$jerr == 0))
            stop("Incomplete gglasso fit at node ", j,
                 "; increase maxit or adjust the candidate path. ",
                 paste(solver.output, collapse = " "))
        if (!is.null(lambdas) && !isTRUE(all.equal(cv$lambda, lambdas,
                                                  check.attributes = FALSE)))
            stop("The full requested lambda path was not fitted at node ", j, ".")
        if (any(!is.finite(cv$cvm)) || any(!is.finite(cv$cvsd)))
            stop("Nonfinite CV loss or SE at node ", j, ".")
            
        lambda.min[j] <- cv$lambda.min
        lambda.1se[j] <- cv$lambda.1se
        lambda.selected[j] <- cv[[rule]]
        k <- match(lambda.selected[j], cv$gglasso.fit$lambda)
        if (is.na(k)) stop("Selected lambda is absent from the full-data fit.")
            
        # Restore session order to match X, scales, and coefficient arrays.
        beta.standardized <- as.numeric(cv$gglasso.fit$beta[inverse.order, k])
        e <- y - drop(X %*% beta.standardized)
            
        beta.original <- matrix(beta.standardized / scales, nrow = q - 1L, ncol = m)
        for (l in seq_len(m)) {
            residuals[[l]][, j] <- e[row.indices[[l]]]
            b.hat.S[[l]][predictors, j, 1L] <- beta.original[, l]
        }
        cv.curves[[j]] <- data.frame(lambda = cv$lambda, cvm = cv$cvm,
            cvsd = cv$cvsd, selected = cv$lambda == lambda.selected[j])
        if (keep.cv) {
            cv$column.order <- column.order
            cv.fits[[j]] <- cv
        }
    }

    # Reconstruct from the node-wise selected coefficients and residuals.
    # Row i of beta is weighted by residual variance i, as in est.spatial.
    P.hat.S <- W.hat.S <- S.hat.S <- vector("list", m)
    for (l in seq_len(m)) {
        P.bar <- crossprod(residuals[[l]]) / (p * ns[l])
        bhPb <- sweep(b.hat.S[[l]][, , 1L], 1L, diag(P.bar), "*")
        P.hat <- -P.bar - bhPb - t(bhPb)
        if (any(!is.finite(P.hat)) || any(diag(P.hat) <= 0))
            stop("Nonpositive or nonfinite residual variance in session ", l, ".")
        W.hat <- P.hat / outer(diag(P.hat), diag(P.hat))
        S.hat <- tryCatch(solve(W.hat), error = function(e)
            stop("Cannot invert W.hat.S in session ", l, ": ", conditionMessage(e)))
        P.hat.S[[l]] <- array(P.hat, c(q, q, 1L))
        W.hat.S[[l]] <- array(W.hat, c(q, q, 1L))
        S.hat.S[[l]] <- array(S.hat, c(q, q, 1L))
    }
    result <- list(W.hat.S = W.hat.S, S.hat.S = S.hat.S,
        b.hat.S = b.hat.S, P.hat.S = P.hat.S,
        lambda.selected = lambda.selected, lambda.min = lambda.min,
        lambda.1se = lambda.1se, cv.curves = cv.curves,
        trial.foldid = trial.foldid, foldid = row.foldid,
        nfolds = K, rule = rule, lambdas = lambdas)
    if (keep.cv) result$cv.fits <- cv.fits
    result
}

#' Estimate temporal covariance matrices
#'
#' This function estimates the temporal covariance parameter from  
#' matrix-variate observation data over multiple sessions. 
#'
#' @param data List with length `m` of 3-dimensional array (`p*q*n`) containing `n` matrix observations of dimension `p*q` over `m` sessions
#' @param order.T Order for the temporal AR models. A numeric for all sessions or a sequence of a different order for each session can be given. If not provided, the default value is determined using `decay.T
#' @param decay.T Decay rate of AR parameter. A numeric for all sessions or a sequence of a different rate for each session can be given. Default is 0.5.
#' @param verbose Boolean with default `FALSE`
#' @return List output containing the temporal estimation result
#'
#'   `W.hat.T` List of Omega.hat.T, the estimate of the temporal precision matrix, at each session.
#'
#'   `S.hat.T` List of Sigma.hat.T, the estimate of the temporal covariance matrix, at each session.
#'
#'   `b.hat.T` List of beta.hat.T, the estimate of the temporal regression parameters, at each session.
#' 
#'   `P.hat.T` List of Phi.hat.T, the estimate of the temporal residual variances, at each session
#' @export
est.temporal <- function(data, order.T=NULL, decay.T=NULL, verbose=FALSE){
    # Dimension of data
    m = length(data) # No. of sessions
    p = dim(data[[1]])[1] # No. of time points
    q = dim(data[[1]])[2] # No. of space points
    
    # No. of trials in each session
    ns = unlist(lapply(data, function(x){dim(x)[3]}))
    sess.id = unlist(lapply(1:m, function(l){rep(l,ns[l])}))
    
    # Default values for decay.T and order.T
    if(is.null(decay.T)){
        decay.T = rep(0.5, m)
    }
    if(is.null(order.T)){
        order.T =  floor((ns*q)^(1/(2*decay.T+2)))
    }
    if(length(order.T)==1){
        order.T = rep(order.T, m)
    } 
    if(length(order.T) != m){
        stop("The length of order.T should match that of data")
    }
  
    e.hat.T = array(0, dim=c(p,q,sum(ns)))
    b.hat.T = array(0, dim=c(p,p,m))
    
    # Trivial calculation on t=1
    if(verbose){ 
        cat('temporal AR fit at t=', 1,'\n') 
        flush.console()
    }
    e.hat.T[1,,] = unlist(lapply(data, function(x){x[1,,]}))
    for(t in 2:p){
        if(verbose){ 
            cat('temporal AR fit at t=', t,'\n') 
            flush.console()
        }
        # Stack spatial observations across trials and times
        X.AR = lapply(1:m, function(l){
            matrix(data[[l]][max(1,t-order.T[l]):(t-1),,],
            nrow=min(t-1,order.T[l]), ncol=q*ns[l])})
        Y.AR = lapply(1:m, function(l){matrix(data[[l]][t,,],
            nrow=1, ncol=q*ns[l])})
        
        # Fit autoregressive model 
        XX.AR = lapply(1:m, function(l){
            X.AR[[l]] %*% t(X.AR[[l]])})
        XY.AR = lapply(1:m, function(l){
            X.AR[[l]] %*% t(Y.AR[[l]])})

        b.hat.AR = lapply(1:m, function(l){
            MASS::ginv(XX.AR[[l]]) %*% XY.AR[[l]]})
        e.hat.AR = lapply(1:m, function(l){
            Y.AR[[l]] - t(b.hat.AR[[l]]) %*% X.AR[[l]]})

        e.hat.T[t,,] = unlist(e.hat.AR)
        b.hat.T[1:(t-1),t,] = unlist(lapply(1:m, function(l){
            b.hat.l = array(0, c(t-1))
            b.hat.l[max(1,t-order.T[l]):(t-1)] = b.hat.AR[[l]]
            return(b.hat.l)
        }))
    }
    
    # List epsilon.hat.T and beta.hat.T across sessions
    e.hat.T = lapply(1:m, function(l){
        e.hat.T[,,sess.id==l]
    })
    b.hat.T = lapply(1:m, function(l){
        b.hat.T[,,l]
    })
    
    # Phi.hat.T
    P.hat.T = lapply(1:m, function(l){
        apply(e.hat.T[[l]]**2, 1, sum) / (ns[l]*q - pmin((1:p)-1,order.T[l]))  
    })
    # Sigma.hat.T
    S.hat.T = lapply(1:m, function(l){
        invIA = MASS::ginv(diag(p) - b.hat.T[[l]])
        S.hat.l = t(invIA) %*% diag(P.hat.T[[l]]) %*% invIA
        return(S.hat.l / sum(diag(S.hat.l)) * p)
    })
    # Omega.hat.T
    W.hat.T = lapply(1:m, function(l){
        MASS::ginv(S.hat.T[[l]])
    })
  
    return(list(W.hat.T=W.hat.T, S.hat.T=S.hat.T, b.hat.T=b.hat.T, P.hat.T=P.hat.T))
}
                          
#' Estimate temporal covariance matrices with a cross-validated AR order
#'
#' @param data List of p x q x n_l arrays (time x channel x independent trial).
#'   As in est.temporal(), the matrix observations are assumed to have mean zero.
#' @param orders Candidate AR orders. Each session uses its own validation
#'   scores to choose from this common grid. A single candidate is also scored.
#'   By default, use the feasible members of c(1, 3, 5, 8, 12, 20).
#'   For a direct fit at prescribed orders, use est.temporal(data, order.T = ...).
#' @param verbose Print the selected orders and pass verbose to est.temporal().
#' @param nfolds Requested number of trial folds (default 5).
#' @param foldid Optional list containing one vector of fold labels per session.
#'   Frobenius CV also accepts the trial.foldid returned by a previous fit,
#'   including its lists of leave-two-out pairs.
#' @param seed Optional seed for random prediction folds. Supplied folds and
#'   Frobenius splits are deterministic. Setting seed preserves the caller's RNG.
#' @param criterion "prediction" for held-out temporal prediction MSE, or
#'   "frobenius" for the paired-trial score targeting ||Sigma_T||_F^2 / p,
#'   with trace(Sigma_T) = p under separable covariance.
#' @param split Frobenius splitting rule. "auto" uses supplied folds if each
#'   contains at least two trials. With no supplied folds, it uses leave-two-out
#'   for n_l < 10 and balanced folds otherwise. Supplied singleton folds also
#'   trigger leave-two-out. "folds" or "leave_two_out" forces that rule.
#' @param refit If FALSE, return just the tuning results, without a full-data fit.
#' @param rule "order.min" selects the order with minimum CV loss (default).
#'   "order.1se" selects the smallest order within one SE of the minimum.
#' @param keep.cv If TRUE, also return cv.fits, one CV record per session,
#'   with the order path, scores, validation splits and held-out losses.
#' @details For disjoint folds, cvsd is the fold-level standard error, weighted
#'   by held-out trial counts. With K folds, weights w and fold losses L,
#'   its square is K/(K-1) * sum(w^2 * (L-cvm)^2). For leave-two-out,
#'   delete all scored pairs involving one trial at a time and take the usual
#'   delete-one jackknife SE of the remaining pair means. This approximation
#'   holds the previously fitted pair models fixed. Both SEs are tuning heuristics.
#' @return W.hat.T, S.hat.T, b.hat.T and P.hat.T are the full-data estimates
#'   at order.selected. order.selected, order.min and order.1se have one entry
#'   per session. cv.curves contains one data frame per session with columns
#'   order, cvm, cvsd and selected. orders is the sorted supplied grid, or NULL
#'   for automatic grids, which are reported in the curves. rule records the
#'   selection rule. nfolds is the actual split count, one per session when
#'   counts differ. For disjoint folds, trial.foldid gives labels by session
#'   and foldid repeats each label q times (the channel rows for one trial
#'   at one temporal AR regression), concatenated by session. For a leave-two-out
#'   session, trial.foldid contains its held-out trial pairs; if any session
#'   uses overlapping pairs, foldid is NULL. On refitted results, the order.T
#'   attribute contains the selected order for each session.
#'   The cv attribute includes raw held-out losses when keep.cv = TRUE.
#' @examples
#' \dontrun{
#' fit <- est.temporal.cv(data, orders = c(1L, 3L, 5L), criterion = "frobenius",
#'                        rule = "order.min", keep.cv = TRUE)
#' fit$order.selected       # One AR order per session
#' fit$cv.curves[[1L]]      # order, cvm, cvsd, selected for session 1
#' fit$S.hat.T[[1L]]        # Session 1 covariance refitted on all its trials
#' fit$cv.fits[[1L]]$fold.loss
#' }
#' @export
est.temporal.cv <- function(data, orders = NULL, verbose = FALSE,
                            nfolds = 5L, foldid = NULL, seed = NULL,
                            criterion = c("prediction", "frobenius"),
                            split = c("auto", "folds", "leave_two_out"),
                            refit = TRUE, rule = c("order.min", "order.1se"),
                            keep.cv = FALSE) {
    if (!is.list(data) || !length(data))
        stop("data must be a nonempty list of session arrays.")
    m <- length(data)
    if (!is.logical(refit) || length(refit) != 1L || is.na(refit))
        stop("refit must be TRUE or FALSE.")
    if (!is.logical(keep.cv) || length(keep.cv) != 1L || is.na(keep.cv))
        stop("keep.cv must be TRUE or FALSE.")

    criterion <- match.arg(criterion)
    split <- match.arg(split)
    rule <- match.arg(rule)
    if (criterion == "prediction" && split == "leave_two_out")
        stop("split = 'leave_two_out' applies to the Frobenius criterion.")
    
    valid <- vapply(data, function(x)
        is.numeric(x) && length(dim(x)) == 3L && all(dim(x) > 0L) &&
            all(is.finite(x)), logical(1))
    if (!all(valid)) stop("Each session must be a finite numeric p x q x n array.")
    
    pq <- dim(data[[1L]])[1:2]
    p <- pq[1L]
    q <- pq[2L]
    if (p < 2L || !all(vapply(data, function(x)
        identical(dim(x)[1:2], pq), logical(1))))
        stop("Sessions must share time and channel dimensions, with p >= 2.")
                              
    ns <- vapply(data, function(x) dim(x)[3L], integer(1))
    min.n <- if (criterion == "prediction") 2L else 3L
    if (any(ns < min.n)) stop(criterion, " CV needs at least ", min.n, " trials per session.")

    if (!is.null(orders)) {
        if (!is.numeric(orders) || !is.null(dim(orders)) || !length(orders) ||
            any(!is.finite(orders)) || any(orders != floor(orders) | orders < 1L | orders >= p))
            stop("orders must contain positive integers smaller than the time dimension.")
        orders <- sort(unique(as.integer(orders)))
    }

    if (!is.null(foldid)) {
        if (!is.list(foldid) || length(foldid) != m ||
            !all(vapply(seq_len(m), function(l) {
                f <- foldid[[l]]
                if (is.list(f))
                    return(criterion == "frobenius" && split != "folds" &&
                        length(f) == choose(ns[l], 2L) &&
                        identical(f, utils::combn(ns[l], 2L, simplify = FALSE)))
                is.numeric(f) && length(f) == ns[l] && all(is.finite(f)) &&
                    all(f >= 1 & f == floor(f)) && length(unique(f)) >= 2L
            }, logical(1)))) stop("Supply valid trial-fold labels or returned Frobenius pairs for each session.")
    } else if (length(nfolds) != 1L || !is.numeric(nfolds) || !is.finite(nfolds) ||
               nfolds != floor(nfolds) || nfolds < 2L) {
        stop("nfolds must be an integer >= 2.")
    }
    if (criterion == "prediction" && is.null(foldid)) {
        if (!is.null(seed)) {
            if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                seed < 0 || seed > .Machine$integer.max || seed != floor(seed))
                stop("seed must be a nonnegative integer.")
            old.seed <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
            on.exit({
                if (!is.null(old.seed)) assign(".Random.seed", old.seed, .GlobalEnv)
                else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
                    rm(".Random.seed", envir = .GlobalEnv)
            }, add = TRUE)
            set.seed(seed)
        }
        K <- min(nfolds, ns)
        foldid <- lapply(ns, function(n) sample(rep(seq_len(K), length.out = n)))
    }

    order.selected <- order.min <- order.1se <- integer(m)
    cv.curves <- splits <- trial.foldid <- vector("list", m)
    # Tuning-only callers also receive the original detailed diagnostics.
    retain.losses <- keep.cv || !refit
    if (retain.losses) {
        fold.loss <- vector("list", m)
        if (criterion == "prediction") trial.loss <- vector("list", m)
    }
    cv.fits <- if (keep.cv) vector("list", m) else NULL
    split.type <- character(m)
    for (l in seq_len(m)) {
        n <- ns[l]
        f <- if (is.null(foldid)) rep(seq_len(min(nfolds, n %/% 2L)), length.out = n)
             else foldid[[l]]
        use.pairs <- is.list(f)
        heldout <- if (use.pairs) f else unname(base::split(seq_len(n), f))
        if (criterion == "frobenius" && !use.pairs) {
            valid.folds <- length(heldout) >= 2L && min(lengths(heldout)) >= 2L
            use.pairs <- split == "leave_two_out" ||
                (split == "auto" && (!valid.folds || (is.null(foldid) && n < 10L)))
            if (use.pairs) heldout <- utils::combn(n, 2L, simplify = FALSE)
            else if (!valid.folds) stop("Frobenius CV needs at least two trials per validation fold.")
        }
        split.type[l] <- if (use.pairs) "leave_two_out" else "folds"
        splits[[l]] <- heldout
        trial.foldid[[l]] <- if (use.pairs) heldout else f
        Nmin <- q * (n - max(lengths(heldout)))
        grid <- orders
        if (is.null(grid)) {
            grid <- c(1L, 3L, 5L, 8L, 12L, 20L)
            grid <- grid[grid < min(p, Nmin)]
        }
        if (!length(grid) || any(grid >= Nmin))
            stop("Session ", l, ": candidate orders must be < q times the smallest training trial count.")

        grams <- lapply(seq_len(n), function(i)
            tcrossprod(matrix(data[[l]][, , i], p, q)))
        frob <- criterion == "frobenius"
        if (frob) {
            traces <- vapply(grams, function(g) sum(diag(g)), numeric(1))
            scale <- mean(traces) / (q * p)
            if (!is.finite(scale) || scale <= 0) stop("Nonpositive temporal data scale.")
        } else {
            per.trial <- matrix(NA_real_, n, length(grid), dimnames = list(NULL, grid))
        }
        losses <- matrix(NA_real_, length(heldout), length(grid), dimnames = list(NULL, grid))
        for (s in seq_along(heldout)) {
            ids <- heldout[[s]]
            G <- Reduce(`+`, grams[-ids])
            N <- q * (n - length(ids))
            if (frob) {
                # Prefix sums count every distinct held-out pair exactly once.
                prefix <- grams[[ids[1L]]]
                tr.prefix <- traces[ids[1L]]
                aa <- bb <- 0
                for (i in ids[-1L]) {
                    aa <- aa + sum(prefix * grams[[i]])
                    bb <- bb + tr.prefix * traces[i]
                    prefix <- prefix + grams[[i]]
                    tr.prefix <- tr.prefix + traces[i]
                }
                denom <- choose(length(ids), 2L) * q^2
                A <- aa / (denom * p)
                B <- bb / (denom * p^2)
            }
            for (j in seq_along(grid)) {
                h <- grid[j]
                L <- diag(p)
                for (t in 2:p) {
                    ix <- seq.int(max(1L, t - h), t - 1L)
                    L[t, ix] <- -drop(MASS::ginv(G[ix, ix, drop = FALSE]) %*% G[ix, t])
                }
                if (frob) {
                    df <- N - pmin(seq_len(p) - 1L, h)
                    phi <- rowSums((L %*% G) * L) / df
                    invL <- MASS::ginv(L)
                    S <- sweep(invL, 2L, phi, "*") %*% t(invL)
                    kappa <- p * sum(S^2) / sum(diag(S))^2
                    losses[s, j] <- (B * kappa^2 - 2 * A * kappa) / scale^2
                } else {
                    H <- crossprod(L)
                    per.trial[ids, j] <- vapply(grams[ids], function(g)
                        sum(H * g) / (p * q), numeric(1))
                    losses[s, j] <- mean(per.trial[ids, j])
                }
            }
        }
        weights <- lengths(heldout) / sum(lengths(heldout))
        cvm <- if (frob) drop(crossprod(weights, losses)) else colMeans(per.trial)
        centered <- sweep(losses, 2L, cvm, "-")
        if (use.pairs) {
            # Dropping trial i removes all n-1 pair losses incident on i.
            pairs <- do.call(rbind, heldout)
            incident <- rowsum(rbind(centered, centered), c(pairs[, 1L], pairs[, 2L]))
            delta <- incident / choose(n - 1L, 2L)
            cvsd <- sqrt((n - 1L) / n * colSums(delta^2))
        } else {
            K <- length(heldout)
            cvsd <- sqrt(K / (K - 1L) * colSums((weights * centered)^2))
        }
        if (any(!is.finite(c(cvm, cvsd)))) stop("Nonfinite CV loss or SE in session ", l, ".")
        best <- which.min(cvm)
        order.min[l] <- grid[best]
        order.1se[l] <- min(grid[cvm <= cvm[best] + cvsd[best]])
        order.selected[l] <- if (rule == "order.1se") order.1se[l] else order.min[l]
        cv.curves[[l]] <- data.frame(order = grid, cvm = unname(cvm), cvsd = unname(cvsd),
                                     selected = grid == order.selected[l])
        if (retain.losses) {
            fold.loss[[l]] <- losses
            if (!frob) trial.loss[[l]] <- per.trial
        }
        if (keep.cv) {
            cv.fits[[l]] <- list(order = grid, cvm = unname(cvm), cvsd = unname(cvsd),
                                 order.min = order.min[l], order.1se = order.1se[l],
                                 order.selected = order.selected[l], criterion = criterion,
                                 split_type = split.type[l], splits = heldout, fold.loss = losses)
            if (!frob) cv.fits[[l]]$trial.loss <- per.trial
        }
        if (verbose) message("Session ", l, ": selected temporal AR order ", order.selected[l])
    }

    counts <- lengths(splits)
    n.used <- if (all(counts == counts[1L])) counts[1L] else counts
    row.foldid <- if (all(split.type == "folds"))
        unlist(lapply(trial.foldid, rep, each = q), use.names = FALSE) else NULL
    cv <- list(order.selected = order.selected, cv.curves = cv.curves, splits = splits,
               split_type = split.type, criterion = criterion, nfolds = n.used,
               trial.foldid = trial.foldid)
    if (retain.losses) {
        cv$fold.loss <- fold.loss
        if (criterion == "prediction") cv$trial.loss <- trial.loss
    }
    grids <- lapply(cv.curves, function(curve) curve$order)
    cv$orders <- if (all(vapply(grids, identical, logical(1), grids[[1L]])))
        grids[[1L]] else grids

    result <- list(order.selected = order.selected, order.min = order.min,
                   order.1se = order.1se, cv.curves = cv.curves,
                   trial.foldid = trial.foldid, foldid = row.foldid,
                   nfolds = n.used, rule = rule, orders = orders)
    if (keep.cv) result$cv.fits <- cv.fits
    if (refit) {
        estimator <- get0("est.temporal", mode = "function", inherits = TRUE)
        if (is.null(estimator)) estimator <- getExportedValue("mmge", "est.temporal")
        fit <- estimator(data, order.T = order.selected, verbose = verbose)
        result <- c(fit, result)
        attr(result, "order.T") <- order.selected
        attr(result, "cv") <- cv
    } else {
        result <- c(result, cv[setdiff(names(cv), names(result))])
    }
    result
}