# DAGgr
rm(list = ls())
library(reticulate)
library(clrdag)
library(TLPDAG)
library(pcalg)
library(bnlearn)
library(dagbag)
library(knitr)
library(foreach)
library(igraph)

np <- import("numpy", convert = FALSE)
pd <- import("pandas", convert = FALSE)
notears.linear <- import("notears.linear")
dagma.linear <- import("dagma.linear")
notime.NOTIME <- import("notime.NOTIME")


# ============================================================
# Internal helper functions
# ============================================================

# Candidate DAG/model names
.DAGgr_method_names <- c(
  "GES",
  "PC-algorithm",
  "hill climbing",
  "max-min hill climbing",
  "constrained-MLE",
  "clrdag",
  "notears.linear",
  "dagma.linear",
  "notime"
)


# Extract a coefficient matrix from a bnlearn fitted model.
#
# direction = "row": A[i, parent] = coefficient for node i. 
# direction = "column": A[parent, i] = coefficient for node i.
.DAGgr_get_A <- function(fit, p, Vnames, direction = c("row", "column")) {
  direction <- match.arg(direction)
  A <- matrix(0, nrow = p, ncol = p, dimnames = list(Vnames, Vnames))
  
  for (i in seq_len(p)) {
    b <- coefficients(fit[[i]])
    if (length(b) <= 1) {
      next
    }
    
    parents <- names(b)[-1]
    parents <- intersect(parents, Vnames)
    
    if (direction == "row") {
      A[i, match(parents, Vnames)] <- b[match(parents, names(b))]
    } else {
      A[match(parents, Vnames), i] <- b[match(parents, names(b))]
    }
  } 
  A
}


# Convert a partially directed graph to a DAG and refit the
# corresponding Gaussian linear model.
.DAGgr_fit_graph <- function(adj, X, p, Vnames, direction = c("row", "column")) {
  
  direction <- match.arg(direction) 
  rownames(adj) <- colnames(adj) <- Vnames 
  graph <- as(adj, "graphNEL")
  graph_dag <- pcalg::pdag2dag(graph)$graph
  bn <- as.bn(graph_dag) 
  fit <- bn.fit(bn, as.data.frame(X)) 
  .DAGgr_get_A(fit = fit, p = p, Vnames = Vnames, direction = direction
  )
}


# Calculate the training variance estimate and test loss.
.DAGgr_loss <- function(A, X_train, X_test) { 
  p <- ncol(X_train)
  n_train <- nrow(X_train)
  
  E_train <- X_train %*% (diag(p) - t(A))
  E_test  <- X_test  %*% (diag(p) - t(A))
  
  sigma2 <- sum(E_train^2) / (p * n_train - sum(A != 0)) 
  loss <- sum(E_test^2) / 2
  
  list(sigma2 = sigma2, loss = loss)
}


# Fit all nine candidate DAG models.
#
# This function is shared by DAGgr_weight() and DAGgr_vanilla()
# to avoid duplicating the model-fitting code.
.DAGgr_fit_all <- function(X) {
  
  n <- nrow(X)
  p <- ncol(X)
  Vnames <- paste0("V", seq_len(p))
  
  A_list <- vector("list", 9)
  names(A_list) <- c(
    "A_ges",
    "A_pc",
    "A_hc",
    "A_mmhc",
    "A_CMLE",
    "A_clr",
    "A_notears",
    "A_dagma",
    "A_notime"
  )
  
  
  # ----------------------------------------------------------
  # 1. GES
  # ----------------------------------------------------------
  ges.score <- new("GaussL0penIntScore", X)
  ges.fit <- ges(ges.score) 
  adj <- as(ges.fit$essgraph, "matrix") 
  A_list$A_ges <- .DAGgr_fit_graph(adj = adj, X = X, p = p, 
                                   Vnames = Vnames, direction = "row")
  
  
  # ----------------------------------------------------------
  # 2. PC algorithm
  # ----------------------------------------------------------
  suffStat <- list(C = cor(X), n = n)
  pc.fit <- pc(suffStat, indepTest = gaussCItest, p = p, alpha = 0.05)
  adj <- wgtMatrix(attr(pc.fit, "graph")) 
  A_list$A_pc <- .DAGgr_fit_graph(adj = adj, X = X, p = p,
                                  Vnames = Vnames,direction = "column")
  
  
  # ----------------------------------------------------------
  # 3. Hill climbing
  # ----------------------------------------------------------
  hc.fit <- bn.fit(hc(as.data.frame(X)), as.data.frame(X)) 
  A_list$A_hc <- .DAGgr_get_A(fit = hc.fit, p = p, Vnames = Vnames, 
                              direction = "row")
  
  
  # ----------------------------------------------------------
  # 4. Max-min hill climbing
  # ----------------------------------------------------------
  mmhc.fit <- bn.fit(mmhc(as.data.frame(X)), as.data.frame(X)) 
  A_list$A_mmhc <- .DAGgr_get_A(fit = mmhc.fit, p = p, Vnames = Vnames,
                                direction = "row")
  
  
  # ----------------------------------------------------------
  # 5. Constrained MLE
  # ----------------------------------------------------------
  res_clme <- uncon_dag(X, 3, 0.1) 
  A_list$A_CMLE <- res_clme$A * res_clme$A_NZ
  
  
  # ----------------------------------------------------------
  # 6. clrdag
  # ----------------------------------------------------------
  clrmod <- MLEdag(X = X, tau = 0.3, mu = 1, rho = 1.2, trace_obj = FALSE)
  A_list$A_clr <- clrmod$A
  
  
  # ----------------------------------------------------------
  # 7. NOTEARS
  # ----------------------------------------------------------
  A_list$A_notears <- t(notears.linear$notears_linear(X, lambda1 = 0.1, loss_type = "l2"))
  
  
  # ----------------------------------------------------------
  # 8. DAGMA
  # ----------------------------------------------------------
  model <- dagma.linear$DagmaLinear(loss_type = "l2") 
  A_list$A_dagma <- t(model$fit(np$array(X)))
  
  
  # ----------------------------------------------------------
  # 9. NOTIME + refitting
  # ----------------------------------------------------------
  A_notime <- t(notime.NOTIME$notime(X, 0)) 
  adj <- A_notime != 0
  A_notime_re <- .DAGgr_fit_graph(adj = adj, X = X, p = p, Vnames = Vnames,
                                  direction = "column") 
  A_list$A_notime <- sign(A_notime_re) * A_notime
  
  A_list
}


# ============================================================
# ARM-Tweedie weights
# ============================================================

DAGgr_weight <- function(X, K = 9, rept = 10, lambda = 1) { 
  n <- nrow(X)
  p <- ncol(X)
  n0 <- floor(0.8 * n) 
  method_names <- .DAGgr_method_names 
  w <- matrix(0, nrow = rept, ncol = K, dimnames = list(NULL, method_names)) 
  sigma2 <- matrix(0, nrow = rept, ncol = K)
  
  for (j in seq_len(rept)) { 
    index_train <- sample.int(n, n0) 
    X_train <- X[index_train, , drop = FALSE]
    X_test  <- X[-index_train, , drop = FALSE] 
    A_list <- .DAGgr_fit_all(X_train) 
    loss <- sigma <- numeric(K)
    
    for (k in seq_len(K)) { 
      tmp <- .DAGgr_loss(A = A_list[[k]], X_train = X_train, X_test = X_test)
      
      sigma[k] <- tmp$sigma2
      loss[k] <- tmp$loss
    } 
    sigma2[j, ] <- sigma
    
    # ARM-Tweedie weights
    w[j, ] <- exp(lambda * (-loss - max(-loss)) / min(sigma)) 
    w[j, ] <- w[j, ] / sum(w[j, ])
  } 
  colMeans(w)
}


# ============================================================
# DAGgr: vanilla model averaging
# ============================================================

DAGgr_vanilla <- function(X, K = 9, rept = 10, lambda = 1) { 
  weight_arm <- DAGgr_weight(X = X, K = K, rept = rept, lambda = lambda)
  
  A_list <- .DAGgr_fit_all(X)
  A_avg <- Reduce(`+`, Map(`*`, A_list, weight_arm))
  A_list$A_avg <- A_avg
  
  list(est = A_list, weight_arm = weight_arm)
}


# ============================================================
# DAGgr: pruning
# ============================================================

DAGgr_prune <- function(res, type = c("stepwise", "cutoff"), tol = 1e-5, cutoff = NULL){ 
  type <- match.arg(type) 
  A_avg <- res$est$A_avg
  
  # Initial graph from the averaged adjacency matrix
  ind <- abs(A_avg) > tol 
  g_avg <- graph_from_adjacency_matrix(ind, mode = "directed") 
  A_prune <- ind * A_avg
  
  # Weighted edge frequency among candidate models
  K <- length(res$weight_arm)
  edge.weight <- Reduce(`+`, lapply(seq_len(K), function(i) {(abs(res$est[[i]]) > tol) * res$weight_arm[i]})) 
  edge.weight <- edge.weight * ind
  
  
  # ----------------------------------------------------------
  # Apply cutoff if requested
  # ----------------------------------------------------------
  if (type == "cutoff") { 
    if (is.null(cutoff)) {
      cutoff <- max(res$weight_arm) + tol
    } 
    edge <- which(edge.weight < cutoff, arr.ind = TRUE)
    
    if (nrow(edge) > 0) {
      ind[edge] <- FALSE
      edge.weight[edge] <- 0
    }
    
    g_avg <- graph_from_adjacency_matrix(ind, mode = "directed")
  }
  
  
  # ----------------------------------------------------------
  # Remove low-weight edges until the graph is a DAG
  # ----------------------------------------------------------
  while (!is_dag(g_avg)) { 
    positive_weights <- edge.weight[edge.weight > 0] 
    if (length(positive_weights) == 0) {
      break
    }
    
    min_weight <- min(positive_weights) 
    ind_min <- which(edge.weight == min_weight, arr.ind = TRUE)
    
    # If several edges have the same weight, remove the edge
    # with the smallest absolute averaged coefficient first.
    if (nrow(ind_min) > 1) { 
      edge_order <- order(abs(A_prune[cbind(ind_min[, 1], ind_min[, 2])]))
      ind_min <- ind_min[edge_order, , drop = FALSE]
    }
    
    for (j in seq_len(nrow(ind_min))) { 
      i1 <- ind_min[j, 1]
      i2 <- ind_min[j, 2]
      
      ind[i1, i2] <- FALSE
      edge.weight[i1, i2] <- 0 
      g_avg <- graph_from_adjacency_matrix(ind, mode = "directed")
      
      if (is_dag(g_avg)) {
        break
      }
    }
  } 
  ind * A_avg
}


# ============================================================
# Simulation
# ============================================================

Simulation <- function(para, A = NULL, seed = 2026) { 
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  M <- para$M
  p <- para$p
  n <- para$n
  K <- para$K
  rept <- para$rept
  adjacency <- para$adjacency
  signal <- para$signal
  cutoffs <- c(A_pruned1 = 0.5, A_pruned2 = 0.8, A_pruned3 = 1 - 1 / p)
  
  # ----------------------------------------------------------
  # Generate the true DAG
  # ----------------------------------------------------------
  if (is.null(A)) { 
    if (adjacency == "random") { 
      sparsity <- 2 / p 
      if (signal == "weak") {
        magnitude <- runif(p * p, 0.1, 0.5)
      } else {
        magnitude <- runif(p * p, 0.5, 1.5)
      } 
      A <- matrix(rbinom(p * p, 1, sparsity) * sample(c(-1, 1), p * p, replace = TRUE) * magnitude, p, p ) 
      A[upper.tri(A, diag = TRUE)] <- 0  
    } else if (adjacency == "hub") { 
      A <- matrix(0, p, p) 
      if (signal == "weak") {
        A[1, ] <- sample(c(-1, 1), p, replace = TRUE) * runif(p, 0.1, 0.5)
      } else {
        A[1, ] <- sample(c(-1, 1), p, replace = TRUE) * runif(p, 0.5, 1.5)
      } 
      A[1, 1] <- 0  
    } else { 
      # Chain structure
      sparsity <- 1 - 2 / p 
      A <- matrix(0, p, p) 
      if (signal == "weak") {
        magnitude <- runif(p - 1, 0.1, 0.5)
      } else {
        magnitude <- runif(p - 1, 0.5, 1.5)
      }
      
      A[cbind(2:p, 1:(p - 1))] <- rbinom(p - 1, 1, sparsity) * sample(c(-1, 1), p - 1, replace = TRUE) * magnitude
    }
  }
  
  
  # ----------------------------------------------------------
  # Initialize results
  # ----------------------------------------------------------
  results <- list(weight_arm = matrix(NA,nrow = M, ncol = K), A_dagbag = vector("list", M))
  
  # ----------------------------------------------------------
  # Monte Carlo simulation
  # ----------------------------------------------------------
  for (i in seq_len(M)) { 
    X <- matrix(rnorm(n * p), n, p) %*% t(solve(diag(p) - A))
    
    res <- DAGgr_vanilla(X = X, K = K, rept = rept)
    
    # ARM-Tweedie weights
    results$weight_arm[i, ] <- res$weight_arm
    
    # DAGbag
    results$A_dagbag[[i]] <- score_shd(array(abs(unlist(res$est[seq_len(K)])) > 0,
                                             dim = c(p, p, K)), alpha = 1)$adj.matrix
    
    # Pruned DAGgr
    for (nm in names(cutoffs)) {
      res$est[[nm]] <- DAGgr_prune(res, type = "cutoff", cutoff = cutoffs[nm])
    }
    
    # Store all estimates in res$est automatically
    for (nm in names(res$est)) {
      results[[nm]][[i]] <- res$est[[nm]]
    }
    
    if (i %% 5 == 0) {
      print(i)
    }
  }
  
  
  # ----------------------------------------------------------
  # Return
  # ----------------------------------------------------------
  results$A <- A
  results$para <- para
  
  results
}


# ============================================================
# Evaluation
# ============================================================

Evaluation <- function(sim.res, tol = 1e-5) {
  
  M <- sim.res$para$M
  p <- sim.res$para$p
  K <- sim.res$para$K
  
  A_graph <- as(abs(sim.res$A), "graphNEL") 
  A_skeleton <- (abs(sim.res$A) > tol) * 1
  
  pos_sum <- sum(A_skeleton)
  neq_sum <- sum(1 - A_skeleton) - p
  
  summary_table <- matrix(NA, nrow = K + 5, ncol = 8)
  res_est <- sim.res[c(K+3:6,2:(K+2))]
  
  for (i in seq_len(K+5)) {  
    res_list <- lapply(res_est[[i]], function(t) {(abs(t) > tol) * t})
    
    # --------------------------------------------------------
    # ARM weights
    # --------------------------------------------------------
    if (i > 5) { 
      summary_table[i, 1] <- paste0(round(mean(sim.res$weight_arm[, i - 5]), 4) * 100, "%")
    }
    
    # --------------------------------------------------------
    # MSE
    # --------------------------------------------------------
    mse <- sapply(res_list, function(t) {sum((t - sim.res$A)^2)}) 
    summary_table[i, 2] <- paste0(format(round(mean(mse), 4), nsmall = 4), " (",
                                  format(round(sd(mse) / sqrt(M), 4), nsmall = 4), ")")
    
    
    # --------------------------------------------------------
    # FPR / FDR / FNR / MCC
    # --------------------------------------------------------
    tp <- sapply(res_list, function(t) {sum((t != 0) * A_skeleton)}) 
    fp <- sapply(res_list, function(t) {sum((t != 0) * (1 - A_skeleton))}) 
    fn <- pos_sum - tp
    tn <- neq_sum - fp
    
    fpr <- fp / neq_sum * 100 
    fdr <- fp / pmax(fp + tp, 1) * 100 
    fnr <- fn / pos_sum * 100
    
    mcc <- (tp * tn - fp * fn) / sqrt(pmax(fp + tp, 1) * pmax(fn + tn, 1) * pos_sum * neq_sum)
     
    summary_table[i, 3] <- paste0(format(round(mean(fpr), 2), nsmall = 2), "% (",
                                  format(round(sd(fpr) / sqrt(M), 2), nsmall = 2), "%)") 
    summary_table[i, 4] <- paste0(format(round(mean(fdr), 2), nsmall = 2), "% (",
                                  format(round(sd(fdr) / sqrt(M), 2), nsmall = 2), "%)") 
    summary_table[i, 5] <- paste0(format(round(mean(fnr), 2), nsmall = 2), "% (",
                                  format(round(sd(fnr) / sqrt(M), 2), nsmall = 2), "%)") 
    summary_table[i, 6] <- paste0(format(round(mean(mcc), 2), nsmall = 2), " (",
                                  format(round(sd(mcc) / sqrt(M), 2), nsmall = 2), ")")
    
    
    # --------------------------------------------------------
    # KL divergence
    # --------------------------------------------------------
    omega_hat <- lapply(res_list, function(t) {crossprod(diag(p) - t)}) 
    kl <- sapply(omega_hat, function(t) {sum(diag(t)) - log(det(t)) - p})
    
    summary_table[i, 7] <- paste0(format(round(mean(kl), 2), nsmall = 2), " (",
                                  format(round(sd(kl) / sqrt(M), 2), nsmall = 2), ")")
    
    
    # --------------------------------------------------------
    # SHD
    # --------------------------------------------------------
    shd_est <- sapply(res_list, function(t) {pcalg::shd(as(abs(t), "graphNEL"), A_graph)})
    
    summary_table[i, 8] <- paste0(format(round(mean(shd_est), 1), nsmall = 1), " (",
                                  format(round(sd(shd_est) / sqrt(M), 1), nsmall = 1), ")")
  }
  
  
  rownames(summary_table) <- c(
    "Average model",
    "Pruned model (0.5)",
    "Pruned model (0.8)",
    "Pruned model (1-1/p)",
    "DAGbag",
    .DAGgr_method_names
  )
  
  colnames(summary_table) <- c(
    "Average error",
    "Avg.weights",
    "FPR",
    "FDR",
    "FNR",
    "MCC",
    "KL",
    "SHD"
  )
  
  list(summary_table = summary_table,
       summary_table_latex = kable(summary_table, "latex"))
}


# ============================================================
# Example
# ============================================================

 para <- list(M = 200, p = 25, n = 100, K = 9, rept = 5, adjacency = "random", signal = "strong")
# para <- list(M = 200, p = 25, n = 100, K = 9, rept = 5, adjacency = "hub", signal = "weak")
#para <- list(M = 200, p = 100, n = 250, K = 9, rept = 5, adjacency = "chain", signal = "strong")

sim.res <- Simulation(para, seed = NULL)
eval_res <- Evaluation(sim.res)
eval_res$summary_table_latex
