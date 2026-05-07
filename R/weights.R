# Phylogenetic weights

#' Phylogenetically-weighted averages
#'
#' Calculates phylogenetic weights according to the ACL method (see \link{ACL})
#' and BranchManager method (see \link{BM}), for one or more reference trees,
#' and applies the resulting sets of weights to one or more numerical variables
#' which characterize the languages in the trees, resulting in
#' phylogenetically-sensitive (i.e., phylogenetically-weighted) averages. If the
#' data is in the form of binary \{0,1\} values, this is equivalent to a
#' phylogenetically-sensitive proportion.
#'
#' The function returns a list, containing: \code{phy}, the input tree(s);
#' \code{data}, the input dataframe; and dataframes \code{ACL_weights},
#' \code{BM_weights}, \code{ACL_averages}, \code{BM_averages}. Dataframe
#' \code{ACL_weights} contains one column for each tree in \code{phy}. In those
#' columns are the phylogenetic weights obtained using the ACL method.
#' Additionally, \code{ACL_weights} contains all non-numeric columns of the
#' input \code{data} dataframe. Dataframe \code{BM_weights} is similar but with
#' phylogenetic weights obtained using the BM method. Dataframe
#' \code{ACL_averages} has one row per tree and one column for each numerical
#' column in \code{data}, and contains phylogenetically-sensitive averages
#' obtained using the ACL method. Dataframe \code{BM_averages} is similar but
#' with phylogenetically-sensitive averages obtained using the BM method.
#'
#' @param phy A phylo or multiPhylo object, containing one or more trees,
#'   representing one or more hypotheses on the phylogenetic relatedness of a
#'   set of languages.
#' @param data A dataframe, containing data on the languages. Must contain a
#'   column \code{tip}, whose contents match the tip labels in \code{phy}, and
#'   at least one column of numerical data.
#' @param na.rm A logical. Whether to ignore languages with NA values in the
#'   data. If TRUE then for each column of data, tips with NA values are
#'   ignored and the weights of the remaining tips are re-scaled to sum to 1.
#' @return A list, containing phy, data, and dataframes: ACL_weights,
#'   BM_weights, ACL_averages, BM_averages
#' @examples
#'
#' library(ape)
#'
#' # A dataframe of language data, with columns: tip, is_SOV, n_consonants
#' dat <- data.frame(
#'   tip = c("A", "B", "C", "D"),
#'   is_SOV = c(1, 1, 1, 0),
#'   n_consonants = c(18, 20, 22, 40))
#' # Three trees, representing three genealogical hypotheses, that relate
#' # the same languages A,B,C,D:
#' trees <- c(
#'   read.tree(text = "(((A:1,B:1,C:1):1,D:2):0.3);"),
#'   read.tree(text = "(((A:0.2,B:0.2,C:0.2):1.8,D:2):0.3);"),
#'   read.tree(text = "(((A:1.8,B:1.8,C:1.8):0.2,D:2):0.3);"))
#' p_ave <- phylo_average(phy = trees, data = dat)
#' # Phylogenetic weights, calculated from the trees:
#' p_ave$ACL_weights
#' p_ave$BM_weights
#' # Phylogenetically-weighted averages, or, for binary data, phylogenetically-
#' # weighted proportions
#' p_ave$ACL_averages
#' p_ave$BM_averages
phylo_average = function(phy, data, na.rm = FALSE) {

  # Check phy class
  if (class(phy) != "phylo" & 
      class(phy) != "multiPhylo") {
    cp <- class(phy)
    stop(str_c("`phy` must be of class phylo or multiPhylo.\n",
               "You supplied an object of class ", cp, "."))
  }
  
  # Check data
  if (!is.data.frame(data)) {
    cd <- class(data)
    stop(str_c("`data` must be a dataframe.\n",
               "You supplied an object of class ", cd, "."))
  }
  col_name <- colnames(data)
  # Check the tip column
  if (!("tip" %in% col_name)) {
    stop("Can't find column `tip` in `data`.")
  } else {
    if (is.factor(data$tip)) {
      data$tip <- as.character(data$tip)
    } else {
      cl <- class(data$tip) 
      if (!is.character(data$tip)) {
        stop(str_c("Column `tip` in `data` must contain character ",
                   "strings.\n You supplied a column of class ", cl, "."))
      }
    }
    is_dupl <- duplicated(data$tip) 
    if (any(is_dupl)) {
      stop(
        str_c("`Column `tip` in `data` must not contain duplicates.\n",
              "You supplied duplicates of: ",
              str_c(head(unique(data$tip[is_dupl]), 4), collapse = ", "),
              ifelse(sum(is_dupl) > 4, "..", ""), ".")
      )
    }
  }
  # Check the other columns
  is_num_col <- 
    sapply(1:ncol(data), 
           function(i) is.numeric(as.data.frame(data)[,i]))
  if (sum(is_num_col) == 0) {
    stop(str_c("`data` must contain at least one numeric column.\n",
               "You supplied a data frame with no numeric columns."))
  }
  is_extra_col <- !is_num_col & (col_name != "tip")
  if (any(is_extra_col)) {
    warning(
      str_c("`data` contains non-numeric columns other than",
            " `tip`, which have been ignored: ",
            str_c(head(col_name[is_extra_col], 4), collapse = ", "),
            ifelse(sum(is_extra_col) > 4, "..", ""), ".")
    )
  }
  data_numeric <- data %>% select(which(is_num_col))
  data_nonnumeric <- data %>% select(which(!is_num_col))
  
  # Convert phy to multiPhlyo
  is_phylo <- class(phy) == "phylo"
  phy_original <- phy
  if (is_phylo) { phy <- c(phy) }
  n_tree <- length(phy)
  
  
  # Check phy's contents and their match with data
  for (i in 1:n_tree) {
    phy_str <- ifelse(is_phylo, "`phy`", str_c("`phy[[", i, "]]`"))
    Each_phy <- ifelse(is_phylo, "`phy`", "Each tree in `phy`")
    each_phy <- ifelse(is_phylo, "`phy`", "each tree in `phy`")
    
    # Check presence of branch lengths
    if (!("edge.length" %in% names(phy[[i]]))) {
      stop(str_c(Each_phy, " must have branch lengths.\n",
                 phy_str, " lacks branch lengths."))
    } else if(any(is.na(phy[[i]]$edge.length))) {
      stop(str_c(Each_phy, " must have lengths for all branches.\n", 
                 phy_str, " has at least one undefined branch length."))       
    }
    # Check tip labels and their matches
    is_dupl <- duplicated(phy$tip.label) 
    dupl <- unique(phy$tip.label[is_dupl])
    if (any(is_dupl)) {
      stop(
        str_c("In ", each_phy, ", all tips must have distinct labels.\n",
              "In ", phy_str, " you supplied duplicates of: ",
              str_c(head(dupl, 4), collapse = ", "),
              ifelse(length(dupl) > 4, "..", ""), ".")
      )
    }
    extra <- setdiff(phy$tip.label, data$tip)
    if (length(extra) > 0) {
      stop(
        str_c("In ", each_phy, ", all tips must be represented in ",
              "the `tip` column of `data`.\n",
              "There is no match in `data` for: ",
              str_c(head(extra, 4), collapse = ", "),
              ifelse(length(extra) > 4, "...", ""), " in ", phy_str, ".")
      )
    }
    missing <- setdiff(phy$tip.label, data$tip)
    if (length(missing) > 0) {
      stop(
        str_c(Each_phy, " must have a tip for every value in ",
              "the `tip` column of `data`.\n",
              "In ", phy_str, "there is no tip that matches: ",
              str_c(head(missing, 4), collapse = ", "),
              ifelse(length(missing) > 4, "..", ""), ".")
      )
    }
  }
  
  # Get weights
  ACL_weights <- BM_weights <- data %>% select(tip)
  for (i in 1:length(phy)) {
    ACL_i <- data.frame(x = ACL(phy[[i]]), tip = phy[[i]]$tip.label)
    BM_i  <- data.frame(x = BM(phy[[i]]),  tip = phy[[i]]$tip.label)
    colnames(ACL_i)[1] <- colnames(BM_i)[1] <-  str_c("tree", i)
    ACL_weights <- left_join(ACL_weights, ACL_i, by = "tip")
    BM_weights  <- left_join(BM_weights,  BM_i,  by = "tip")
  }
  
  # Calculate averages 
  data_mat <- t(as.matrix(data_numeric))
  ACL_mat <- as.matrix(ACL_weights %>% select(-tip))
  BM_mat  <- as.matrix(BM_weights  %>% select(-tip))
  # Use matrix multiplication
  ACL_ave_mat <- t(data_mat %*% ACL_mat)
  BM_ave_mat  <- t(data_mat %*% BM_mat)
  has_na <- apply(data_mat, 1, function(i) any(is.na(i)))
  if (na.rm & any(has_na)) {
    # Use loops for data columns with NAs
    for (d in which(has_na)) {
      dat_d <- data_mat[d, ]
      is_good <- !is.na(dat_d)
      if (any(is_good)) {
        dat_good <- dat_d[is_good]
        for (p in 1:n_tree) {
          wt_ACL_good <- ACL_mat[, p][is_good]
          wt_BM_good <- BM_mat[, p][is_good]
          ACL_ave_mat[p, d] <- sum(dat_good * wt_ACL_good) / sum(wt_ACL_good)
          BM_ave_mat[p, d] <- sum(dat_good * wt_BM_good) / sum(wt_BM_good)
        }
      }
    }
  }
  
  # Prepare results as dataframes
  ACL_averages <- 
    as.data.frame(ACL_ave_mat) %>%
    mutate(tree = str_c("tree", 1:n_tree)) %>%
    select(tree, everything())
  BM_averages <- 
    as.data.frame(BM_ave_mat) %>%
    mutate(tree = str_c("tree", 1:n_tree)) %>%
    select(tree, everything())
  colnames(ACL_averages) <- colnames(BM_averages) <-
    c("tree", colnames(data_numeric))
  rownames(ACL_averages) <- rownames(BM_averages) <- 
    rownames(ACL_weights) <- rownames(BM_weights) <- NULL
  ACL_weights <- left_join(data_nonnumeric, ACL_weights, by = "tip") 
  BM_weights  <- left_join(data_nonnumeric, BM_weights,  by = "tip")
  
  # Return results
  list(
    phy  = phy_original,
    data = data,
    ACL_weights  = ACL_weights,
    BM_weights   = BM_weights,
    ACL_averages = ACL_averages,
    BM_averages  = BM_averages
  )
}


#' ACL weights
#'
#' Calculates phylogenetic weights (a.k.a. phylogenetic means) according to the
#' classic method of Altschul, Carroll & Lipman (1987).
#'
#' @param phy A phylo object.
#' @return A vector of weights.
#' @examples 
#' 
#' library(ape)
#' 
#' # Three trees, representing three genealogical hypotheses, that relate
#' # languages A,B,C,D:
#' tree1 <- read.tree(text = "(((A:1,B:1,C:1):1,D:2):0.3);")
#' plot(tree1)
#' tree2 <- read.tree(text = "(((A:0.2,B:0.2,C:0.2):1.8,D:2):0.3);")
#' plot(tree2)
#' tree3 <- read.tree(text = "(((A:1.8,B:1.8,C:1.8):0.2,D:2):0.3);")
#' plot(tree2)
#' # The ACL weights of each language in each tree:
#' ACL(tree1)
#' ACL(tree2)
#' ACL(tree3)
ACL = function(phy) {
  
  # Check phy
  if (class(phy) != "phylo") {
    cp <- class(phy)
    stop(str_c("`phy` must be of class phylo.\n",
               "You supplied an object of class ", cp, "."))
  }
  
  S <- vcv.phylo(phy)
  rowSums(solve(S))/sum(solve(S))
}


#' BranchManager weights
#'
#' Calculates phylogenetic weights according the to BranchManager method of
#' Stone & Sidow (2007).
#'
#' Refactored from original R code by Eric A. Stone, published as supplementary
#' material to Stone & Sidow (2007).
#'
#' \strong{Mathematical structure.} The BM weight of tip \eqn{i} is the
#' length-weighted average, over every branch \eqn{b} of the tree, of tip
#' \eqn{i}'s Altschul-Carroll-Lipman (ACL) weight in the tree rerooted at the
#' midpoint of branch \eqn{b}:
#'
#' \deqn{BM[i] \;=\; \frac{1}{L} \sum_{b} \mathrm{length}(b) \cdot ACL_b[i],}
#'
#' where \eqn{L = \sum_b \mathrm{length}(b)} is the total tree length and
#' \eqn{ACL_b[i]} denotes the ACL weight of tip \eqn{i} (see \code{\link{ACL}})
#' in the tree rerooted at the midpoint of branch \eqn{b}.
#'
#' \strong{Fast implementation since v0.5.} The Stone & Sidow original (kept
#' here as \code{\link{BM_original}}) reroots the tree and inverts a fresh
#' \eqn{n \times n} variance-covariance matrix \eqn{S} for every branch, costing
#' O(n^4) overall on an \eqn{n}-tip tree. The same weights can be obtained at
#' O(n^3) by exploiting two facts about how \eqn{S} depends on the rooting:
#'
#' \enumerate{
#'   \item For any rooting \eqn{r}, the variance-covariance matrix has the
#'     closed form
#'     \deqn{S(r)_{ij} \;=\; \tfrac{1}{2}\bigl(v_r[i] + v_r[j] - D_{ij}\bigr),}
#'     where \eqn{v_r[i]} is the path distance from \eqn{r} to tip \eqn{i} and
#'     \eqn{D_{ij}} is the (rooting-invariant) path distance between tips 
#'     \eqn{i} and \eqn{j}. Only the \eqn{n}-vector \eqn{v_r} changes when the 
#'     rooting moves.
#'   \item Moving the rooting from a reference \eqn{r_0} to a new \eqn{r} is
#'     therefore a \emph{rank-2} perturbation of \eqn{S}:
#'     \deqn{S(r) \;=\; S(r_0) \;+\; \tfrac{1}{2}\bigl(\Delta v\,\mathbf{1}^{T}
#'                                          + \mathbf{1}\,\Delta v^{T}\bigr),
#'           \quad \Delta v := v_r - v_{r_0}.}
#'     \eqn{S(r)^{-1}\mathbf{1}} is obtained by the Woodbury identity, yielding
#'    the ACL weights at rooting \eqn{r}, in O(n^2) per branch given
#'     \eqn{S(r_0)^{-1}} and \eqn{z_0 := S(r_0)^{-1}\mathbf{1}}, both computed
#'     once at O(n^3).
#' }
#'
#' Concretely, this function chooses \eqn{r_0} to be the original root of
#' \code{phy}, computes the all-pairs node distance matrix and \eqn{S(r_0)} just
#' once and then performs one rank-2 Woodbury update per branch.
#'
#' @param phy A phylo object. Must have a positive path distance between every
#'   pair of distinct tips and a positive distance from the root to every tip.
#' @return A named numeric vector of weights, one per tip, in the order of
#'   \code{phy$tip.label}, summing to 1.
#' @examples
#'
#' library(ape)
#'
#' # Three trees, representing three genealogical hypotheses, that relate
#' # languages A,B,C,D:
#' tree1 <- read.tree(text = "(((A:1,B:1,C:1):1,D:2):0.3);")
#' plot(tree1)
#' tree2 <- read.tree(text = "(((A:0.2,B:0.2,C:0.2):1.8,D:2):0.3);")
#' plot(tree2)
#' tree3 <- read.tree(text = "(((A:1.8,B:1.8,C:1.8):0.2,D:2):0.3);")
#' plot(tree2)
#' # The BM weights of each language in each tree:
#' BM(tree1)
#' BM(tree2)
#' BM(tree3)
BM <- function(phy) {

  # Class check first, so users get a clear message before any heavy work.
  if (class(phy) != "phylo") {
    cp <- class(phy)
    stop(str_c("`phy` must be of class phylo.\n",
               "You supplied an object of class ", cp, "."))
  }

  # Resolve any polytomies into a binary tree by inserting zero-length
  # internal branches. These contribute nothing to the BM sum (their L_b is 0,
  # so they are skipped in the loop below), but multi2di gives us the
  # canonical branch listing the rest of the algorithm assumes.
  phy <- multi2di(phy)

  # Behavioural parity with BM_original: clear interior node labels. (Old
  # versions of ape carried these into downstream operations in surprising
  # ways; harmless to clear them here.)
  phy$node.label <- rep("", length(phy$node.label))

  ntip  <- length(phy$tip.label)
  nedge <- nrow(phy$edge)

  # All-pairs path distances among nodes (tips numbered 1:ntip, internal
  # nodes (ntip+1):n_total). This is the only n^2 object we need: every
  # per-branch quantity below is read off two of its rows. Computed once.
  N <- ape::dist.nodes(phy)
  D_tips <- N[1:ntip, 1:ntip]

  # The original (rooted) root of phy is the unique node that appears as a
  # parent in phy$edge but never as a child.
  root_node <- setdiff(phy$edge[, 1], phy$edge[, 2])
  if (length(root_node) != 1) {
    stop("`phy` must have exactly one root.")
  }

  # v0[i] = path distance from the original root to tip i.
  v0 <- N[root_node, 1:ntip]

  # Reject pathological trees up front. The reference S(r_0) is singular
  # whenever two tips coincide (an off-diagonal zero in D_tips) or a tip
  # sits at the root (a zero in v0). Trapping this here gives a clear error
  # rather than an opaque chol() failure later.
  coincident <- which(D_tips == 0 & upper.tri(D_tips), arr.ind = TRUE)
  if (nrow(coincident) > 0) {
    coincident_pair <- phy$tip.label[coincident[1, ]]
    stop(str_c("`phy` has coincident tips: '",
               coincident_pair[1], "' and '", coincident_pair[2], "'.\n",
               "BM requires every pair of distinct tips to be separated ",
               "by a distance greater than zero."))
  }
  if (any(v0 == 0)) {
    tip_on_root <- phy$tip.label[which(v0 == 0)[1]]
    stop(str_c("`phy` has a tip at zero distance from the root: '",
               tip_on_root, "'.\n",
               "BM requires each tip to be greater than zero distance ",
               "below the root."))
  }

  # Reference variance-covariance matrix S(r_0) for r_0 = original root,
  # built from the closed form S_ij = (v0[i] + v0[j] - D_tips[i,j]) / 2.
  M0 <- (outer(v0, v0, "+") - D_tips) / 2

  # M0 is symmetric positive definite (it is the Brownian-motion covariance of
  # the rooted tree), so we can use Cholesky factorisation which is faster than
  # `solve(M0)` We retain the explicit inverse because each loop iteration
  # multiplies it against a fresh n-by-2 matrix, and a stored inverse keeps that
  # step a single BLAS call.
  M0_inv <- chol2inv(chol(M0))
  ones <- rep(1, ntip)
  z0 <- as.vector(M0_inv %*% ones)

  # Length-weighted accumulator: at the end, W = sum_b L_b * w_b, divided
  # by total_length, gives the BM weights.
  W <- rep(0, ntip)
  total_length <- 0

  for (b in 1:nedge) {

    L_b <- phy$edge.length[b]
    # Zero-length branches contribute zero to the weighted sum and would also
    # make S(midpoint(b)) coincide with S at one of the endpoints.
    if (L_b == 0) next

    u_node <- phy$edge[b, 1]  # rootward endpoint of branch b
    v_node <- phy$edge[b, 2]  # tipward endpoint of branch b

    # Distance from midpoint(b) to each tip. The pmin picks whichever
    # endpoint of branch b lies on tip i's side of the tree.
    v_b <- L_b / 2 + pmin(N[u_node, 1:ntip], N[v_node, 1:ntip])

    # Per-branch ACL weights, via rank-2 Woodbury update on the reference S.
    w_b <- .ACL_rerooted(delta_v = v_b - v0, M0_inv = M0_inv, z0 = z0)

    W <- W + L_b * w_b
    total_length <- total_length + L_b
  }

  W <- W / total_length
  names(W) <- phy$tip.label
  W
}


#' ACL weights for a rerooted tree, via rank-2 Woodbury update
#'
#' Internal helper used inside the per-branch loop of \code{\link{BM}}. Returns
#' the ACL weights of the tree rerooted at a new point r, given precomputed
#' quantities at a reference rooting r_0.
#'
#' Moving the rooting from r_0 to r is a rank-2 perturbation of the
#' variance-covariance matrix:
#' \deqn{S(r) - S(r_0) \;=\; \tfrac{1}{2}\bigl(\Delta v\,\mathbf{1}^{T}
#'                                          + \mathbf{1}\,\Delta v^{T}\bigr).}
#' Writing the perturbation as \eqn{Z\,J\,Z^T} with \eqn{Z = [\Delta v\;|\;
#' \mathbf{1}]} and \eqn{J = \tfrac{1}{2}\bigl[\begin{smallmatrix}0 & 1\\1 &
#' 0\end{smallmatrix}\bigr]}, Sherman-Morrison-Woodbury gives
#' \deqn{S(r)^{-1}\mathbf{1} \;=\; z_0 \;-\; M_0^{-1}Z\,
#'   \bigl(J^{-1} + Z^{T} M_0^{-1} Z\bigr)^{-1}\,Z^{T} z_0,}
#' where \eqn{M_0 := S(r_0)} and \eqn{z_0 := M_0^{-1}\mathbf{1}}. The cost
#' per call is dominated by the single \eqn{M_0^{-1}Z} multiplication, which
#' is O(n^2); everything else is O(n) or O(1).
#'
#' @param delta_v Numeric vector of length ntip. Change in root-to-tip
#'   distance vector, \eqn{v_r - v_{r_0}}.
#' @param M0_inv Numeric ntip-by-ntip matrix. Inverse of \eqn{S(r_0)}.
#' @param z0 Numeric vector of length ntip. Equal to \code{M0_inv \%*\% 1}.
#' @return A numeric vector of ACL weights for the tree rerooted at r,
#'   summing to 1.
#' @noRd
.ACL_rerooted <- function(delta_v, M0_inv, z0) {

  ones <- rep(1, length(delta_v))

  # Z stacks the two rank-1 components of the perturbation. With
  # J = (1/2) * [[0,1],[1,0]], the product Z %*% J %*% t(Z) reproduces
  # S(r) - S(r_0) exactly, so Woodbury applies directly.
  Z <- cbind(delta_v, ones)
  # J inverse: det(J) = -1/4, so J^{-1} = [[0,2],[2,0]].
  Jinv <- matrix(c(0, 2, 2, 0), nrow = 2)

  # The single O(n^2) operation per call. Everything below this line is
  # O(n) or O(1) work on n-vectors and 2x2 matrices.
  A <- M0_inv %*% Z

  # Solve the 2x2 capacitance equation, then assemble S(r)^{-1} %*% 1.
  K <- Jinv + crossprod(Z, A)
  q <- z0 - as.vector(A %*% solve(K, crossprod(Z, z0)))

  # Normalise: ACL weights are proportional to row sums of S^{-1}, i.e., q.
  q / sum(q)
}


#' BranchManager weights (original implementation)
#'
#' Calculates phylogenetic weights according to the BranchManager method of
#' Stone & Sidow (2007).
#'
#' Adapted from original R code by Eric A. Stone, published as supplementary
#' material to Stone & Sidow (2007). This implementation is preserved 
#' as a reference. It rebuilds the tree at each midpoint rooting via
#' \code{\link{.edgeroot}} and inverts a fresh n-by-n variance-covariance
#' matrix per branch, giving O(n^4) total cost; it becomes impractical above a
#' few hundred tips. For routine use, prefer \code{\link{BM}}, which returns
#' the same weights via a rank-2 Sherman-Morrison-Woodbury update at O(n^3).
#'
#' @param phy A phylo object
#' @return A vector of weights
#' @examples
#'
#' library(ape)
#'
#' # Three trees, representing three genealogical hypotheses, that relate
#' # languages A,B,C,D:
#' tree1 <- read.tree(text = "(((A:1,B:1,C:1):1,D:2):0.3);")
#' plot(tree1)
#' tree2 <- read.tree(text = "(((A:0.2,B:0.2,C:0.2):1.8,D:2):0.3);")
#' plot(tree2)
#' tree3 <- read.tree(text = "(((A:1.8,B:1.8,C:1.8):0.2,D:2):0.3);")
#' plot(tree2)
#' # The BM weights of each language in each tree:
#' BM_original(tree1)
#' BM_original(tree2)
#' BM_original(tree3)
BM_original <- function(phy) {

  # Check phy
  if (class(phy) != "phylo") {
    cp <- class(phy)
    stop(str_c("`phy` must be of class phylo.\n",
               "You supplied an object of class ", cp, "."))
  }

  # Dichotomise the tree
  phy <- multi2di(phy)

  # Remove interior node labels
  phy$node.label <- rep("", length(phy$node.label))

  ###

  numedges <- dim(phy$edge)[1]
  numtaxa <- length(phy$tip.label)
  W <- rep(0,numtaxa)
  totallength <- 0
  for (i in 1:numedges) {
    curedgelen <- phy$edge.length[i]
    # Here, the function .edgeroot() has been re-implemented to repair a
    # dependency on an old version of the ape package.
    W <- W + curedgelen*ACL(.edgeroot(i, phy))
    totallength <- totallength + curedgelen
  }
  W <- W/totallength
  W_order <- match(phy$tip.label, names(W))
  W[W_order]
}


#' Edgeroot
#'
#' The function edgeroot takes a rooted tree (input phy) and reroots that tree
#' at the midpoint of the specified edge
#'
#' @param x An integer, specifying an edge.
#' @param phy A phylo object, the tree to manipulate.
#' @return A phylo object, the manipulated tree.
#' @noRd
.edgeroot = function(x, phy) {
  
  # Add root.edge to phy if it is missing
  if(is.null(phy$root.edge)) {
    phy$root.edge <- setdiff(phy$edge[,1], phy$edge[,2])
  }
  
  # Insert a new node with a child tip "temp_tip", appended from the mid- point
  # of edge x
  tipward_node <- phy$edge[x,2]
  current_edge_length <- phy$edge.length[x]
  newtip_phy <- 
    bind.tip(phy,
             tip.label = "temp_tip",
             edge.length = 1, # Arbitrary, since the edge will soon be removed
             where = tipward_node,
             position = current_edge_length/2)
  newtip <- which(newtip_phy$tip.label == "temp_tip")
  
  # Reroot, to place the new tip as an outlier
  rerooted_phy <-
    phytools::reroot(newtip_phy, newtip)
  
  # Drop that outlier and return the phylogeny
  newtip <- which(rerooted_phy$tip.label == "temp_tip")
  drop.tip(rerooted_phy, newtip)
}