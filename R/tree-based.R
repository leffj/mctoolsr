#mctoolsr

## tree-based functions

#' @title Load in a phylogenetic tree
#' @description A wrapper for \code{\link[ape]{read.tree}} in
#'   \code{\link[ape]{ape}}. Reads in a phylogenetic tree in Newic or New
#'   Hampshire format.
#' @param tree_fp The phylogenetic tree file path.
#' @concept Load external data
#' @examples 
#' \dontrun{
#' load_tree("tree file path")
#' }
load_tree = function(tree_fp) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("'ape' package needed for this function to work. Please install it.",
         call. = FALSE)
  }
  tree = ape::read.tree(file = tree_fp)
  tree$tip.label = gsub("'", "", tree$tip.label)
  tree
}


#' @title Filter tips in phylogenetic tree
#' @description A quick way to keep certain tips in a tree and remove the others
#' @param tree The phylogenetic tree from \code{\link{load_tree}}.
#' @param tip_labels The tip labels to retain.
#' @concept Phylogeny
#' @examples 
#' \dontrun{
#' filter_tree(loaded_tree, taxa_to_keep)
#' }
filter_tree = function(tree, tip_labels) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("'ape' package needed for this function to work. Please install it.",
         call. = FALSE)
  }
  tree_f = ape::drop.tip(tree, tree$tip.label[!tree$tip.label %in% tip_labels])
  tree_f
}

#' @keywords internal
# Root a tree at the midpoint of the longest tip to tip path
.root_midpoint = function(tree) {
  n_tip = length(tree$tip.label)
  # the tip farthest from any point is one end of the longest path
  tip_a = which.max(ape::node.depth.edgelength(tree)[seq_len(n_tip)])
  tree = ape::root(tree, outgroup = tree$tip.label[tip_a], resolve.root = TRUE)
  tip_a = match(tree$tip.label[tip_a], tree$tip.label)
  depths = ape::node.depth.edgelength(tree)
  # distances from tip_a, which is attached directly to the root
  dists = depths + depths[tip_a]
  dists[tip_a] = 0
  tip_b = which.max(dists[seq_len(n_tip)])
  half = dists[tip_b] / 2
  # move from tip_b toward tip_a until the next branch crosses the midpoint
  parent = integer(max(tree$edge))
  parent[tree$edge[, 2]] = tree$edge[, 1]
  root_node = n_tip + 1
  child = tip_b
  while (parent[child] != root_node && dists[parent[child]] > half) {
    child = parent[child]
  }
  if (parent[child] == root_node) {
    # the midpoint is on the branch that tip_a is attached to
    clade = tree$tip.label[tip_a]
    len_clade = half
    len_other = dists[child] - half
  } else {
    clade = if (child <= n_tip) tree$tip.label[child] else
      ape::extract.clade(tree, child)$tip.label
    len_clade = dists[child] - half
    len_other = half - dists[parent[child]]
    tree = ape::root(tree, outgroup = clade, resolve.root = TRUE)
  }
  # set the lengths of the two branches at the new root
  root_edges = which(tree$edge[, 1] == n_tip + 1)
  in_clade = sapply(tree$edge[root_edges, 2], function(node) {
    tips = if (node <= n_tip) tree$tip.label[node] else
      ape::extract.clade(tree, node)$tip.label
    setequal(tips, clade)
  })
  tree$edge.length[root_edges] = ifelse(in_clade, len_clade, len_other)
  tree
}

#' @keywords internal
# Calculate unweighted or normalized weighted UniFrac between all samples. Uses
# the Fast UniFrac approach (Hamady et al. 2010, ISME J 4:17-27): sum the taxa
# below each branch once, then compare samples using all branches together.
.calc_unifrac = function(tax_table, tree, weighted) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("'ape' package needed for this function to work. Please install it.",
         call. = FALSE)
  }
  if (!inherits(tree, 'phylo')) {
    stop('"tree" must be a phylogenetic tree loaded with load_tree().')
  }
  if (is.null(tree$edge.length) || anyNA(tree$edge.length)) {
    stop('The tree must have a length for every branch to calculate UniFrac.')
  }
  if (any(tree$edge.length < 0)) {
    stop('The tree has negative branch lengths, so UniFrac cannot be calculated.')
  }
  if (anyDuplicated(tree$tip.label)) {
    stop('The tree has duplicated tip labels.')
  }
  # match the taxa table and tree
  counts = as.matrix(tax_table)
  in_tree = row.names(counts) %in% tree$tip.label
  if (sum(in_tree) < 2) {
    stop(paste0('Fewer than 2 taxa in the taxa table were found in the tree. ',
                'Check that the taxa IDs match the tip labels of the tree.'))
  }
  if (!all(in_tree)) {
    warning(paste0(
      sum(!in_tree), ' of ', length(in_tree), ' taxa (',
      signif(100 * sum(counts[!in_tree, ]) / sum(counts), 2),
      '% of reads) are not in the tree and were left out of the UniFrac ',
      'calculation.'), call. = FALSE)
    counts = counts[in_tree, , drop = FALSE]
  }
  if (!ape::is.rooted(tree)) {
    message('The tree is unrooted. Rooting it at its midpoint.')
    tree = .root_midpoint(tree)
  }
  if (!all(tree$tip.label %in% row.names(counts))) {
    tree = filter_tree(tree, row.names(counts))
  }
  tree = ape::reorder.phylo(tree, 'postorder')
  props = sweep(counts, 2, colSums(counts), '/')
  props = props[tree$tip.label, , drop = FALSE]
  # sample by node matrix of the summed abundance of all tips below each node.
  # postorder means a node is complete before it is added to its parent
  n_tip = length(tree$tip.label)
  node_abund = matrix(0, ncol(props), n_tip + tree$Nnode)
  node_abund[, seq_len(n_tip)] = t(props)
  for (i in seq_len(nrow(tree$edge))) {
    parent = tree$edge[i, 1]
    node_abund[, parent] = node_abund[, parent] + node_abund[, tree$edge[i, 2]]
  }
  # sample by branch
  branch_abund = node_abund[, tree$edge[, 2], drop = FALSE]
  lengths = tree$edge.length
  if (weighted) {
    # sum over branches of length * |difference in relative abundance|
    result = as.matrix(stats::dist(sweep(branch_abund, 2, lengths, '*'),
                                   method = 'manhattan'))
    # largest possible value: abundance-weighted root to tip distances
    max_dist = as.vector(branch_abund %*% lengths)
    result = result / outer(max_dist, max_dist, '+')
  } else {
    present = (branch_abund > 0) * 1
    shared = tcrossprod(sweep(present, 2, lengths, '*'), present)
    total = diag(shared)
    result = 1 - shared / (outer(total, total, '+') - shared)
  }
  dimnames(result) = list(colnames(counts), colnames(counts))
  as.dist(result)
}
