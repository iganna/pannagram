# The script that was previously called as graph_refinement.Rg

#' Create and visualize a network graph from an igraph object
#'
#' @param g An igraph object representing the graph.
#' @param label Logical value for node labeling (default is TRUE).
#' @param size Size of the nodes (default is 5).
#'
#' @return A ggplot2 object of the visualized network graph.
#'
ggigraph <- function(g, label = F, size = 5){
  edges.linear = get.edgelist(g)
  g.part <- network(edges.linear, matrix.type = "edgelist", ignore.eval = FALSE, directed = TRUE)
  set.seed(20)
  p <- ggnet2(g.part, label = label, edge.color = "black",
              size = size, color = '#468B97',
              arrow.gap = 0.04, arrow.size = 5,
              # mode = "kamadakawai"
  )
  return(p)
}

#' Create a network graph and visualize it using ggnet2
#'
#' @param edges.linear A list of edges in the form of a matrix (n x 2).
#' @param label Logical value indicating whether to label the nodes (default is TRUE).
#' @param size Size of the nodes (default is 5).
#'
#' @return A ggplot2 object representing the visualized network graph.
ggedges <- function(edges.linear, label = F, size = 5){
  g.part <- network(edges.linear, matrix.type = "edgelist", ignore.eval = FALSE, directed = TRUE)
  set.seed(20)
  p <- ggnet2(g.part, label = label, edge.color = "black",
              size = size, color = '#468B97',
              arrow.gap = 0.04, arrow.size = 5,
              # mode = "kamadakawai"
  )
  return(p)
}


#' Give traits to nodes based on traits of sequences
#'
#' This function measures cumulative traits for nodes based sequences withint the node.
#' If traits are not unique - returns "Mix"
#'
#' @param nodes A data frame containing node information.
#' @param seqs.trait A vector containing the traits for sequences. 
#' Names of sequences sould be correct!
#' @param explain.mix An indicator to extend "Mix" annotation
#' @param mode A character string specifying the mode of operation. Options include:
#' \itemize{
#'   \item \strong{"unique"}: Returns unique trait values. If there are multiple unique values, it will either label as "Mix" or provide detailed mixed traits based on \code{explain.mix}.
#'   \item \strong{"mean"}: Returns the mean of trait sequences.
#'   \item \strong{"max"}: Returns the maximum value from trait sequences.
#'   \item \strong{"min"}: Returns the minimum value from trait sequences.
#' }
#' Other modes can be added as needed.
#' @param mix.word Label for nodes with several traits in the "unique" mode (default is "Mix").
#' @param mix.word.explain Prefix added to the list of traits in the "unique" mode when \code{explain.mix} is TRUE (default is "Mix:").
#' 
#' @return A vector containing the trait for each node.
#' 
#' @export
traitsSeqToNode <- function(nodes, seqs.trait, explain.mix = F, 
                            mode = 'maxunique',
                            mix.word = 'Mix',
                            mix.word.explain = 'Mix:'){
  seqs.trait = seqs.trait[nodes$name]
  if (mode == "unique") {
    nodes.trait <- tapply(seqs.trait, nodes$node, function(x) {
      return(paste(unique(x), collapse = ','))
    })
    if(explain.mix){
      nodes.trait[grepl(",", nodes.trait)] <- paste(mix.word.explain, sort(nodes.trait[grepl(",", nodes.trait)]), sep = '')
    } else {
      nodes.trait[grepl(",", nodes.trait)] <- mix.word
    }
  } else if (mode == "maxunique") {
    nodes.trait <- tapply(as.character(seqs.trait), nodes$node, function(x) {
      x = x[!is.na(x)]
      x = unique(x)
      if(length(x) == 0){
        return(NA)
      }
      else if(length(x) == 1){
        return(x)
      } else {
        x = table(x)
        x = names(x)[x == max(x)]
        return(x[1])
      }
    })
    
  } else if (mode == "mean") {
    nodes.trait <- tapply(seqs.trait, nodes$node, function(x) {
      return(mean(x))
    })
  } else if (mode == "max") {
    nodes.trait <- tapply(seqs.trait, nodes$node, function(x) {
      return(max(x))
    })
  } else if (mode == "min") {
    nodes.trait <- tapply(seqs.trait, nodes$node, function(x) {
      return(min(x))
    })
  } else if (mode == "cnt") {
    nodes.trait <- tapply(seqs.trait, nodes$node, function(x) {
      return(sum(x))
    })
  } 
  else {
    stop(paste("Invalid mode selected:", mode))
  }
  
  return(nodes.trait)
}

#' Get connected components of a directed graph
#'
#' This function takes a set of directed edges and calculates the connected
#' components in the corresponding directed graph.
#'
#' @param edges A matrix representing directed edges.
#'
#' @return A list of connected components, where each component is represented
#' as a vector of vertex indices.
#' 
#' @export
getGraphComponents <- function(edges){
  g <- igraph::simplify(igraph::make_graph(t(edges), directed = T))
  g.comp <- igraph::components(g)
  g.comp$cnt = table(g.comp$membership)
  return(g.comp)
}


#' Get Louvain Partition of a Graph
#'
#' This function takes an edge list, creates an undirected igraph object,
#' performs Louvain community detection, and returns a vector indicating the
#' community membership of each node.
#'
#' @param edges A data frame or matrix with two columns representing the edge list.
#' Each row corresponds to an edge between two nodes.
#'
#' @return An integer vector of community memberships, where names correspond to node labels.
#' @examples
#' \dontrun{
#' library(igraph)
#' edges <- data.frame(
#'   from = c("A", "A", "B", "C"),
#'   to   = c("B", "C", "C", "D")
#' )
#' partition <- getGraphCommunities(edges)
#' print(partition)
#' }
#' @export
getGraphCommunities <- function(edges) {
  
  # igraph_g <- igraph::graph_from_edgelist(as.matrix(edges), directed = TRUE)
  # igraph_g <- igraph::as_undirected(igraph_g, mode = "collapse")
  
  igraph_g <- igraph::graph_from_edgelist(as.matrix(edges), directed = FALSE)
  
  louvain_result <- igraph::cluster_louvain(igraph_g) # Perform Louvain community detection
  
  return(igraph::membership(louvain_result))
}


#' Generate Graph Edges from Nestedness Results
#'
#' This function extracts directed edges between query and target names
#' based on a similarity cutoff from nestedness analysis results.
#'
#' @param nestedness A list or data frame containing \code{name.query},
#'   \code{name.target}, \code{coverage.query}, and \code{coverage.target}.
#' @param cov.cutoff Numeric value specifying the similarity cutoff.
#'   Values between 0–1 or 10–100 (interpreted as %) are accepted.
#'
#' @return A two-column matrix of unique edges representing connections
#'   that meet the similarity threshold.
#' @export
getGraphFromNestedness <- function(nestedness,
                                   cov.cutoff=NULL){
  if(is.null(cov.cutoff)){
    cov.cutoff = round(100 * min(rowMax(as.matrix(nestedness[,c('coverage.query', 'coverage.target')]))))
    pokazAttention("Coverage for edges was set to", cov.cutoff, "\n",
                   "If you want to use a larger cov.cutoff, please provide the parameter.")
    # 
    # idx.1.to.2 = nestedness$coverage.query <= nestedness$coverage.target
    # edges = cbind(nestedness$name.query[idx.1.to.2], nestedness$name.target[idx.1.to.2])
    # idx.2.to.1 = nestedness$coverage.query >= nestedness$coverage.target
    # edges = rbind(edges, cbind(nestedness$name.target[idx.2.to.1], nestedness$name.query[idx.2.to.1]))
    # 
    # edges = unique(edges)
    # return(edges) 
  }
  
  cov.cutoff <- normalizeCovCutoff(cov.cutoff)
  
  # idx.1.to.2 = nestedness$coverage.query >= cov.cutoff
  idx.1.to.2 = (nestedness$coverage.query >= cov.cutoff) & 
    (nestedness$length.target / nestedness$length.query >= cov.cutoff)
  edges = cbind(nestedness$name.query[idx.1.to.2], nestedness$name.target[idx.1.to.2])
  # idx.2.to.1 = nestedness$coverage.target >= cov.cutoff
  idx.2.to.1 = (nestedness$coverage.target >= cov.cutoff) & 
    (nestedness$length.query / nestedness$length.target >= cov.cutoff)
  edges = rbind(edges, cbind(nestedness$name.target[idx.2.to.1], nestedness$name.query[idx.2.to.1]))
  
  edges = unique(edges)
  
  return(edges)
}

#' Create a Compact Representation of a Directed Graph
#'
#' This function constructs a compact version of a directed graph by identifying 
#' strongly connected components and grouping their nodes. It returns a simplified 
#' representation with compacted edges, node information, and component details.
#'
#' @param edges A data frame or matrix with two columns representing directed edges 
#'   (source and target nodes). Column 1 should contain the source nodes, and 
#'   column 2 should contain the target nodes.
#' @param echo Logical; if \code{TRUE}, prints progress information (currently unused 
#'   in the function but retained for compatibility).
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{edges}}{A unique matrix of edges between compacted nodes (no self-loops).}
#'   \item{\code{nodes}}{A data frame mapping each original node to its compact node label. 
#'     Nodes in strongly connected components are labeled as \code{"N#"}, 
#'     and all other nodes as \code{"R#"}.}
#'   \item{\code{nodes.list}}{A named list mapping each compact node ID to the original 
#'     node names it contains.}
#'   \item{\code{nodes.size}}{A named numeric vector giving the number of original nodes 
#'     in each compact node.}
#' }
#' @export
getGraphCompact <- function(edges, 
                            echo = T){
  
  g  <- graph_from_data_frame(edges, directed = TRUE)
  compsStrong <- components(g, mode = "strong")
  clustersStrons = which(compsStrong$csize != 1)
  names.mutual = names(compsStrong$membership)[compsStrong$membership %in% clustersStrons]
  names.rest =  names(compsStrong$membership)[!(compsStrong$membership %in% clustersStrons)]
  
  if(length(names.mutual) > 0){
    nodes.mutual = data.frame(node = paste0('N', compsStrong$membership[names.mutual]), 
                              name = names(compsStrong$membership[names.mutual]))  
  } else {
    nodes.mutual <- data.frame(node = character(), name = character(), 
                               stringsAsFactors = FALSE)  
  }
  if(length(names.rest) > 0){
    nodes.rest = data.frame(node = paste0('R', compsStrong$membership[names.rest]), 
                            name = names(compsStrong$membership[names.rest]))  
  } else {
    nodes.rest <- data.frame(node = character(), name = character(), 
                             stringsAsFactors = FALSE)  
  }
  
  nodes.info = rbind(nodes.mutual, nodes.rest)
  rownames(nodes.info) = nodes.info$name
  
  edges.compact = cbind(nodes.info[edges[,1],]$node,
                        nodes.info[edges[,2],]$node)
  edges.compact <- unique(edges.compact)
  edges.compact = edges.compact[edges.compact[,1] != edges.compact[,2],,drop=F]
  
  
  nodes.list <- split(nodes.info$name, nodes.info$node)
  table(nodes.info$node)
  nodes.size <- unlist(lapply(nodes.list, length))
  
  res.list = list(edges = edges.compact, 
                  nodes = nodes.info, 
                  nodes.list = nodes.list,
                  nodes.size = nodes.size)
  return(res.list)
  
}

#' Get indices of bypassed edges
#'
#' Finds edges that can be bypassed (i.e., there exists an alternative 2-step path).
#'
#' @param edges.compact Two-column matrix or data.frame of edges (from, to).
#' @return Integer vector of indices of bypassed edges.
#' @examples
#' edges <- matrix(c("A","B","B","C","A","C"), ncol=2, byrow=TRUE)
#' getEdgesIdxShortcut(edges)
#' @export
getEdgesIdxShortcut <- function(edges.compact) {
  # Get unique node names
  node.names <- unique(c(edges.compact))
  node.n <- length(node.names)
  
  # Map nodes to indices
  id1 <- match(edges.compact[,1], node.names)
  id2 <- match(edges.compact[,2], node.names)
  
  # Build sparse adjacency matrix
  A <- Matrix::sparseMatrix(i = id1, j = id2, x = TRUE, dims = c(node.n, node.n))
  
  # Get paths of length 2
  A2 <- A %*% A
  
  # Find bypassed edges (edges that have an alternative 2-step path)
  # A.remove <- (A2 & A)
  A.remove <- (A2 != 0) & (A != 0)
  # head(A.remove)
  # idx.remove <- which(A.remove, arr.ind = TRUE)
  nz <- Matrix::which(A.remove)                  # positions of TRUE as linear indices
  idx.remove <- arrayInd(nz, .dim = dim(A.remove))
  
  # Vectorized matching using interaction keys
  key.all <- interaction(id1, id2, drop = TRUE)
  key.remove <- interaction(idx.remove[,1], idx.remove[,2], drop = TRUE)
  
  # Find indices of edges that are bypassed
  idx.bypassed <- which(key.all %in% key.remove)
  
  return(idx.bypassed)
}



#' Remove direct edges from a graph. WORKING VERSION!!
#'
#' This function takes a list of edges and removes direct edges if a longer path exists.
#' Example list of edges:
#' (1) -> (2)
#' (2) -> (3)
#' (1) -> (3)
#' 
#' The edge (1) -> (3) should de removed, because path (1) -> (2) -> (3) exists.
#'
#' @param edges.compact A list of edges in the form of a matrix (n x 2).
#' @param echo Logical value for printing progress (default is TRUE).
#'
#' @return A list of edges without direct edges
#'
refineDirectEdges <- function(edges.compact, echo = T){
  g = igraph::make_graph(t(edges.compact), directed = TRUE)
  igraph::E(g)$name <- paste(edges.compact[,1], edges.compact[,2], sep = '-')
  
  # Find nodes, which should be kept with all their edges and delete them from the graph
  nodes.keep = c()
  n.nodes.keep = -1
  while(length(nodes.keep) != n.nodes.keep){
    n.nodes.keep = length(nodes.keep)
    # print(n.nodes.keep)
    
    deg.in <- igraph::degree(g, mode = "in")
    deg.out <- igraph::degree(g, mode = "out")
    # tails = names(deg.in)[((deg.in + deg.out) == 1) & ((deg.in * deg.out) == 0) | ((deg.in * deg.out) == 1)]
    tails = names(deg.in)[((deg.in + deg.out) == 1) & ((deg.in * deg.out) == 0) ]
    
    nodes.keep = c(nodes.keep, tails)
    g <- igraph::delete_vertices(g, tails)
  }
  
  # Remove connected components with size 1 and keep node names
  g.comp <- igraph::components(g)
  id.single = which(g.comp$csize == 1)
  nodes.single = names(g.comp$membership)[g.comp$membership %in% id.single]
  nodes.keep = c(nodes.keep, nodes.single)
  g <- igraph::delete_vertices(g, nodes.single)
  
  # Refine each connected component
  g.comp <- igraph::components(g)
  edges.polised = c()
  for(i.comp in 1:g.comp$no){
    if(g.comp$no == 0) break
    # message(i.comp)
    
    # Get subgraph
    names.comp = names(g.comp$membership)[g.comp$membership == i.comp]
    g.sub <- induced_subgraph(g, names.comp)
    
    # print(c(vcount(g.sub), ecount(g.sub)))
    # ggigraph(g.sub)
    
    # Find all nodes, which have "out" degree != 0.
    # TODO: change to >= 2 and check.
    deg.out <- igraph::degree(g.sub, mode = "out")
    targets = names(deg.out)[deg.out != 0]  
    edges.sub =  get.edgelist(g.sub)
    
    # Find all destinations of these nodes: (target) -> (out1)
    idx.target = edges.sub[,1] %in% targets
    out1 = edges.sub[idx.target, 2]
    out1.comb = paste(edges.sub[idx.target, 1], edges.sub[idx.target, 2], sep = '_')  # create "target_out1"
    
    # Find second-layer destinations: (out1) -> (out2)
    idx.out1 = which(edges.sub[,1] %in% unique(out1))
    out2 = tapply(edges.sub[idx.out1,2], edges.sub[idx.out1,1], function(x) list(x))
    
    # Connect second-layer destinations to the initial targets: (target) -> (out1) -> (out2)
    out12 = out2[out1]
    names(out12) = paste0(edges.sub[idx.target, 1], '_', out1, '_')
    
    # Remove the intermediate subname: change "target_out1_out2" into "target_out2"
    out12 = unlist(out12)
    out12.pref = sub("_.*", "", names(out12))
    out2.comb = paste(out12.pref, out12, sep = '_')
    
    # Find edges, which exist twice..
    out.common = intersect(out1.comb, out2.comb)  # intersect "target_out1" and "target_out2"
    # .. and remove these edges
    if(length(out.common) != 0){
      edges.delete <- as.matrix(data.frame(do.call(rbind, strsplit(out.common, "_"))))
      
      id.edges.delete <- sapply(1:nrow(edges.delete), function(i) get.edge.ids(g.sub, edges.delete[i,]))
      g.sub <- delete_edges(g.sub, id.edges.delete)
    }
    # print(c(vcount(g.sub), ecount(g.sub)))
    
    # 
    # OLD CODE, not efficient, but still here to remember the fail state.
    # i = 1
    # for(target.vertex in targets){
    #   i = i + 1
    #   if(round(i/100) == i/100) print(i)
    #   out1 <- V(g.sub)[neighbors(g.sub, target.vertex, mode = "out")]$name
    #   out2 <- unlist(sapply(out1, function(s) V(g.sub)[neighbors(g.sub, s, mode = "out")]$name))
    #   v.remove = intersect(out1, out2)
    #   if(length(v.remove) == 0) next
    #   
    #   edge_to_delete <- sapply(v.remove, function(s) get.edge.ids(g.sub, c(target.vertex, s)))
    #   
    #   g.sub <- delete_edges(g.sub, edge_to_delete)  
    # }
    # ggigraph(g.sub, label = F)
    # ggigraph(g.sub)
    
    # Save
    edges.sub = get.edgelist(g.sub)
    edges.polised = rbind(edges.polised, edges.sub)
  }
  
  # Add all edges for nodes, which were kept before
  edges.add = edges.compact[(edges.compact[,1] %in% nodes.keep) | (edges.compact[,2] %in% nodes.keep), ]
  edges.final = rbind(edges.polised, edges.add)
  return(edges.final)
}


#' Filter a coverage matrix by various criteria
#'
#' Filters a coverage matrix (`nestedness`) based on coverage percentage, sequence 
#' length, and minimum copy number.
#'
#' @param nestedness Data frame with coverage and length information. Must contain 
#'   columns: `name.query`, `name.target`, 
#'            `length.query`, `length.target`,
#'            `coverage.query`, `coverage.target` .
#' @param cov.cutoff Integer. Minimum coverage percentage to retain entries (default = NULL).
#' @param min.len Integer. Minimum sequence length to retain entries (default = NULL).
#' @param max.len Integer. Maximum sequence length to retain entries (default = NULL).
#' @param names.remove Character vector. Rows with these names as query or target are removed (default = NULL).
#' @param min.copy Integer. Minimum number of copies to retain entries (default = NULL).
#' @param show.echo Logical. Print the number of rows after each filtration step (default = FALSE).
#' @param end.gap Integer. Keep only rows where the hit is within this distance from an end of
#'   the query or the target; needs position columns (default = NULL).
#'
#' @return A filtered data frame with the same structure as `nestedness`.
#' @examples
#' \dontrun{
#' filtered <- filterNestedness(nestedness, cov.cutoff = 80, min.len = 500)
#' }
#' @export
filterNestedness <- function(nestedness,
                             cov.cutoff = NULL,
                             min.len    = NULL,
                             max.len    = NULL,
                             names.remove = NULL,
                             min.copy = NULL,
                             show.echo = F,
                             end.gap = NULL) {
  
  if(show.echo){
    pokaz('Initial number of rows:', nrow(nestedness))
  }
  
  # ---- Filter by ends ----
  if(!is.null(end.gap)){
    if(end.gap <= 0) stop('Wrong value of end.gap')
    cols.pos = c('beg.query', 'end.query', 'beg.target', 'end.target')
    if(!all(cols.pos %in% colnames(nestedness))){
      stop('Nestedness table has no positions; rerun simsearch with -positions')
    }
    d.to.end = pmax(pmin(nestedness$beg.target, nestedness$length.target - nestedness$end.target),
                    pmin(nestedness$beg.query, nestedness$length.query - nestedness$end.query))
    nestedness = nestedness[d.to.end <= end.gap,,drop=F]

    if(show.echo){
      pokaz('Number of rows after filtration by ends:', nrow(nestedness))
    }
  }
  
  # ---- Filter by names to remove ----
  if(!is.null(names.remove)){
    nestedness = nestedness[!(nestedness$name.query %in% names.remove) & 
                              !(nestedness$name.target %in% names.remove),]
    
    if(show.echo){
      pokaz('Number of rows after name filtration:', nrow(nestedness))
    }
  }
  
  # ---- Filter by coverage cutoff (percentage) ----
  if (!is.null(cov.cutoff)) {
    cov.cutoff <- normalizeCovCutoff(cov.cutoff)
    nestedness <- nestedness[(nestedness$coverage.query  >= cov.cutoff) |
                               (nestedness$coverage.target >= cov.cutoff), ]
    
    if(show.echo){
      pokaz('Number of rows after filtration by coverage:', nrow(nestedness))
    }
  }
  
  # ---- Filter by minimum length ----
  if (!is.null(min.len)) {
    nestedness <- nestedness[(nestedness$length.query  >= min.len) &
                               (nestedness$length.target >= min.len), , drop = FALSE]
    
    if(show.echo){
      pokaz('Number of rows after filtration by minimum length:', nrow(nestedness))
    }
  }
  
  # ---- Filter by maximum length ----
  if (!is.null(max.len)) {
    nestedness <- nestedness[(nestedness$length.query  <= max.len) &
                               (nestedness$length.target <= max.len), , drop = FALSE]
    
    if(show.echo){
      pokaz('Number of rows after filtration by maximum length:', nrow(nestedness))
    }
  }
  
  # ---- Filter by minimum number of copies ----
  if (!is.null(min.copy)) {

    if (is.null(cov.cutoff)) {
      warning("'cov.cutoff' sould be provided to filter by copy-number")
    }

    cov.cutoff <- normalizeCovCutoff(cov.cutoff)

    nestedness.equal <- nestedness[(nestedness$coverage.query  >= cov.cutoff) &
                                     (nestedness$coverage.target >= cov.cutoff) &
                                     (nestedness$length.query/nestedness$length.target >= cov.cutoff) &
                                     (nestedness$length.target/nestedness$length.query >= cov.cutoff), , drop = FALSE]

    if (nrow(nestedness.equal) > 0) {

      if(min.copy == 2){
        sv.passed = c(nestedness.equal$name.query, nestedness.equal$name.target)
      } else {
        # getGraphComponents should return:
        #   $membership — vector of component IDs (names = vertices)
        #   $csize      — vector of component sizes (index = component ID)
        g.comp <- getGraphComponents(nestedness.equal[, c("name.query", "name.target")])

        comp.passed <- which(g.comp$csize >= min.copy)
        sv.passed   <- names(g.comp$membership)[g.comp$membership %in% comp.passed]
      }

      nestedness <- nestedness[(nestedness$name.query  %in% sv.passed) &
                                 (nestedness$name.target %in% sv.passed), , drop = FALSE]

    } else {
      # Return an empty data frame with the same structure if no edges remain
      nestedness <- nestedness[0, , drop = FALSE]
    }
    if(show.echo){
      pokaz('Number of rows after filtration by copies:', nrow(nestedness))
    }
  }
  
  return(nestedness)
}


#' Filter graph edges by various criteria
#'
#' @description
#' Filters an edge matrix by:
#' * minimum component size,
#' * removing inter-community edges,
#' * removing bridge edges.
#'
#' @param edges Two-column edge list (matrix or data.frame).
#' @param min.comp.size Integer or NULL. Remove edges connected to components smaller than this size.
#' @param remove.intercommunity Logical. If TRUE, keep only edges inside the same community.
#' @param remove.bridges Logical. If TRUE, remove bridge edges.
#' @param remove.singletons Logical. If TRUE, keep only edges between SVs which have at least one reciprocal edge.
#' @param show.echo Logical. If TRUE, print the number of edges after bridge filtration.
#'
#' @return Filtered edge list (matrix).
#' @examples
#' \dontrun{
#' edges <- data.frame(from = c("a","a","b","c","d"),
#'                     to   = c("b","c","c","d","e"))
#' filterEdges(edges, min.comp.size = 3,
#'             remove.intercommunity = TRUE,
#'             remove.bridges = TRUE)
#' }
#' @importFrom igraph graph_from_edgelist simplify bridges delete_edges as_data_frame
#' @export
filterEdges <- function(edges,
                        min.comp.size = NULL,
                        remove.intercommunity = FALSE,
                        remove.bridges = FALSE,
                        remove.singletons = FALSE,
                        show.echo = F) {
  
  # ---- Filter by component size ----
  if (!is.null(min.comp.size)) {
    g.comp <- getGraphComponents(edges)
    comp.remove <- which(g.comp$csize < min.comp.size)
    sv.remove <- names(g.comp$membership)[g.comp$membership %in% comp.remove]
    edges <- edges[!(edges[,1] %in% sv.remove) & !(edges[,2] %in% sv.remove), , drop = FALSE]
  }
  
  # ---- Filter edges between communities ----
  if (remove.intercommunity) {
    communities <- getGraphCommunities(edges)
    edges <- edges[communities[edges[,1]] == communities[edges[,2]], , drop = FALSE]
  }
  
  # ---- Filter bridges ----
  if (remove.bridges) {
    g <- igraph::graph_from_edgelist(as.matrix(edges), directed = FALSE)
    g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
    bridge.ids <- igraph::bridges(g)
    g.no.bridges <- igraph::delete_edges(g, bridge.ids)
    edges.no.bridges <- as.matrix(igraph::as_data_frame(g.no.bridges, what = "edges"))
    
    sv.remain = c(edges.no.bridges[,1], edges.no.bridges[,2])
    
    if(show.echo){
      pokaz('Number of edges after bridge filtration (undirected):', nrow(edges.no.bridges))
    }
    
    edges = edges[(edges[,1] %in% sv.remain) & 
                    (edges[,2] %in% sv.remain),, drop= F]
    
    if(show.echo){
      pokaz('Number of edges after bridge filtration:', nrow(edges))
    }
  }
  
  # ---- Remove Singletons ----
  if(remove.singletons){

    key.dir <- paste(edges[,1], edges[,2], sep="__")
    key.rev <- paste(edges[,2], edges[,1], sep="__")
    
    idx.passed = which(key.dir %in% key.rev)
    sv.passed = c(edges[idx.passed,1], edges[idx.passed,2])
    
    if (length(sv.passed) > 0) {

      edges <- edges[(edges[,1] %in% sv.passed) &
                       (edges[,2] %in% sv.passed), , drop = FALSE]

    } else {
      # Return an empty data frame with the same structure if no edges remain
      edges <- edges[0, , drop = FALSE]
    }

  }
  
  return(edges)
}

#' Keep the dominant edges of the compact graph
#'
#' An edge between two compact nodes is kept when enough members of both nodes
#' take part in it.
#'
#' @param edges Two-column edge list, child -> parent.
#' @param dominant.effect Minimal fraction of the members of the child node
#' which should have an edge to the parent node.
#' @param dominant.effect.to Minimal fraction of the members of the parent node
#' which should get an edge from the child node. By default the same as
#' \code{dominant.effect}; a lower value makes the filter asymmetric: all the
#' short variants should be attached, but not to most of the long ones.
#' @param show.echo Logical. Not used at present.
#'
#' @export
filterEdgesDominant <- function(edges,
                                dominant.effect = 0.7,
                                dominant.effect.to = dominant.effect,
                                show.echo = F){
  
  graph.compact = getGraphCompact(edges)
  edges.compact = graph.compact$edges
  names2nodes = setNames(graph.compact$nodes$node, nm = graph.compact$nodes$name)
  
  if(nrow(edges.compact) == 0) return(edges)
  # For every edge - number of supperted combinations from both sides. 
  # It should be more than dominant.effect
  
  edges.expand = data.frame(sv1 = edges[,1],
                            sv2 = edges[,2],
                            n1 = names2nodes[edges[,1]],
                            n2 = names2nodes[edges[,2]])
  edges.expand = edges.expand[edges.expand$n1 != edges.expand$n2,]
  edges.expand$comb = paste(edges.expand$n1, edges.expand$n2, sep = '|')
  
  
  cnt <- aggregate(cbind(sv1, sv2) ~ comb, data = edges.expand, FUN = function(x) length(unique(x)))
  nodes <- aggregate(cbind(n1, n2) ~ comb, data = edges.expand, FUN = unique)
  cnt <- merge(nodes, cnt, by = "comb")
  
  cnt$p1 = cnt$sv1 / graph.compact$nodes.size[cnt$n1]
  cnt$p2 = cnt$sv2 / graph.compact$nodes.size[cnt$n2]
  
  comb.remove = cnt$comb[(cnt$p1 < dominant.effect) |
                           (cnt$p2 < dominant.effect.to)]
  
  comb.edges = paste(edges.compact[,1], edges.compact[,2], sep = '|')
  
  idx.edge.remove = which(comb.edges %in% comb.remove)
  
  if(length(idx.edge.remove) > 0){
    edges.remove = edges.compact[idx.edge.remove,,drop=F]
    combination.remove = paste(edges.remove[,1], edges.remove[,2])
    
    combination.edges = paste(names2nodes[edges[,1]], names2nodes[edges[,2]])
    edges = edges[! (combination.edges %in% combination.remove) ,, drop=F]
  }
  
  return(edges)
}


#' Remove Shortcut Edges in the Nestedness Graph
#'
#' Works on the compact graph (nodes with the same neighbours merged) and removes
#' the edges which jump over intermediate nodes.
#'
#' @param edges Two-column matrix of edges between SVs.
#' @param show.echo Logical, print the progress.
#'
#' @return The matrix of edges without shortcuts.
#' @export
filterEdgesShortcut <- function(edges, show.echo = F){
  
  
  if(nrow(edges) == 0) stop('Edge matrix is empty')
  
  graph.compact = getGraphCompact(edges)
  edges.compact = graph.compact$edges
  names2nodes = setNames(graph.compact$nodes$node, nm = graph.compact$nodes$name)
  
  if(nrow(edges.compact) == 0) return(edges)
  
  if(nrow(edges.compact) == 0){
    if(show.echo) pokazAttention('The compact graph has no edges')
    return(edges)
  }
  
  # Components with two nodes are not needed to be filtered, therefore min.comp.size = 3
  edges.compact = filterEdges(edges.compact, min.comp.size = 3)
  
  if(nrow(edges.compact) == 0){
    if(show.echo) pokazAttention('The compact graph has no edges')
    return(edges)
  }
  
  idx.bypassed = getEdgesIdxShortcut(edges.compact)
  
  if(length(idx.bypassed) == 0){
    if(show.echo) pokazAttention('No baypassed Edges in the initial graph')
    return(edges)
  }
  
  if(length(idx.bypassed) > 0){
    edges.bypassed = edges.compact[idx.bypassed,,drop=F]
    combination.baypassed = paste(edges.bypassed[,1], edges.bypassed[,2])
    
    combination.edges = paste(names2nodes[edges[,1]], names2nodes[edges[,2]])
    edges = edges[! (combination.edges %in% combination.baypassed) ,, drop=F]  
  }
  
  return(edges)
}

#' Restore missing SV edges to the graph
#'
#' Re-adds edges for structural variants (SVs) that were removed, assigning each
#' missing SV to the component where most of its neighbors belong (if the
#' dominance is above `dominant.effect`).
#'
#' @param edges Current edge list (matrix or data frame, 2 columns).
#' @param edges.init Initial full edge list.
#' @param dominant.effect Numeric threshold (0–1) for dominant component membership. Default: 0.7.
#' @param show.echo Logical, print progress if TRUE. Default: FALSE.
#'
#' @return Updated edge list with restored SV edges.
#' @export
putEdgesBack <- function(edges, 
                         edges.init,
                         dominant.effect = 0.7,
                         show.echo=F){
  
  # Length of SVs
  sv.len = parseStrings(unique(c(as.matrix(edges.init))), 2, numeric = T)
  
  # SVs to put back
  sv.edges = unique(c(as.matrix(edges)))
  sv.back = setdiff(c(as.matrix(edges.init)), sv.edges)  
  
  # Don't put back new top nodes to the existing components, 
  # New nodes to the existing components should have existing sequences as a cap.
  sv.back = sv.back[sv.back %in% edges.init[edges.init[,2] %in% sv.edges,1]]
  
  if(length(sv.back) == 0){
    if(show.echo) pokaz('No SVs to put back', length(sv.back))
    return(edges)
  } else {
    if(show.echo) pokaz('Number of SVs to put back', length(sv.back))  
  }

  # Edges back
  edges.back = edges.init
  edges.back = edges.back[(edges.back[,1] %in% sv.back) | (edges.back[,2] %in% sv.back),, drop=F]
  edges.back = as.matrix(edges.back)
  
  # Components
  components.info = getGraphComponents(edges) 
  components = components.info$membership
  
  # Get SVs from the "top" vertices
  graph.compact = getGraphCompact(edges)
  edges.compact = graph.compact$edges 
  top.nodes = setdiff(edges.compact[,2], edges.compact[,1])
  top.svs = graph.compact$nodes$name[graph.compact$nodes$node %in% top.nodes]
  
  # Filter edges.back not to cover to top nodes
  edges.back = edges.back[!(edges.back[,1] %in% top.svs),, drop=F]
  
  # Nested SVs for each SV to put back
  edges.inner = edges.init[edges.init[,2] %in% sv.back,, drop=F]
  sv.inner = split(edges.inner[,1], edges.inner[,2])
  
  n.edges.back = -1
  while (n.edges.back != nrow(edges.back)) {
    if(show.echo) pokaz('Iteration')
    n.edges.back = nrow(edges.back)
    if(n.edges.back == 0) break
    
    edges.data = data.frame(comp1 = unname(components[edges.back[,1]]),
                            comp2 = unname(components[edges.back[,2]]))
    edges.data[is.na(edges.data)] = 0
    edges.data$comp = rowSums(edges.data)
    
    idx.remove = (edges.data$comp1 != edges.data$comp2) & 
      (edges.data$comp1 != 0) & 
      (edges.data$comp2 != 0)
    if(any(idx.remove)){
      edges.data = edges.data[!idx.remove,]
      edges.back = edges.back[!idx.remove,, drop=F]
    }
    if(nrow(edges.data) == 0) break
    
    idx.back.sure = which((edges.data$comp1 == edges.data$comp2) & 
                            (edges.data$comp1 != 0))
    if(length(idx.back.sure) > 0){
      edges.data[idx.back.sure, 1:3] = 0  
    }
    
    edges.data$sv = ''
    if(sum(edges.data$comp1 * edges.data$comp2) != 0) stop('Sonething wrong with edges.data')
    idx.tmp = edges.data$comp1 == 0
    edges.data$sv[idx.tmp] = edges.back[idx.tmp, 1]
    idx.tmp = edges.data$comp2 == 0
    edges.data$sv[idx.tmp] = edges.back[idx.tmp, 2]
    if(any((edges.data$sv %in% sv.edges))) stop('Sonething wrong with SVs in edges.data')
    edges.data$sv[edges.data$comp == 0] = ''
    
    edges.data$combination = paste(edges.data$sv, edges.data$comp)
    
    cnt <- aggregate(
      cbind(sv.cnt = 1, n.top = comp2) ~ combination,
      data = edges.data,
      FUN = sum
    )
    comb.sv <- aggregate(
      sv ~ combination,
      data = edges.data,
      FUN = unique
    )
    cnt.sv = table(edges.data$sv)
    cnt <- merge(cnt, comb.sv, by = "combination", all.x = TRUE)
    cnt$percent = cnt$sv.cnt / cnt.sv[cnt$sv]
    cnt = cnt[cnt$sv != '',]
    
    if(sum(is.na(cnt$percent)) > 0) stop('NA in %')
    
    cnt.dominant = (cnt$percent >= dominant.effect) & (cnt$n.top > 0)
    
    # Do not put back SVs, which would be umbrellas for independent nodes
    idx.dominant = which(cnt.dominant)
    if(length(idx.dominant) > 0){
      graph.cur = getGraphCompact(edges)
      g.cur = igraph::graph_from_data_frame(as.data.frame(graph.cur$edges), directed = TRUE,
                                            vertices = data.frame(name = unique(graph.cur$nodes$node)))
      for(i.cnt in idx.dominant){
        sv.children = sv.inner[[cnt$sv[i.cnt]]]
        sv.children = sv.children[sv.children %in% graph.cur$nodes$name]
        if(hasIndependentNodes(g.cur, graph.cur$nodes[sv.children,]$node)){
          if(show.echo) pokaz('Umbrella is not put back', cnt$sv[i.cnt])
          cnt.dominant[i.cnt] = F
        }
      }
    }
    
    idx.back.sure = c(idx.back.sure, which(edges.data$combination %in% cnt$combination[cnt.dominant]))
    
    if(length(idx.back.sure) > 0){
      if(show.echo) pokaz('Number of edges to put back:', length(idx.back.sure))  
      components[edges.data$sv[idx.back.sure]] = edges.data$comp[idx.back.sure]
      edges = rbind(edges, edges.back[idx.back.sure,,drop=F])
      
      # Checkup
      components.info1 = getGraphComponents(edges) 
      if(components.info1$no != components.info$no) stop('Number of components is wrong')
      
      # edges.back = edges.back[(edges.data$comp == 0),,drop=F]
      
      edges.back = edges.back[-idx.back.sure,,drop=F]
      edges.data = edges.data[-idx.back.sure,]
      
    } 
    edges.back = edges.back[!(edges.data$combination %in% cnt$combination[!cnt.dominant]),,drop=F]
  
  }
  
  # The rest of edges are not put back: their SVs are not nested into the existing components,
  # and they should not form new ones
  
  return(edges)
}

#' Attribute SVs Removed from the Graph to Its Components
#'
#' Iteratively puts back the SVs which are in \code{edges.init} but not in
#' \code{edges}: an SV goes to a component when its edges point there with the
#' dominant share.
#'
#' @param edges Two-column matrix of the filtered edges between SVs.
#' @param edges.init Two-column matrix of the initial edges, before filtering.
#' @param dominant.effect Minimal share of edges to one component to attribute an SV to it.
#' @param show.echo Logical, print the progress.
#'
#' @return Named vector: the component of each SV put back, names are SV names.
#' @export
attributeNodes <- function(edges,
                           edges.init,
                           dominant.effect = 0.7,
                           show.echo=F){
  # Length of SVs
  sv.len = parseStrings(unique(c(as.matrix(edges.init))), 2, numeric = T)
  
  # SVs to put back
  sv.edges = unique(c(as.matrix(edges)))
  sv.back = setdiff(c(as.matrix(edges.init)), sv.edges)  
  
  if(length(sv.back) == 0){
    if(show.echo) pokaz('No SVs to put back', length(sv.back))
    return(setNames(numeric(0), character(0)))
  } else {
    if(show.echo) pokaz('Number of SVs to put back', length(sv.back))  
  }
  
  # Edges back
  edges.back = edges.init
  edges.back = edges.back[(edges.back[,1] %in% sv.back) | (edges.back[,2] %in% sv.back),, drop=F]
  edges.back = as.matrix(edges.back)
  
  # Components
  components.info = getGraphComponents(edges) 
  components = components.info$membership
  
  n.edges.before = nrow(edges)
  n.edges.back = -1
  while (n.edges.back != nrow(edges.back)) {
    if(show.echo) pokaz('Iteration')
    n.edges.back = nrow(edges.back)
    if(n.edges.back == 0) break
    
    edges.data = data.frame(comp1 = unname(components[edges.back[,1]]),
                            comp2 = unname(components[edges.back[,2]]))
    edges.data[is.na(edges.data)] = 0
    edges.data$comp = rowSums(edges.data)
    
    idx.remove = (edges.data$comp1 != edges.data$comp2) & 
      (edges.data$comp1 != 0) & 
      (edges.data$comp2 != 0)
    if(any(idx.remove)){
      edges.data = edges.data[!idx.remove,]
      edges.back = edges.back[!idx.remove,, drop=F]
    }
    if(nrow(edges.data) == 0) break
    
    idx.back.sure = which((edges.data$comp1 == edges.data$comp2) & 
                            (edges.data$comp1 != 0))
    if(length(idx.back.sure) > 0){
      edges.data[idx.back.sure, 1:3] = 0  
    }
    
    edges.data$sv = ''
    if(sum(edges.data$comp1 * edges.data$comp2) != 0) stop('Sonething wrong with edges.data')
    idx.tmp = edges.data$comp1 == 0
    edges.data$sv[idx.tmp] = edges.back[idx.tmp, 1]
    idx.tmp = edges.data$comp2 == 0
    edges.data$sv[idx.tmp] = edges.back[idx.tmp, 2]
    if(any((edges.data$sv %in% sv.edges))) stop('Sonething wrong with SVs in edges.data')
    edges.data$sv[edges.data$comp == 0] = ''
    
    edges.data$combination = paste(edges.data$sv, edges.data$comp)
    
    cnt <- aggregate(
      cbind(sv.cnt = 1, n.top = comp2) ~ combination,
      data = edges.data,
      FUN = sum
    )
    comb.sv <- aggregate(
      sv ~ combination,
      data = edges.data,
      FUN = unique
    )
    cnt.sv = table(edges.data$sv)
    cnt <- merge(cnt, comb.sv, by = "combination", all.x = TRUE)
    cnt$percent = cnt$sv.cnt / cnt.sv[cnt$sv]
    cnt = cnt[cnt$sv != '',]
    
    if(sum(is.na(cnt$percent)) > 0) stop('NA in %')
    
    cnt.dominant = (cnt$percent >= dominant.effect)
    
    idx.back.sure = c(idx.back.sure, which(edges.data$combination %in% cnt$combination[cnt.dominant]))
    
    if(length(idx.back.sure) > 0){
      if(show.echo) pokaz('Number of edges to put back:', length(idx.back.sure))  
      components[edges.data$sv[idx.back.sure]] = edges.data$comp[idx.back.sure]
      edges = rbind(edges, edges.back[idx.back.sure,,drop=F])
      
      # Checkup
      components.info1 = getGraphComponents(edges) 
      if(components.info1$no != components.info$no) stop('Number of components is wrong')
      
      # edges.back = edges.back[(edges.data$comp == 0),,drop=F]
      
      edges.back = edges.back[-idx.back.sure,,drop=F]
      edges.data = edges.data[-idx.back.sure,]
      
    } 
    edges.back = edges.back[!(edges.data$combination %in% cnt$combination[!cnt.dominant]),,drop=F]
  }
  
  components.sv.back = components[names(components) %in% sv.back]
  
  return(components.sv.back)
}

#' Check whether some of the compact nodes are independent
#'
#' Two nodes are independent when there is no path between them in any
#' direction: neither of them is nested into the other one.
#'
#' @param g.compact Directed graph of the compact nodes.
#' @param nodes Names of the compact nodes.
#'
#' @return TRUE if at least two of the nodes are independent.
#' @export
hasIndependentNodes <- function(g.compact, nodes){
  nodes = unique(nodes)
  if(length(nodes) < 2) return(FALSE)
  
  d = igraph::distances(g.compact, v = nodes, to = nodes, mode = "out")
  linked = is.finite(d) | is.finite(t(d))
  
  return(!all(linked))
}

#' Resolve Fork Nodes in the Nestedness Graph
#'
#' A fork node is nested into two or more nodes. The edges which are supported
#' by enough common neighbours and by the coverage of the flanks remain, the rest
#' are removed; when no edge is supported, the node is disconnected from all of them.
#'
#' @param edges Two-column matrix of edges between SVs.
#' @param seqs Named vector of SV sequences.
#' @param flank.length Length of the flanks to compare.
#' @param cutoff.remain.edges Minimal share of common neighbours on the "from"-side to keep an edge.
#' @param cutoff.remain.edges.to The same on the "to"-side.
#' @param flank.cover.cutoff Minimal coverage of the flanks to keep an edge.
#' @param show.echo Logical, print the progress.
#' @param check.all.double Logical, consider also every merged node of the compact graph
#' with outgoing edges, not only nodes with two or more outgoing edges.
#' @param flank.scores Optional precomputed flank scores (from simsearch positions).
#'
#' @return The matrix of edges after resolving the forks.
#' @export
solveForkNodes <- function(edges,
                           seqs,
                           flank.length = 200,
                           cutoff.remain.edges = 0.7,
                           cutoff.remain.edges.to = cutoff.remain.edges,
                           flank.cover.cutoff = 0.8,
                           show.echo = FALSE,
                           check.all.double = F,
                           flank.scores = NULL)
{
  
  graph.compact <- getGraphCompact(edges)
  edges.compact <- graph.compact$edges
  names2nodes = setNames(graph.compact$nodes$node, nm = graph.compact$nodes$name)
  
  if(nrow(edges.compact) == 0) return(edges)
  
  if (nrow(edges.compact) == 0) {
    return(edges)
  }
  
  g.compact = igraph::graph_from_edgelist(edges.compact, directed = TRUE)
  
  comp.before <- NULL
  comp.after  <- NULL
  
  # Consider all nodes that have at least two outgoing edges
  stat.neighbours.all <- NULL
  
  if(!check.all.double){
    nodes.parasite <- unique(edges.compact[duplicated(edges.compact[, 1]), 1])  
  } else {
    if(show.echo) pokaz('Check all inner arrows')
    nodes.parasite = names(graph.compact$nodes.size)[graph.compact$nodes.size > 1]
    nodes.parasite = nodes.parasite[nodes.parasite %in% edges.compact[,1]] 
  }
  
  if(show.echo) pokaz('Number of Fork nodes', length(nodes.parasite))
  
  for (node.from in nodes.parasite) {
    if(show.echo) pokaz(node.from)
    stat.neighbours <- data.frame(edge.id = which(edges.compact[, 1] == node.from))
    
    stat.neighbours$node.from <- node.from
    stat.neighbours$node.to   <- edges.compact[stat.neighbours$edge.id, 2]
    stat.neighbours$size.from <- graph.compact$nodes.size[node.from]
    stat.neighbours$size.to   <- graph.compact$nodes.size[stat.neighbours$node.to]
    
    edges.nei <- edges[edges[, 1] %in% graph.compact$nodes.list[[node.from]], ]
    
    # Find how many are connected on the "from"-side
    edges.nei.mod <- edges.nei
    edges.nei.mod[, 2] <- graph.compact$nodes[edges.nei[, 2], ]$node
    edges.nei.mod <- unique(edges.nei.mod)
    
    connect.from     <- split(edges.nei.mod[, 1], edges.nei.mod[, 2])
    connect.from.len <- unlist(lapply(connect.from, length))
    # stat.neighbours$n.from <- connect.from.len[stat.neighbours$node.from]
    stat.neighbours$n.from <- connect.from.len[stat.neighbours$node.to]
    
    # Find how many are connected on the "to"-side
    names.to <- unique(edges.nei[, 2])
    nodes.to <- graph.compact$nodes[names.to, ]$node
    
    cnt.nodes.to <- table(nodes.to)
    stat.neighbours$n.to <- cnt.nodes.to[stat.neighbours$node.to]
    
    if (sum(is.na(stat.neighbours)) > 0)
      stop("Wrong names of neighbours.")
    
    # Compute proportions
    stat.neighbours$p.from <- stat.neighbours$n.from / stat.neighbours$size.from
    stat.neighbours$p.to   <- stat.neighbours$n.to   / stat.neighbours$size.to
    
    stat.neighbours$remain <-
      (stat.neighbours$p.to   >= cutoff.remain.edges.to) &
      (stat.neighbours$p.from >= cutoff.remain.edges)
    
    # Check whether the sequences are intersect by flanking regions
    
    edges.nei.mod <- edges.nei
    edges.nei.mod[, 2] <- graph.compact$nodes[edges.nei[, 2], ]$node
    
    for (irow in which(stat.neighbours$remain)) {
      node.to <- stat.neighbours$node.to[irow]
      
      idx.tmp <- which(edges.nei.mod[, 2] == node.to)[1]
      edge.tmp <- edges.nei[idx.tmp, ]
      
      # Flank scores from the simsearch positions
      if(!is.null(flank.scores)){
        score.tot <- flank.scores[paste(edge.tmp[1], edge.tmp[2], sep = '\t')]
        if(is.na(score.tot)) score.tot <- 0
      } else {
        s1 <- seq2nt(seqs[edge.tmp[1]])
        s2 <- seq2nt(seqs[edge.tmp[2]])
        
        # n.cut <- min(round(length(s1) / flank.cover.cutoff), length(s2))
        # n.cut = min(n.cut, flank.length)
        n.cut = min(c(flank.length, length(s1), length(s2)))
        
        score.tot <- scoreFlankCoverage(s1, s2, n.cut, 15, 12)
      }
      
      if (score.tot < flank.cover.cutoff) {
        stat.neighbours$remain[irow] <- FALSE
      }
    }
    
    # Fork is not solved: the node is nested into two independent nodes - disconnect all
    if(hasIndependentNodes(g.compact, stat.neighbours$node.to[stat.neighbours$remain])){
      if(show.echo) pokaz('Fork is not solved', node.from)
      stat.neighbours$remain = F
    }
    
    # # Remain the shortest?
    # if(sum(stat.neighbours$remain) > 1){
    #   stat.neighbours$len.to[!stat.neighbours$remain] = 0
    #   irow.shortest = which.min(stat.neighbours$len.to)
    #   
    #   stat.neighbours$remain = F
    #   stat.neighbours$remain[irow.shortest] = T
    # }
    
    stat.neighbours.all <- rbind(stat.neighbours.all, stat.neighbours)
  }
  
  if(!is.null(stat.neighbours.all)){
    idx.edge.remove = stat.neighbours.all$edge.id[!stat.neighbours.all$remain]  
  } else {
    idx.edge.remove = c()
  }
  
  
  if(length(idx.edge.remove) > 0){
    edges.remove = edges.compact[idx.edge.remove,,drop=F]
    combination.remove = paste(edges.remove[,1], edges.remove[,2])
    
    combination.edges = paste(names2nodes[edges[,1]], names2nodes[edges[,2]])
    edges = edges[! (combination.edges %in% combination.remove) ,, drop=F]
  }
  
  return(edges)
}

#' Resolve Umbrella Nodes in the Nestedness Graph
#'
#' An umbrella node contains two or more nodes. The edges which are supported
#' by enough common neighbours and by the coverage of the flanks remain, the rest
#' are removed; when no edge is supported, the node is disconnected from all of them.
#'
#' @param edges Two-column matrix of edges between SVs.
#' @param seqs Named vector of SV sequences.
#' @param flank.length Length of the flanks to compare.
#' @param cutoff.remain.edges Minimal share of common neighbours on the "from"-side to keep an edge.
#' @param cutoff.remain.edges.to The same on the "to"-side.
#' @param flank.cover.cutoff Minimal coverage of the flanks to keep an edge.
#' @param show.echo Logical, print the progress.
#' @param flank.scores Optional precomputed flank scores (from simsearch positions).
#'
#' @return The matrix of edges after resolving the umbrellas.
#' @export
solveUmbrellaNodes <- function(edges,
                               seqs, 
                               flank.length = 200,
                               cutoff.remain.edges = 0.7,
                               cutoff.remain.edges.to = cutoff.remain.edges,
                               flank.cover.cutoff = 0.8,
                               show.echo = FALSE,
                               flank.scores = NULL){
  
  graph.compact = getGraphCompact(edges)
  edges.compact = graph.compact$edges
  names2nodes = setNames(graph.compact$nodes$node, nm = graph.compact$nodes$name)
  
  if(nrow(edges.compact) == 0) return(edges)
  
  if(nrow(edges.compact) == 0){
    return(edges)
  }

  # Umbrella nodes  
  nodes.umbrella = setdiff(unique(edges.compact[duplicated(edges.compact[,2]),2]),
                           edges.compact[,1])
  
  # Umbrella node with the frequency = 1 is a fake for sure! just remove it
  nodes.umbrella.remove = intersect(nodes.umbrella,
                                  names(graph.compact$nodes.size)[graph.compact$nodes.size == 1])
  names.umbrella.remove = graph.compact$nodes$name[graph.compact$nodes$node %in% nodes.umbrella.remove]
  edges = edges[!(edges[,2] %in% names.umbrella.remove),,drop=F]
  
  # Umbrella nodes on all levels, not only the top ones
  nodes.umbrella = unique(edges.compact[duplicated(edges.compact[,2]),2])
  nodes.umbrella = setdiff(nodes.umbrella, nodes.umbrella.remove)
  
  g.compact = igraph::graph_from_edgelist(edges.compact, directed = TRUE)
  
  if(length(nodes.umbrella) == 0){
    return(edges)
  }
  
  if(show.echo) pokaz('Number of Umbrella Nodes', length(nodes.umbrella))
  stat.neighbours.all = c()
  for(node.to in nodes.umbrella){
    if(show.echo) pokaz(node.to)
    
    stat.neighbours = data.frame(edge.id = which(edges.compact[,2] == node.to))
    
    stat.neighbours$node.from = edges.compact[stat.neighbours$edge.id,1]
    stat.neighbours$node.to = node.to
    stat.neighbours$size.from = graph.compact$nodes.size[stat.neighbours$node.from] 
    stat.neighbours$size.to = graph.compact$nodes.size[stat.neighbours$node.to] 
    
    edges.nei = edges[edges[,2] %in% graph.compact$nodes.list[[node.to]], ]
    
    # Find how many are connected on the "to"-side
    edges.nei.mod = edges.nei
    edges.nei.mod[,1] = graph.compact$nodes[edges.nei[,1],]$node
    edges.nei.mod = unique(edges.nei.mod)
    
    connect.to = split(edges.nei.mod[,2], edges.nei.mod[,1])
    connect.to.len = unlist(lapply(connect.to, length))
    stat.neighbours$n.to = connect.to.len[stat.neighbours$node.from]
    
    # Find how many are connected on the "from"-side
    names.from = unique(edges.nei[,1])
    nodes.from = graph.compact$nodes[names.from,]$node
    
    cnt.nodes.from = table(nodes.from)
    stat.neighbours$n.from = cnt.nodes.from[stat.neighbours$node.from]
    if(sum(is.na(stat.neighbours)) > 0) stop('Wrong names of neighbours.')
    
    # Compute proportions
    stat.neighbours$p.from = stat.neighbours$n.from / stat.neighbours$size.from
    stat.neighbours$p.to = stat.neighbours$n.to / stat.neighbours$size.to
    
    stat.neighbours$remain = (stat.neighbours$p.to >= cutoff.remain.edges.to) & 
      (stat.neighbours$p.from >= cutoff.remain.edges)
    
    # Check whether the sequences are intersect by flanking regions
    
    edges.nei.mod = edges.nei
    edges.nei.mod[,1] = graph.compact$nodes[edges.nei[,1],]$node
    stat.neighbours$len.from = 0
    stat.neighbours$len.to = 0
    for(irow in which(stat.neighbours$remain)){
      # if(show.echo) pokaz(nrow(stat.neighbours))
      node.from = stat.neighbours$node.from[irow]
      # stop()
      
      idx.tmp = which(edges.nei.mod[,1] == node.from)[1]
      edge.tmp = edges.nei[idx.tmp,,drop=F]
      
      # Flank scores from the simsearch positions
      if(!is.null(flank.scores)){
        score.tot <- flank.scores[paste(edge.tmp[1], edge.tmp[2], sep = '\t')]
        if(is.na(score.tot)) score.tot <- 0
      } else {
        s1 = seq2nt(seqs[edge.tmp[1]])
        s2 = seq2nt(seqs[edge.tmp[2]])
        
        stat.neighbours$len.from[irow] = length(s1)
        stat.neighbours$len.to[irow] = length(s2)
        
        # n.cut = min(round(length(s1) / flank.cover.cutoff), length(s2))
        n.cut = min(c(flank.length, length(s1), length(s2)))
        
        score.tot <- scoreFlankCoverage(s1, s2, n.cut, 15, 12)
      }
      
      if(score.tot < flank.cover.cutoff){
        stat.neighbours$remain[irow] = F
      }
    }
    
    # Umbrella is not solved: the node contains two independent nodes - disconnect all
    if(hasIndependentNodes(g.compact, stat.neighbours$node.from[stat.neighbours$remain])){
      if(show.echo) pokaz('Umbrella is not solved', node.to)
      stat.neighbours$remain = F
    }
    
    # # Remain the longest and those which match with the longest
    # if(sum(stat.neighbours$remain) > 1){
    #   stat.neighbours$len.from[!stat.neighbours$remain] = 0
    #   irow.longest = which.max(stat.neighbours$len.from)
    #   
    #   stat.neighbours$remain = F
    #   stat.neighbours$remain[irow.longest] = T
    # }
    
    # Keep the results in the common dataframe
    stat.neighbours.all = rbind(stat.neighbours.all, stat.neighbours)
    # stop()
  }
  
  if(!is.null(stat.neighbours.all)){
    idx.edge.remove = stat.neighbours.all$edge.id[!stat.neighbours.all$remain]
  } else {
    idx.edge.remove = c()
  }
  
  if(length(idx.edge.remove) > 0){
    edges.remove = edges.compact[idx.edge.remove,,drop=F]
    combination.remove = paste(edges.remove[,1], edges.remove[,2])
    
    combination.edges = paste(names2nodes[edges[,1]], names2nodes[edges[,2]])
    edges = edges[! (combination.edges %in% combination.remove) ,, drop=F]
  }
  
  return(edges)
}

#' Coverage Cutoff as a Fraction
#'
#' @param cov.cutoff Coverage cutoff, as a fraction (0..1) or as a percentage (10..100).
#'
#' @return The cutoff as a fraction.
#' @export
normalizeCovCutoff <- function(cov.cutoff) {
  if (cov.cutoff >= 10 && cov.cutoff <= 100) {
    cov.cutoff <- cov.cutoff / 100
  } else if (cov.cutoff < 0 || cov.cutoff > 1) {
    stop("cov.cutoff does not make sense")
  }
  return(cov.cutoff)
}

#' Read the Graph of One Family
#'
#' This function reads the piece of the nestedness table of one family,
#' written by `sv_03b_family_graphs.R` into `graphs_<sim>_<cov>/`.
#'
#' @param path.graphs Directory with the pieces, `graphs_<sim>_<cov>/`.
#' @param fam ID of the family.
#'
#' @return A data frame of the nestedness table of the family, or NULL if there is no piece.
#'
#' @author Anna A. Igolkina
#' @export
readFamilyGraph <- function(path.graphs, fam){

  file.g = file.path(path.graphs, paste0('fam_', fam, '.txt'))
  if(!file.exists(file.g)) return(NULL)

  # Names of SVs contain "|", the separator is given explicitly
  g = utils::read.table(file.g, sep = '\t', header = TRUE,
                        stringsAsFactors = FALSE, quote = '', comment.char = '')
  return(g)
}

#' Bring the sequences of a component to one strand
#'
#' @param seqs.names.comp Names of the members of the component.
#' @param seqs Named vector of sequences.
#' @param nestedness Table of the similarity search; may be `NULL` when
#' `path.graphs` and `family` are given.
#' @param path.graphs Directory with the per-family pieces of the nestedness
#' table, `graphs_<sim>_<cov>/`, written by `sv_03b_family_graphs.R`. Reading the
#' piece instead of the whole table is what makes the difference: the table of a
#' single project holds millions of rows, and it used to be read once per family.
#' @param family Identifier of the family, for the name of the file.
#' @param use.graph Keep only the pairs that survived the cleaning of the graph;
#' the orientation is then propagated along the edges of the final graph.
#'
#' @export
getComponentSequences <- function(seqs.names.comp, 
                                  seqs, 
                                  nestedness = NULL,
                                  path.graphs = NULL,
                                  family = NULL,
                                  use.graph = TRUE){
  
  seqs.names.comp = seqs.names.comp[seqs.names.comp %in% names(seqs)]
  if(length(seqs.names.comp) == 0){
    stop('Names of sequences (seqs.names.comp) were not found among the provided sequences (seqs).') 
  }

  if(is.null(nestedness)){
    if(is.null(path.graphs) || is.null(family)){
      stop('Either nestedness, or path.graphs together with family, should be provided')
    }
    nestedness = readFamilyGraph(path.graphs, family)
    if(is.null(nestedness)) stop(paste0('No piece of the nestedness table of the family ', family, ' in ', path.graphs))
  }

  if(use.graph && all(c('in.graph', 'in.graph.rev') %in% colnames(nestedness))){
    keep = nestedness$in.graph | nestedness$in.graph.rev
    if(sum(keep) > 0) nestedness = nestedness[keep, , drop = FALSE]
  }
  
  # Nestedness for the component
  nest.target = nestedness[(nestedness$name.query %in% seqs.names.comp) & (nestedness$name.target %in% seqs.names.comp),]
  
  # Get remained names
  seqs.names.comp = unique(c(nest.target$name.query, nest.target$name.target))
  if(length(seqs.names.comp) == 0){
    stop('Names of sequences (seqs.names.comp) were not found in nestedness matrix (nestedness).') 
  }
  
  # Get sequences and Lengths
  seqs.target = seqs[seqs.names.comp]
  seqs.target.len = as.numeric(parseStrings(seqs.names.comp, 2))
  
  # Sorting by length
  seqs.target = seqs.target[order(-seqs.target.len)]
  seqs.names.comp = names(seqs.target)
  
  # Find orientations of sequences
  orientation.target = rep('.', length(seqs.target))
  names(orientation.target) = seqs.names.comp
  
  # Define the first orientation by the longest ORF in the first sequence.
  # Elements without ORFs (MITEs, SINEs) have no coding direction at all,
  # so the seed sequence is taken as it is.
  s = seqs[seqs.names.comp[1]]
  orf.res = orfFinder(s)
  orientation.target[1] = if(is.null(orf.res$pos)) '+' else orf.res$pos$strand[1]
  
  dir.seq = c('-', '+')
  
  n.dot = 0
  while (n.dot != sum(orientation.target == '.')) {
    n.dot = sum(orientation.target == '.')
    for(i in 1:(length(orientation.target))){
      if(orientation.target[i] == '.') next
      nest.tmp = data.frame(name = c(nest.target[nest.target$name.query == seqs.names.comp[i],]$name.target,
                                     nest.target[nest.target$name.target == seqs.names.comp[i],]$name.query),
                            strand = c(nest.target[nest.target$name.query == seqs.names.comp[i],]$strand,
                                       nest.target[nest.target$name.target == seqs.names.comp[i],]$strand),
                            coverage = c(nest.target[nest.target$name.query == seqs.names.comp[i],]$coverage.query,
                                         nest.target[nest.target$name.target == seqs.names.comp[i],]$coverage.target))
      
      nest.tmp = nest.tmp[order(-nest.tmp$coverage),]
      nest.tmp = nest.tmp[order(nest.tmp$name),]
      nest.tmp = nest.tmp[!duplicated(nest.tmp$name),]
      
      nest.tmp = nest.tmp[orientation.target[nest.tmp$name] == '.',]
      if(nrow(nest.tmp) == 0) next
      
      for(irow in 1:nrow(nest.tmp)){
        if(nest.tmp$strand[irow] == '+'){
          orientation.target[nest.tmp$name[irow]] = orientation.target[i]
        } else {
          orientation.target[nest.tmp$name[irow]] = setdiff(dir.seq, orientation.target[i])
        }
      }
      if(sum(orientation.target == '.') == 0) break
    }
  }
  
  if(sum(orientation.target == '.') > 0){
    stop('Not all of the sequences were oriended')
  }
  # 
  for(i in which(orientation.target == '-')){
    seqs.target[i] = revComplSeq(seqs.target[i])
  }
  
  # seqs.target.msa = unlist(lapply(seqs.target, function(s) paste0(s, collapse = '')))
  # seqs.target.msa <- DNAStringSet(seqs.target.msa)
  # alignment <- msa(seqs.target.msa)
  
  # Run the alignment
  
  return(seqs.target)
  
}

#' Keep Alignment Columns Present in Enough Sequences
#'
#' @param aln Alignment: character vector of aligned sequences, or a matrix.
#' @param min.presence.freq Minimal number of non-gap characters in a column to keep it.
#' @param show.echo Logical, print the number of removed sequences.
#'
#' @return The reduced alignment, of the same type as the input.
#' @export
reduceAlnFreq <- function(aln, 
                          min.presence.freq = 3,
                          show.echo = F){
  
  aln.str.flag = F
  
  # Input handling
  if(is.vector(aln) && is.character(aln)){
    aln <- aln2mx(aln)
    aln.str.flag = T
  }
  
  # If input is matrix, ensure correct type
  if(!is.matrix(aln)){
    stop("Input must be either a character vector of aligned sequences or a matrix.")
  }
  
  if(min.presence.freq > nrow(aln)) stop('Number of aligned sequences is less than min.gap.freq')
  
  nongap.freq = colSums(aln != '-')
  
  aln = aln[, nongap.freq >= min.presence.freq, drop=F]
  
  idx.removed = which(rowSums(aln != 0) == 0)
  if(length(idx.removed) > 0){
    if(show.echo) pokazAttention('The amount of removes sequences is', length(idx.removed))
    aln = aln[-idx.removed, , drop=F]
  }
  
  if(aln.str.flag){
    aln = mx2aln(aln)
  }
  
  return(aln)
  
}

#' Trim Poorly Aligned Flanks of an Alignment
#'
#' Keeps the alignment between the first and the last stretch of conserved columns.
#'
#' @param aln Alignment: character vector of aligned sequences, or a matrix.
#' @param freq.min.presence Minimal count of the major nucleotide in a conserved column.
#' @param prop.same Minimal share of the major nucleotide in a conserved column.
#' @param stretch.length Minimal number of consecutive conserved columns.
#' @param show.echo Logical, print the number of removed sequences.
#'
#' @return The trimmed alignment, of the same type as the input.
#' @export
reduceAlnFlank <- function(aln, 
                           freq.min.presence = 3,
                           prop.same = 0.9,
                           stretch.length = 5,
                           show.echo = F){
  
  aln.str.flag = F
  
  # Input handling
  if(is.vector(aln) && is.character(aln)){
    aln <- aln2mx(aln)
    aln.str.flag = T
  }
  
  # If input is matrix, ensure correct type
  if(!is.matrix(aln)){
    stop("Input must be either a character vector of aligned sequences or a matrix.")
  }
  
  if(freq.min.presence > nrow(aln)) stop('Number of aligned sequences is less than freq.min.presence')
  
  
  profile = mx2profile(aln)
  freq.max = colMax(profile)
  freq.cnt = colSums(profile)
  
  idx.fit = which( (freq.max >= freq.min.presence) & ((freq.max / freq.cnt) >= prop.same) )
  idx.fit.diff = diff(idx.fit)
  idx.fit.diff[idx.fit.diff != 1] = 0
  idx.stretch = findOnes(idx.fit.diff)
  idx.stretch$len = idx.stretch$end - idx.stretch$beg + 1
  idx.stretch = idx.stretch[idx.stretch$len >= stretch.length,,drop=F]
  
  idx.start = idx.fit[idx.stretch$beg[1]]
  idx.end = idx.fit[idx.stretch$end[nrow(idx.stretch)] + 1]
  
  
  # msaplot(aln[,1:(idx.start+4)])
  # msaplot(aln[,(idx.end - 4):ncol(aln)])
  
  aln = aln[, idx.start:idx.end, drop = F]
  
  idx.removed = which(rowSums(aln != 0) == 0)
  if(length(idx.removed) > 0){
    if(show.echo) pokazAttention('The amount of removes sequences is', length(idx.removed))
    aln = aln[-idx.removed, , drop=F]
  }
  
  if(aln.str.flag){
    aln = mx2aln(aln)
  }
  
  return(aln)
  
}

#' Edges of One Graph Component
#'
#' @param edges Two-column matrix of edges between SVs.
#' @param components Named vector of component numbers, names are SV names.
#' @param i.comp Number of the component.
#'
#' @return The edges with both ends in the component, or NULL if the component does not exist.
#' @export
getFmilyEdges <- function(edges, components, i.comp){
  sv.comp = names(components)[components == i.comp]
  if(length(sv.comp) == 0){
    pokazAttention('Component', i.comp, 'does not exist')
    return(NULL)
  }
  
  edges.comp = edges[(edges[,1] %in% sv.comp) & (edges[,2] %in% sv.comp),,drop=F]
  
  return(edges.comp)
  
}

scoreFlankCoverage <- function(s1, s2, n.cut, wsize = 15, nmatch = 12) {
  score.beg.1 <- max(dotcover(s1, s2[1:n.cut], 15, 12, strand = 1), 
                     dotcover(s1, s2[1:n.cut], 15, 12, strand = -1))
  score.end.1 <- max(dotcover(s1, s2[length(s2) - n.cut + (1:n.cut)], 15, 12, strand = 1),
                     dotcover(s1, s2[length(s2) - n.cut + (1:n.cut)], 15, 12, strand = -1))
  
  score.beg.2 <- max(dotcover(s2[1:n.cut], s1, 15, 12, strand = 1), 
                     dotcover(s2[1:n.cut], s1, 15, 12, strand = -1))
  score.end.2 <- max(dotcover(s2[length(s2) - n.cut + (1:n.cut)], s1, 15, 12, strand = 1),
                     dotcover(s2[length(s2) - n.cut + (1:n.cut)], s1, 15, 12, strand = -1))
  
  score.beg = max(score.beg.1, score.beg.2)  # min or max?
  score.end = max(score.end.1, score.end.2)  # min or max?
  
  score.tot <- max(score.beg, score.end)
  
  return(score.tot)
}


#' Flank scores from the covered spans of simsearch
#'
#' Replacement for \code{scoreFlankCoverage}, based on the output of
#' \code{simsearch -positions}. For every pair (child, parent) the covered span
#' of the parent is intersected with its first and last \code{n.cut} positions,
#' where \code{n.cut = min(flank.length, length.child, length.parent)}.
#' The score is the largest covered fraction of these two flanks.
#' Both orientations of every row are used, over several rows of the same pair
#' (strands, query-target and target-query hits) the maximum is taken.
#'
#' @param nestedness Output of \code{simsearch -positions}.
#' @param flank.length Maximal length of a flank.
#'
#' @return Named vector of scores, names are "child<TAB>parent".
#' @export
getFlankScores <- function(nestedness, flank.length = 200){
  
  cols.pos = c('beg.query', 'end.query', 'beg.target', 'end.target')
  if(!all(cols.pos %in% colnames(nestedness))){
    stop('No positions in the nestedness table, please run simsearch with -positions')
  }
  
  # Child - parent in both orientations
  pos = data.frame(child      = c(nestedness$name.query,    nestedness$name.target),
                   parent     = c(nestedness$name.target,   nestedness$name.query),
                   len.child  = c(nestedness$length.query,  nestedness$length.target),
                   len.parent = c(nestedness$length.target, nestedness$length.query),
                   beg        = c(nestedness$beg.target,    nestedness$beg.query),
                   end        = c(nestedness$end.target,    nestedness$end.query))
  
  score = scoreFlankSpan(pos$beg, pos$end, pos$len.child, pos$len.parent, flank.length)
  key = paste(pos$child, pos$parent, sep = '\t')
  
  flank.scores = tapply(score, key, max)
  
  return(flank.scores)
}


#' Covered fraction of the flanks of the parent
#'
#' The covered span of the parent, \code{beg..end}, is intersected with its first
#' and last \code{n.cut} positions, \code{n.cut = min(flank.length, len.child, len.parent)}.
#'
#' @param beg Start of the covered span in the parent.
#' @param end End of the covered span in the parent.
#' @param len.child Length of the child sequence.
#' @param len.parent Length of the parent sequence.
#' @param flank.length Maximal length of a flank, bp (default is 200).
#'
#' @return The largest covered fraction of the two flanks.
scoreFlankSpan <- function(beg, end, len.child, len.parent, flank.length = 200){
  
  n.cut = pmin(flank.length, len.child, len.parent)
  
  # Intersection of the covered span with the flanks of the parent
  ov.beg = pmax(0, pmin(end, n.cut) - pmax(beg, 1) + 1)
  ov.end = pmax(0, pmin(end, len.parent) - pmax(beg, len.parent - n.cut + 1) + 1)
  
  return(pmax(ov.beg, ov.end) / n.cut)
}


#' Generate Graph Edges from Nestedness Results, end-to-end only
#'
#' As \code{getGraphFromNestedness}, but an edge child -> parent is kept only
#' when the child lies at one of the ends of the parent: the span of the parent
#' covered by the child should start not further than \code{end.gap} from the
#' beginning of the parent, or stop not further than \code{end.gap} from its end.
#' A sequence which is only nested somewhere inside of another one (e.g. a mobile
#' element that jumped into it) gets no edge.
#' The check is done per row of the table, i.e. the coverage and the span are
#' taken from the same hit (same strand), and separately for every direction.
#'
#' @param nestedness Output of \code{simsearch -positions}.
#' @param cov.cutoff Coverage cutoff, 0-1 or 10-100 (interpreted as %).
#' @param end.gap Maximal distance, bp, from the covered span to the nearest
#' end of the parent.
#'
#' @return A two-column matrix of unique edges.
#' @export
getGraphFromNestednessEnds <- function(nestedness,
                                       cov.cutoff,
                                       end.gap = 100){
  
  cols.pos = c('beg.query', 'end.query', 'beg.target', 'end.target')
  if(!all(cols.pos %in% colnames(nestedness))){
    stop('No positions in the nestedness table, please run simsearch with -positions')
  }
  
  cov.cutoff <- normalizeCovCutoff(cov.cutoff)
  
  # query is the child, target is the parent
  gap.1.to.2 = pmin(nestedness$beg.target - 1, nestedness$length.target - nestedness$end.target)
  idx.1.to.2 = (nestedness$coverage.query >= cov.cutoff) & 
    (nestedness$length.target / nestedness$length.query >= cov.cutoff) &
    (gap.1.to.2 <= end.gap)
  edges = cbind(nestedness$name.query[idx.1.to.2], nestedness$name.target[idx.1.to.2])
  
  # target is the child, query is the parent
  gap.2.to.1 = pmin(nestedness$beg.query - 1, nestedness$length.query - nestedness$end.query)
  idx.2.to.1 = (nestedness$coverage.target >= cov.cutoff) & 
    (nestedness$length.query / nestedness$length.target >= cov.cutoff) &
    (gap.2.to.1 <= end.gap)
  edges = rbind(edges, cbind(nestedness$name.target[idx.2.to.1], nestedness$name.query[idx.2.to.1]))
  
  edges = unique(edges)
  
  return(edges)
}


#' End-to-end scores of the pairs, from the covered spans of simsearch
#'
#' The same rule as in \code{getGraphFromNestednessEnds}, in the form which
#' \code{solveForkNodes} and \code{solveUmbrellaNodes} take as \code{flank.scores}:
#' 1 when the covered span of the parent is not further than \code{end.gap} from
#' one of its ends, 0 otherwise. Over several rows of the same pair the maximum
#' is taken.
#'
#' @param nestedness Output of \code{simsearch -positions}.
#' @param end.gap Maximal distance, bp, from the covered span to the nearest
#' end of the parent.
#'
#' @return Named vector of scores, names are "child<TAB>parent".
#' @export
getEndScores <- function(nestedness, end.gap = 100){
  
  cols.pos = c('beg.query', 'end.query', 'beg.target', 'end.target')
  if(!all(cols.pos %in% colnames(nestedness))){
    stop('No positions in the nestedness table, please run simsearch with -positions')
  }
  
  # Child - parent in both orientations
  gap = c(pmin(nestedness$beg.target - 1, nestedness$length.target - nestedness$end.target),
          pmin(nestedness$beg.query - 1,  nestedness$length.query - nestedness$end.query))
  key = c(paste(nestedness$name.query,  nestedness$name.target, sep = '\t'),
          paste(nestedness$name.target, nestedness$name.query,  sep = '\t'))
  
  return(tapply((gap <= end.gap) * 1, key, max))
}



#' Paths to the SVs of a Project
#'
#' This function gives the directories of the SVs in a project, by the same rule
#' as features: `sv/` for the pan alignment and `sv_<aln.type>/` for the others.
#'
#' @param path.project Path to the project.
#' @param aln.type Type of the alignment, as -aln_type of features (default is 'pan').
#'
#' @return A list with `sv`, the directory of the results, and `inter`,
#' the directory of the intermediate files.
#'
#' @author Anna A. Igolkina
#' @export
getSvPaths <- function(path.project, aln.type = 'pan'){

  sv.suff = if((aln.type == '') || (aln.type == 'pan')) '' else paste0('_', aln.type)
  path.sv = file.path(path.project, 'features', paste0('sv', sv.suff))
  path.inter = file.path(path.project, '.intermediate', paste0('sv', sv.suff))

  return(list(sv = path.sv, inter = path.inter))
}


#' Read the Graph of SV Families
#'
#' This function reads the graph of SVs and the families, built by sv_03,
#' from a project.
#'
#' @param path.project Path to the project.
#' @param aln.type Type of the alignment, as -aln_type of features (default is 'pan').
#' @param sim.cov Similarity and coverage of the families (default is '85_85').
#'
#' @return A list with `edges`, a two-column matrix of edges (child -> parent),
#' and `sv.fam`, a two-column matrix of the names of the SVs and their families.
#'
#' @author Anna A. Igolkina
#' @export
readGraph <- function(path.project, aln.type = 'pan', sim.cov = '85_85'){

  path.sv = getSvPaths(path.project, aln.type)$sv

  # RDS is read much faster; the text files are for the projects without it
  readOne <- function(name){
    file.rds = file.path(path.sv, paste0(name, '.rds'))
    if(file.exists(file.rds)) return(readRDS(file.rds))
    file.txt = file.path(path.sv, paste0(name, '.txt'))
    if(!file.exists(file.txt)) stop(paste('No file:', file.txt))
    # Names of SVs contain "|", the separator is given explicitly
    x = read.table(file.txt, sep = '\t', header = F, quote = '', comment.char = '',
                   colClasses = 'character')
    return(as.matrix(x))
  }

  edges = readOne(paste0('edges_families_', sim.cov))
  edges = unname(as.matrix(edges[,1:2]))

  sv.fam = readOne(paste0('sv_families_', sim.cov))
  if(is.null(dim(sv.fam))) sv.fam = cbind(names(sv.fam), sv.fam)
  sv.fam = unname(as.matrix(sv.fam[,1:2]))

  return(list(edges = edges, sv.fam = sv.fam))
}


#' Slice of the Graph of SVs
#'
#' This function keeps a part of the graph: either the SVs `sv.keep`, or the families
#' `fam.keep`. Only one of them should be given. With `with.fam = T`, the families
#' of `sv.keep` are taken entirely. With `remove = T`, the chosen SVs are removed
#' from the graph instead of being kept.
#'
#' @param edges A two-column matrix of edges of the graph (child -> parent).
#' @param sv.keep Names of the SVs.
#' @param fam.keep IDs of the families.
#' @param sv.fam A two-column matrix: names of the SVs and their families; required
#' for `fam.keep` and for `with.fam = T`.
#' @param with.fam Whether to take the whole families of `sv.keep` (default is FALSE).
#' @param remove Whether to remove the chosen SVs instead of keeping them (default is FALSE).
#'
#' @return A two-column matrix of edges between the remaining SVs.
#'
#' @author Anna A. Igolkina
#' @export
getGraphSlice <- function(edges, sv.keep = NULL, fam.keep = NULL, sv.fam = NULL,
                          with.fam = F, remove = F){

  if(is.null(sv.keep) == is.null(fam.keep)) stop('Provide either sv.keep or fam.keep')
  if((!is.null(fam.keep) || with.fam) && is.null(sv.fam)) stop('sv.fam is needed for fam.keep and with.fam')

  if(!is.null(sv.keep) && with.fam){
    fam.keep = unique(sv.fam[sv.fam[,1] %in% sv.keep, 2])
  }
  if(!is.null(fam.keep)){
    sv.keep = sv.fam[sv.fam[,2] %in% fam.keep, 1]
  }

  if(remove){
    edges = edges[!(edges[,1] %in% sv.keep) & !(edges[,2] %in% sv.keep),,drop=F]
  } else {
    edges = edges[(edges[,1] %in% sv.keep) & (edges[,2] %in% sv.keep),,drop=F]
  }
  return(edges)
}


#' Neighbourhood of SVs in the Graph
#'
#' This function cuts the subgraph around `sv`: the SVs connected with `sv` by at most
#' `order` edges - the SVs nested into them, the SVs they are nested into, or both -
#' and all edges between these SVs.
#'
#' @param edges A two-column matrix of edges of the graph (child -> parent).
#' @param sv Names of the SVs.
#' @param order Number of steps from `sv` (default is 1).
#' @param mode Direction of the steps: 'all', 'nested' or 'host' (default is 'all').
#'
#' @return A two-column matrix of edges of the subgraph.
#'
#' @author Anna A. Igolkina
#' @export
getGraphAround <- function(edges, sv, order = 1, mode = 'all'){

  if(!(mode %in% c('all', 'nested', 'host'))) stop(paste('Invalid mode:', mode))

  sv.keep = unique(sv)
  sv.front = sv.keep
  for(i.step in seq_len(order)){
    sv.next = c()
    # child -> parent: the hosts are in the second column, the nested SVs - in the first
    if(mode %in% c('all', 'host'))   sv.next = c(sv.next, edges[edges[,1] %in% sv.front, 2])
    if(mode %in% c('all', 'nested')) sv.next = c(sv.next, edges[edges[,2] %in% sv.front, 1])
    sv.front = setdiff(unique(sv.next), sv.keep)
    if(length(sv.front) == 0) break
    sv.keep = c(sv.keep, sv.front)
  }

  edges = edges[(edges[,1] %in% sv.keep) & (edges[,2] %in% sv.keep),,drop=F]
  return(edges)
}


#' Plot of the Graph of SVs
#'
#' This function draws the graph of SVs, colored by the length of SVs. The length
#' is taken from the name of the SV, after "|". If `sv.fam` is given, the families
#' are labeled.
#'
#' @param edges A two-column matrix of edges of the graph (child -> parent).
#' @param sv.fam A two-column matrix: names of the SVs and their families (default is NULL).
#'
#' @return A ggplot2 object.
#'
#' @author Anna A. Igolkina
#' @export
graphplot <- function(edges, sv.fam = NULL){

  if(nrow(edges) == 0) stop('Edge matrix is empty')

  g = igraph::graph_from_edgelist(as.matrix(edges[,1:2]), directed = T)
  set.seed(239)
  xy = igraph::layout_with_fr(g)

  nodes = data.frame(name = igraph::V(g)$name, x = xy[,1], y = xy[,2])
  nodes$len = as.numeric(sub('.*\\|', '', nodes$name))

  id1 = match(edges[,1], nodes$name)
  id2 = match(edges[,2], nodes$name)
  df.edges = data.frame(x = nodes$x[id1], y = nodes$y[id1],
                        xend = nodes$x[id2], yend = nodes$y[id2])

  p = ggplot() +
    geom_segment(data = df.edges, aes(x = x, y = y, xend = xend, yend = yend),
                 color = 'grey70', linewidth = 0.2, alpha = 0.5) +
    geom_point(data = nodes, aes(x = x, y = y, color = len), size = 1.5) +
    scale_color_viridis_c(name = 'Length') +
    theme_void()

  # One label per family, in the centre of its SVs
  if(!is.null(sv.fam)){
    nodes$fam = sv.fam[match(nodes$name, sv.fam[,1]), 2]
    nodes = nodes[!is.na(nodes$fam),,drop=F]
    df.fam = data.frame(fam = unique(nodes$fam))
    df.fam$x = tapply(nodes$x, nodes$fam, mean)[as.character(df.fam$fam)]
    df.fam$y = tapply(nodes$y, nodes$fam, mean)[as.character(df.fam$fam)]
    p = p + geom_text(data = df.fam, aes(x = x, y = y, label = fam), size = 4, fontface = 'bold')
  }

  return(p)
}
