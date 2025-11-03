library(ape)
library(diversitree)
library(igraph)
library(expm)

pmatrix_from_Q <- function(Q, t) {
  if (t <= 0) return(diag(nrow(Q)))
  P <- expm(Q * t)
  # 数值稳定：把微小负数裁零，并按行归一化
  P[P < 0] <- 0
  rs <- rowSums(P)
  rs[rs == 0] <- 1
  sweep(P, 1, rs, "/")
}

# 从当前状态出发，用 P 的对应行一次性采样“子节点状态”
sample_end_state <- function(P, current_state, state_levels) {
  i <- match(current_state, state_levels)
  if (is.na(i)) stop("State not in levels: ", current_state)
  probs <- P[i, ]
  # 兜底归一化
  s <- sum(probs)
  if (!is.finite(s) || s <= 0) {
    probs <- rep(0, length(state_levels)); probs[i] <- 1
  } else {
    probs <- probs / s
  }
  sample(state_levels, size = 1, prob = probs)
}

# 简易缓存：同一 Q 类型 + 同一枝长 t，只算一次 P(t)
.make_P_cache <- function() new.env(parent = emptyenv())
Pcache_spec <- .make_P_cache()   # 对 AB/Ab/aB
Pcache_C    <- .make_P_cache()   # 对 2x2（C）
Pcache_D    <- .make_P_cache()   # 对 2x2（D）

get_P_cached <- function(cache_env, Q, t, key_prefix="") {
  key <- paste0(key_prefix, "_", sprintf("%.12f", t))
  P <- cache_env[[key]]
  if (is.null(P)) {
    P <- pmatrix_from_Q(Q, t)
    cache_env[[key]] <- P
  }
  P
}


simulate_tree <- function(
    b       = 0.3,
    mu           = 0.05,
    lambda = 0.1,
    u        = 0.01,
    v        = 0.01,
    max.taxa     = 100
) {
  
  # ---- Generate tree (with fallback) ----
  gen_tree_once <- function(b, mu, lambda, max.taxa) {
    t1 <- tryCatch(diversitree::tree.prosse(c(b, mu, lambda), max.taxa = max.taxa),
                   error = function(e) NULL)
    if (inherits(t1, "phylo") && !is.null(t1$edge) && nrow(t1$edge) > 0) return(t1)
  }
  tries <- 0
  repeat {
    tree <- gen_tree_once(b, mu, lambda, max.taxa); tries <- tries + 1
    if (inherits(tree, "phylo") && !is.null(tree$edge) && nrow(tree$edge) > 0) break
    if (tries >= 50) stop("Failed to generate a valid phylo tree after 50 tries.")
  }
  tree <- ape::reorder.phylo(tree, "cladewise")
  
  #for each species, find all monopheletic subtree that are sister clades
  species <- tree$species
  next.id <- max(species)
  tips <- tree$tip.label
  n.tip <- length(tips)
  edge <- tree$edge
  spec_genotype <- rep("AB",n.tip)
  names(spec_genotype) <- tips
  names(species) <- tips
  for (s in unique(tree$species) ) {
  	lineages <- tips[which(tree$species==s)]
  	if (length(lineages)>1) {
  	MRCA <- ape::getMRCA(tree,lineages)
  	sis <- edge[which(edge[,1]==MRCA),2]
  	tips1 <- intersect(caper::clade.members(sis[1],tree,tip.label=TRUE),lineages)
  	tips2 <- intersect(caper::clade.members(sis[2],tree,tip.label=TRUE),lineages)
	spec_genotype[tips1] <- "Ab"
	spec_genotype[tips2] <- "aB"
	species[tips1] <- next.id+1
	species[tips2] <- next.id+2
	next.id <- next.id+2
	}
  }
  n.species <- length(unique(species))-length(unique(tree$species))
  prop <- n.species/length(unique(tree$species))
  
  root <- n.tip + 1
  #simulate non-speciation gene
  C_levels <- c("C","c")
    D_levels <- c("D","d")
    
   Q_C <- matrix(c(-u,u,u,-u),nrow=2)
   rownames(Q_C) <- colnames(Q_C) <- C_levels
   Q_D <- matrix(c(-v,v,v,-v),nrow=2)
   rownames(Q_D) <- colnames(Q_D) <- D_levels
   
  
  # ---- Initialize node states ----
  N_all <- n.tip + tree$Nnode
  
    non_states_C <- rep(NA, N_all)  # C alleles
    non_states_D <- rep(NA, N_all)  # D alleles
    
    non_states_C[root] <- "C"  # C starts as wild-type
    non_states_D[root] <- "D"  # D starts as wild-type


  # ---- Traverse edges (改为：按 P(t)=expm(Q*t) 一次性抽样) ---
  
  for (e in seq_len(nrow(tree$edge))) {
    p   <- tree$edge[e, 1]
    ch  <- tree$edge[e, 2]
    bl  <- tree$edge.length[e]
    
      # ---- 非物种基因：C 与 D 各自 2x2，分别共用各自的 Q
      P_C <- get_P_cached(Pcache_C, Q_C, bl, key_prefix = "C")
      P_D <- get_P_cached(Pcache_D, Q_D, bl, key_prefix = "D")
      
      from_C <- non_states_C[p]
      from_D <- non_states_D[p]
      to_C <- sample_end_state(P_C, from_C, C_levels)
      to_D <- sample_end_state(P_D, from_D, D_levels)
      
      non_states_C[ch] <- to_C
      non_states_D[ch] <- to_D
  }
  non_genotype <- paste0(non_states_C[1:n.tip],non_states_D[1:n.tip])
  
  remove <- 0
  	if (length(unique(non_genotype))==1 || is.element("cd",non_genotype)) {
  		remove <- 1
  	}
  	for (s in unique(species)) {
  		genotype <- non_genotype[which(species==s)]
  		if (is.element("Cd",genotype) && is.element("cD",genotype)) {
  			remove <- 1
  	  	}
  	 }
  	 while (remove==1) {
  	 	for (e in seq_len(nrow(tree$edge))) {
    p   <- tree$edge[e, 1]
    ch  <- tree$edge[e, 2]
    bl  <- tree$edge.length[e]
    
      # ---- 非物种基因：C 与 D 各自 2x2，分别共用各自的 Q
      P_C <- get_P_cached(Pcache_C, Q_C, bl, key_prefix = "C")
      P_D <- get_P_cached(Pcache_D, Q_D, bl, key_prefix = "D")
      
      from_C <- non_states_C[p]
      from_D <- non_states_D[p]
      to_C <- sample_end_state(P_C, from_C, C_levels)
      to_D <- sample_end_state(P_D, from_D, D_levels)
      
      non_states_C[ch] <- to_C
      non_states_D[ch] <- to_D
  }
  non_genotype <- paste0(non_states_C[1:n.tip],non_states_D[1:n.tip])
  remove <- 0
  	if (length(unique(non_genotype))==1 || is.element("cd",non_genotype)) {
  		remove <- 1
  	}
  	for (s in unique(species)) {
  		genotype <- non_genotype[which(species==s)]
  		if (is.element("Cd",genotype) && is.element("cD",genotype)) {
  			remove <- 1
  	  	}
  	 }
  	 }
	names(non_genotype) <- tips
	tree$species <- species
	
	result <- list(
    tree              = tree,
    spec_genotype       = spec_genotype,
    non_genotype       = non_genotype,
    n.species = n.species,
    prop = prop
  )
  
  result
}

	
	

  	  
  

