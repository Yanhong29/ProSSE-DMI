## ProSSE-Speciation model implementation
## R state（with DMI), r state (without DMI), I state（incipient）

source("~/Desktop/rcode/model-prosse.R")
library(castor)

## 1. make.prosse.speciation
make.prosse.speciation <- function(tree, genotype) {
  cache <- make.cache.prosse.speciation(tree)
  
  all.branches <- make.all.branches.prosse.speciation(cache, genotype)
  
  rootfunc <- function(res, pars, t = max(cache$depth), condition.surv) {
    D <- res$vals$D[c("r_AB","r_Ab","r_aB","r","R"),]    
    lq <- res$lq          
    d.root  <- colSums(D)      ###where is the prior for root genotype?
    e.root <- res$vals$E
    
    if ( condition.surv ) { #condition the likelihood on that the survivial of the root
      b <- pars[1]
      func <- function (t,y,pars) {
        b <- pars[1]
        mu <- pars[2]
        lambda <- pars[3]
        Ei <- y[1]
        Er <- y[2]
        list(c(-(b+mu)*Ei + b*Ei*Ei + mu,
               -(b+mu+lambda)*Er + b*Er*Er + mu + lambda * Ei))
      }
      #integrate the extinction probability along the root branch
      er.root <- ode(y=c(0,1),times=c(0,t),func=func,pars)[2,2]
      d.root <- d.root / (b * (1 - e.root) * (1 - er.root))
    }
    u <- pars[4]
    v <- pars[5]
    Q <- matrix(c(-(u+v),u,v,u,-u,0,v,0,-v),nrow=3)
    root.p <- castor:::get_stationary_distribution(Q)
    #root.p <- diversitree:::root.p.calc(d.root, pars, root, root.f, root.equi)
    loglik <- log(sum(root.p * d.root)) + sum(lq)
    
    loglik
  }
  
  ll <- function(pars, condition.surv=T) {
    ans <- all.branches(pars)
    rootfunc(ans, pars, max(cache$depth), condition.surv)
  }
  class(ll) <- c("prosse.speciation", "dtlik", "function")
  ll
}

## 2. 
make.info.prosse.speciation <- function(phy) {
  list(name = "prosse.speciation",
       np = 5L, 
       argnames = default.argnames.prosse.speciation(),
       ny = 19L,  # 状态向量维度：E, Dr_AB, Dr_Ab, Dr_aB, Dr, DR, DI
       k = NA,
       idx.e = NA,
       idx.d = NA,
       phy = phy,
       ml.default = "subplex",
       mcmc.lowerzero = TRUE)
}

default.argnames.prosse.speciation <- function() {
  c("b", "mu", "lambda", "u", "v") }


## 3. 
make.cache.prosse.speciation <- function(tree, genotype) {
  cache <- make.cache.tree.prosse(tree) 
  cache$info <- make.info.prosse.speciation(tree)
  cache
}

## 4.initial.tips
initial.tip.prosse.speciation <- function(cache, genotype) {
  group <- cache$group 
  n.tip <- cache$n.tip
  len   <- cache$len
  
  #for intraspecific lineages, D is represented by Dr_AB, Dr_Ab, Dr_aB, to reflect if tip has Ab or aB. If no tips have Ab or aB, then the MRCA of the species has DR=Dr_AB.
  STATES <- c("r_AB","r_Ab","r_aB","r","R","I")
  
  GENOTYPES <- c("AB","Ab","aB")
  if (any(is.element(c("CD","cD","Cd"),genotype[1]))) {
  	GENOTYPES <- c("CD","Cd","cD")
  }
  
  init <- function(group2, n.tip, len, genotype) {
    target <- group2[group2 <= n.tip]
    if (length(target) > 0) {
      t <- len[target]
      k <- length(target)
      
      genotype2 <-genotype[target]
      Ab <- is.element("Ab",genotype2)
      aB <- is.element("aB",genotype2)
      
      if (Ab && aB) {
      	stop("lineages of the same species have both Ab and aB")
      }
      
      genotype2 <- "r_AB"
      if (Ab && !aB) {
      	genotype2 <- "r_Ab"
      } else if (!Ab && aB) {
      	genotype2 <- "r_aB"
      }

      y <- vector("list", k)
      for (i in seq_len(k)) {
     	if (genotype2 == "r_AB" && k==1) {
      		ytmp <- matrix(0, nrow = 6, ncol = 3, dimnames = list(STATES,GENOTYPES))
        	ytmp["R",GENOTYPES[1]] <- 1
        } else {
        	ytmp <- matrix(0, nrow = 6, ncol = 3, dimnames = list(STATES,GENOTYPES))
        	ytmp[genotype2,genotype[target[i]]] <- 1
        }
        y[[i]] <- list(E=0, D=ytmp)
      }

      list(y = y, target = target, t = t)
     }
  }
  
  lapply(group, init, n.tip, len, genotype)
}



## 5. initial.conditions.prosse.speciation
initial.conditions.prosse.speciation <- function(init, pars, t, star=1) {
  b <- pars[1]
  if (!is.finite(b) || b <= 0) stop("initial.conditions.prosse(): invalid b")
  
  D <- D1 <- init[[1]]$D
  D2 <- init[[2]]$D
  
  E <- init[[1]]$E
  
  if (star==2 && any(D["r_AB",]!=0)) {
  		D["R",] <- b * D1["r_AB",] * D2["r_AB",]
  		D["r_AB",] <- 0
  } else {
  
  D["r_AB",] <- b * D1["r_AB",] * D2["r_AB",] + b * D1["r_AB",] * D2["r_AB",] + b * D1["r_AB",] * D2["I",] + b * D1["I",] * D2["r_AB",]
  D["r_Ab",] <- b * D1["r_Ab",] * D2["r_Ab",] + b * D1["r_Ab",] * D2["r_Ab",] + b * D1["r_Ab",] * D2["I",] + b * D1["I",] * D2["r_Ab",]
  D["r_aB",] <- b * D1["r_aB",] * D2["r_aB",] + b * D1["r_aB",] * D2["r_aB",] + b * D1["r_aB",] * D2["I",] + b * D1["I",] * D2["r_aB",]

  D["I",]    <- b * D1["I",]    * D2["I",]
  D["r",]    <- b * D1["r",]    * D2["I",] + b * D1["I",] * D2["r",] +
    b * D1["r_aB",] * D2["r_Ab",] + b * D1["r_Ab",] * D2["r_aB",]
  D["R",]    <- b * D1["I",]    * D2["R",] + b * D1["R",] * D2["I",]
  }
  
  list (E=E,D=D)
}

## 6. 
make.all.branches.prosse.speciation <- function(cache, genotype) {

  branches <- function(y, len, pars, t0, star=1) {
    b <- pars[1]
    mu <- pars[2]
    lambda <- pars[3]
    u <- pars[4]
    v <- pars[5]
    
    Q <- matrix(c(-(u+v),u,v,u,-u,0,v,0,-v),nrow=3)
    
    r <- b - mu
    z <- exp(len * r)
    zl <- exp(- len * lambda)
    E <- y$E
    
    A <- expm(Q * len) * (zl * z * r * r) / (z * b - mu + (1-z) * b * E)^2
    E <- (mu + z*(E - 1)*mu - b*E) / (mu + z*(E - 1)*b - b*E)
        
    D <- y$D
    
    if (any(D["r_AB",]!=0)) {D["r_AB",] <- D["r_AB",] %*% A}
   	if (any(D["r_Ab",]!=0)) {D["r_Ab",] <- D["r_Ab",] %*% A}
    if (any(D["r_aB",]!=0)) {D["r_aB",] <- D["r_aB",] %*% A}    
    if (any(D["r",]!=0)) {D["r",] <- D["r",] %*% A} 
    
    if (star==2) {
	DR <- D["R",]
    D["R",] <- DR %*% (A /zl) + (1/zl - 1) * (D["r_Ab",] + D["r_aB",] + D["r",])
	D["I",] <- D["R",] + (D["I",]-DR) %*%A
	}

    s <- sum(D)
    lq <- 0
    
    if (!is.finite(s) || s <= 0) {
      stop("branches(): sum(D_parent) invalid")
    }
    
    if (s < 1e-10) {
      lq <- log(s)
      D <- D / s
    }
    
    y <- list(E=E, D=D)
    list(lq=lq, y=y)
  }
  
  function (pars) {
    cache$IC <- initial.tip.prosse.speciation(cache, genotype)
    all.branches.matrix.prosse.speciation(pars, cache, initial.conditions.prosse.speciation, branches)
  }
}
## ====7. all.branches.matrix.prosse.speciation: 核心递归计算函数=====
all.branches.matrix.prosse.speciation <- function(pars, cache, initial.conditions, branches) {

	len <- cache$len #branch length
  	depth <- cache$depth #branch starting time
  	children <- cache$children #children of each node
  	order <- cache$order #parent of each node
  	root <- cache$root #root label
	group <- cache$group #list of clades
	stars <- cache$stars #indicator for which ODE to use
	
  	n <- length(len)
  	lq <- rep(0, n)  #this is the log of DI+DR after the calculation on each branch. It is used to standardize DI and DR to avoid rounding error due to extremely small likelihood value
 	n.tip <- cache$n.tip

  	IC <- cache$IC #initial tip states
  	branch.base <- vector("list", n)
	
	#start from each clade
    for ( x in 1:length(IC) ) {
        idx <- IC[[x]]$target #tip index in each clade
        if (length(idx)==1) { #for clade with single tip
        	ans <- branches(IC[[x]]$y[[1]], IC[[x]]$t, pars, 0, star=2)
        	lq[idx] <- ans$lq
        	branch.base[[idx]] <- ans$y
        } else if (length(idx)>1){ #for clade more than one tip
        	idx2 <- group[[x]]
        	idx2 <- idx2[idx2>n.tip]
        	#calculate along tip branch
        	for (j in 1:length(idx)) { 
        		ans <- branches(IC[[x]]$y[[j]], IC[[x]]$t[j], pars, 0) #use the ODE for DI*, so star=1
         		lq[idx[j]] <- ans$lq
        		branch.base[[idx[j]]] <- ans$y
        	}
        	#calculate along internal branch
         	for (j in idx2[-length(idx2)]) {
         		child <- children[j,]
         		self <- is.element(child,group[[x]]) #which child is the same species
         		sis <- child[!self]
         		self <- child[self]
         		if (length(sis)>0) {
         			branch.base[[sis]]$D["r",] <- 0
         			branch.base[[sis]]$D["R",] <- 0
         			if (any(branch.base[[self]]$D["r_Ab",]>0) && any(branch.base[[sis]]$D["r_Ab",]>0)) {
         				branch.base[[sis]]$D["r_Ab",] <- 0
         			}
         			if (any(branch.base[[self]]$D["r_aB",]>0) && any(branch.base[[sis]]$D["r_aB",]>0)) {
         				branch.base[[sis]]$D["r_aB",] <- 0
         			}
         		} #find children that leads to another species and set its DR=0
        		y.in <- initial.conditions(branch.base[children[j,]], pars, depth[j]) #calculate the boundary condition of the branch
        		if ( !all(is.finite(y.in$D)) )
      				stop("Bad initial conditions: calculation failure along branches?")
    			ans <- branches(y.in, len[j], pars, depth[j])
    			lq[j] <- ans$lq
    			branch.base[[j]] <- ans$y
        	}
        	#calculate the boundary conditions for the basal branch
        	j <- idx2[length(idx2)]
			child <- children[j,]
         	self <- is.element(child,group[[x]]) #which child is the same species
         	sis <- child[!self]
         	self <- child[self]
         	if (length(sis)>0) {
         		branch.base[[sis]]$D["r",] <- 0
         		branch.base[[sis]]$D["R",] <- 0
         		if (any(branch.base[[self]]$D["r_Ab",]>0) && any(branch.base[[sis]]$D["r_Ab",]>0)) {
         			branch.base[[sis]]$D["r_Ab",] <- 0
         		}
         		if (any(branch.base[[self]]$D["r_aB",]>0) && any(branch.base[[sis]]$D["r_aB",]>0)) {
         			branch.base[[sis]]$D["r_aB",] <- 0
         		}
         	} #find children that leads to another species and set its DR=0
        	y.in <- initial.conditions(branch.base[children[j,]], pars, depth[j], star=2)
        	if ( !all(is.finite(y.in$D)) )
      			stop("Bad initial conditions: calculation failure along branches?")
    		#calculate along the basal branch
    		if (j!=root) {
        		ans <- branches(y.in, len[j], pars, depth[j], star=2) #use the ODE for DI, so star=2
        		lq[j] <- ans$lq
        		branch.base[[j]] <- ans$y
        	}
        } else { #if the group is not a clade, but the branch linking a clade to another clade that it is nested in, then we need to calculate this branch first.
        	for (j in group[[x]]) {
        		y.in <- initial.conditions(branch.base[children[j,]], pars, depth[j])
        		if ( !all(is.finite(y.in$D)) )
      				stop("Bad initial conditions: calculation failure along branches?")
    			if (j!=root) {
    				ans <- branches(y.in, len[j], pars, depth[j], star=2)
    				lq[j] <- ans$lq
        			branch.base[[j]] <- ans$y
        		}
        	}
        }
    }

    for ( i in order ) {
    	if (i!=root) {
    	y.in <- initial.conditions(branch.base[children[i,]], pars, depth[i])
    	if ( !all(is.finite(y.in$D)) )
      		stop("Bad initial conditions: calculation failure along branches?")
    	ans <- branches(y.in, len[i], pars, depth[i], star=2)
    	lq[i] <- ans$lq
    	branch.base[[i]] <- ans$y
    	}
  	}
 	
  	y.in <- initial.conditions(branch.base[children[root,]], pars, depth[root])
  	ans <- branches(y.in, len[root], pars, depth[root], star=2)
    lq[root] <- ans$lq
    branch.base[[root]] <- ans$y
  	
  list(base=branch.base, lq=lq, vals=branch.base[[root]])

}

## 8. starting.point.prosse.speciation: 给出初始参数
starting.point.prosse.speciation <- function(tree, q.div=5, yule=FALSE) {
  pars.bd <- suppressWarnings(starting.point.bd(tree, yule))
  if  ( pars.bd[1] > pars.bd[2] )
    p <- c(pars.bd, pars.bd[1],rep((pars.bd[1] - pars.bd[2]) / q.div,2))
  else
    p <- c(pars.bd, pars.bd[1], rep(pars.bd[1] / q.div,2))
  names(p) <- default.argnames.prosse.speciation()
  p
}
