library(ape)
library(diversitree)
library(igraph)
library(expm)
source('~/Desktop/new simulation scheme.R', chdir = TRUE)
source('/Volumes/LaCie/diversitree-2.new/R/model-prosse-speciation.R', chdir = TRUE)

#simulation
set.seed(1)

n.trees <-100
b <- 0.3
mu <- 0.05
lambda <- 0.3
u <- v <- 0.01
max.taxa <- 100

#trees <- vector("list",n.trees)
nspecies <- rep(NA,n.trees)
prop <- rep(NA,n.trees)
for (i in 1:n.trees) {
	tree <- try(simulate_tree(b, mu, lambda, u, v, max.taxa),silent=T)
	while(inherits(tree,"try-error") || is.null(tree) || length(unique(tree$tree$species)) <3 || length(unique(tree$tree$species))>80) {
		tree <- try(simulate_tree(b, mu, lambda, u, v, max.taxa),silent=T)
	}
  # trees[[i]] <- tree
  nspecies[i] <- tree$n.species
  prop[i] <- tree$prop 
   print(i)
}

library(phytools)
library(pROC)
library(deSolve)
#calculate likelihood ratio
LR.spec <- LR.non <- LK.spec.spec <- LK.spec.non <- LK.non.spec <- LK.non.non <- fit.lambda <- fit.converge <- rep(NA,n.trees)
for (i in 1:n.trees) {
	tree <- trees[[i]]$tree
	
	#speciation genes
	genotype <- trees[[i]]$spec_genotype
		#calculate likelihood under speciation model
		lik <- make.prosse.speciation(tree,genotype)
		p <- starting.point.prosse.speciation(tree)
		fit.spec <- find.mle(lik,p,lower=rep(0,5))
		loglik.spec <- fit.spec$lnLik
		LK.spec.spec[i] <- loglik.spec
		
		#calculate likelihood under independent model
		lik <- make.prosse(tree)
		p <- starting.point.prosse(tree)
		loglik.non <- find.mle(lik,p)$lnLik
		if (inherits(try(fitMk(tree,genotype,model="ER",pi="estimated"),silent=T),"try-error")) {next}
		loglik.non <- loglik.non + fitMk(tree,genotype,model="ER",pi="estimated")$logLik
		LK.spec.non[i] <- loglik.non
		
		#calculate LR
		LR.spec[i] <- loglik.spec-loglik.non

	#non_speciation genes
	genotype <- trees[[i]]$non_genotype
		#calculate likelihood under speciation model
		lik <- make.prosse.speciation(tree,genotype)
		p <- starting.point.prosse.speciation(tree)
		if (inherits(try(lik(p),silent=T),"try-error")) {next}
		fit.spec <- find.mle(lik,p,lower=rep(0,5))
		loglik.spec <- fit.spec$lnLik
		LK.non.spec[i] <- loglik.spec
		fit.lambda[i] <- fit.spec$par[3]
		fit.converge[i] <- fit.spec$convergence
		
		#calculate likelihood under independent model
		lik <- make.prosse(tree)
		p <- starting.point.prosse(tree)
		loglik.non <- find.mle(lik,p)$lnLik
		if (inherits(try(fitMk(tree,genotype,model="ER",pi="estimated"),silent=T),"try-error")) {next}
		loglik.non <- loglik.non + fitMk(tree,genotype,model="ER",pi="estimated")$logLik
		LK.non.non[i] <- loglik.non
		
		#calculate LR
		LR.non[i] <- loglik.spec-loglik.non
	}

#plot ROC
labels <- c(rep(1L, n.trees), rep(0L, n.trees))
scores  <- c(LR.spec, LR.non)
scores01 <- scores
roc_obj <- pROC::roc(labels, scores01, quiet = TRUE)
au <- pROC::auc(roc_obj)
plot(roc_obj,cex.axis=1.5,cex.lab=1.5)
load("~/Desktop/lambda02scores")
scores02 <- scores
roc_obj <- pROC::roc(labels, scores02, quiet = TRUE)
au <- pROC::auc(roc_obj)
plot(roc_obj,add=TRUE,col="red")
load("~/Desktop/lambda03scores")
scores03 <- scores
roc_obj <- pROC::roc(labels, scores03, quiet = TRUE)
au <- pROC::auc(roc_obj)
plot(roc_obj,add=TRUE,col="blue")
legend(0.9,0.2,legend=c(expression(paste(lambda,"=0.1","; AUC=0.96", "; 21% speciation by DMI genes")),expression(paste(lambda,"=0.2","; AUC=0.82", "; 14% speciation by DMI genes")),expression(paste(lambda,"=0.3","; AUC=0.76", "; 11% Speciation by DMI genes"))),col=c("black","red","blue"),lty=1,cex=1.1)

#plot fit.lambda
fit.lambda01 <- fit.lambda
load("~/Desktop/lambda02")
fit.lambda02 <- fit.lambda
load("~/Desktop/lambda03")
fit.lambda03 <- fit.lambda
x <- c(rep(1,n.trees),rep(2,n.trees),rep(3,n.trees))
boxplot(c(fit.lambda01,fit.lambda02,fit.lambda03)~x,xaxt="n",ylab="Maximum Likelihood Estimation","xlab"=NULL,cex.lab=1.5,cex.axis=1.5)
points(x=1,y=0.1,col="black",pch=8,cex=1.5)
points(x=2,y=0.2,col="black",pch=8,cex=1.5)
points(x=3,y=0.3,col="black",pch=8,cex=1.5)
axis(side=1,at=c(1,2,3),labels=c(expression(paste(lambda,"=0.1")),expression(paste(lambda,"=0.2")),expression(paste(lambda,"=0.3"))),cex.axis=1.5)

LR.spec01 <- LR.spec
LR.non01 <- LR.non
load("~/Desktop/LR02")
LR.spec02 <- LR.spec
LR.non02 <- LR.non
load("~/Desktop/LR03")
LR.spec03 <- LR.spec
LR.non03 <- LR.non
x <- c(rep(1,n.trees),rep(2,n.trees),rep(3,n.trees),rep(4,n.trees),rep(5,n.trees),rep(6,n.trees))
boxplot(c(LR.spec01,LR.non01,LR.spec02,LR.non02,LR.spec03,LR.non03)~x,xaxt="n",ylab="Likelihood ratio","xlab"=NULL,cex.lab=1.5,cex.axis=1.5,col=c("red","grey","red","grey","red","grey"))
axis(side=1,at=c(1.5,3.5,5.5),labels=c(expression(paste(lambda,"=0.1")),expression(paste(lambda,"=0.2")),expression(paste(lambda,"=0.3"))),cex.axis=1.5)
legend(0.4,-20,legend=c("DMI genes","Independent genes"),col=c("red","grey"),pch=15,cex=1.1)
