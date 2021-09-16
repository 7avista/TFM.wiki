
## packages needed:
library(DiscriMiner)
library(lattice)

###############################################################################################################################################
####################################################      MAIN FUNCTION      ##################################################################

# Arguments (included in plsDA function within DiscriMiner package)
# variables: 	matrix or data frame with explanatory variables
# group: 		vector or factor with group memberships
# validation:	type of validation, either NULL or "learntest". Default NULL
# learn:		optional vector of indices for a learn-set. Only used when validation="learntest". Default NULL
# test:		optional vector of indices for a test-set. Only used when validation="learntest". Default NULL

# Arguments (added to plsDA function)
# tol:	 tolerance value based on maximum change of cumulative R-squared coefficient for each additional PLS component. Default tol=0.001
# nperm:	 number of permutations to compute the PLD-DA p-value based on R2 magnitude. Default nperm=400
# refinment: logical indicating whether a refined model, based on filtering out variables with low VIP values
# vip:	 Variance Importance in Projection threshole value when a refinement precess is considered. Default vip=1.2


# Value
# plsDAres returns a list that contains the following components
# R2Matrix:					matrix of R-squared coefficients for models with 1, ? ,n components
# components:				matrix of PLS-DA components
# p-val:					p value derived from a permutation procedure based on R-squared criteria 
# R2PermutationVector:			vector of R-squared coefficients corresponding to each permutation step
# R2RefinedMatrix:			matrix of PLS-DA components if a refined model is considered
# componentsRefinedModel:		matrix of PLS-DA components if a refined model is considered
# p-valRefined:				p value derived from a permutation procedure based on R-squared criteria if a refined model is considered. See details 
# R2RefinedPermutationVector:		vector of R-squared coefficients corresponding to each permutation step if a refined model is considered
# p-valRefinedFixed:			p value derived from a permutation procedure based on R-squared criteria if a refined model is considered. See details
# R2RefinedFixedPermutationVector:	vector of R-squared coefficients corresponding to each permutation step if a refined model is considered

# Details
# When a refined model is considered, significance is evaluated under two different concepts: The first approach, p-valRefined and R2RefinedPermutationVector,
# evaluates the robustness of the whole procedure, which consists in: 1) randomize the class labels of the individuals, 2) perform a PLS-DA analysis, 
# and 3) conduct a PLS-DA analysis including best VIP-based variables. The second approach, p-valRefinedFixed and R2RefinedFixedPermutationVector, evaluates
# whether the best VIP-based variables are only useful for discriminating the target groups. The latter procedure constructs nperm datasets, with the best 
# VIP-based variables, by randomly reassigning class labels at each individual and further performing PLS-DA on the new randomized data sets.


plsDAres <- function(variables, group, validation = NULL, learn = NULL, test = NULL, tol = 0.001, nperm = 400, refinment = FALSE, vip = 1.2 ){

	# Auxiliar data containing variable names and numeric ID per variable
	dataVariables <- data.frame( variable = colnames(variables), id = c(1:dim(variables)[2]))

	# PLS-DA model
	model.plsDA <- plsDA(variables, group, validation, learn, test, autosel=T)

	# R-squared coefficents (number of components are selected based on cumulative R-squared coefficient changes)
	if(model.plsDA$R2[dim(model.plsDA$R2)[1],3] < tol){
		a <- which(model.plsDA$R2[,3] < tol)
		if(a[1] > 1){ R2.mat <- model.plsDA$R2[1:(a[1]-1),] }
		if(a[1] == 1){ R2.mat <- model.plsDA$R2[1,] }
	}
	if(model.plsDA$R2[dim(model.plsDA$R2)[1],3] >= tol){
		R2.mat <- model.plsDA$R2
	}

	# model-based p-value (permutation analysis)
	R2.perm <- R2PermutationVector(variables, group, validation, learn, test, tol, nperm)
	if(is.matrix(R2.mat)){
	  p.val <- sum((R2.mat[dim(R2.mat)[1],4]) <= R2.perm, na.rm=TRUE)/sum(!is.na(R2.perm))
	} else {
	  p.val <- sum((R2.mat[4]) <=R2.perm)/sum(!is.na(R2.perm))
  }

	if(refinment == TRUE){

		# refine model based on VIPs
	  if( is.null(dim(R2.mat)) ){
	    vip.max <- model.plsDA$VIP[,1]
	  }else{ vip.max <- apply(model.plsDA$VIP[,1:dim(R2.mat)[1]], 1, max) }

	  dataVIP <- data.frame(variable = row.names(model.plsDA$VIP), VIP = vip.max)
	  dataVIP <- dataVIP[order(dataVIP$VIP,decreasing = T),]
	  cutoff <- max(length(which(dataVIP$VIP>=vip)) , (length(group)+1))
	  dataVIPref <- dataVIP[1:cutoff,]
	  sel.vars <- merge(dataVariables , dataVIPref, by.x="variable", by.y="variable")
		variables.ref <- variables[,sel.vars[,2]]

		# PLS-DA model with contributing variables
		model.plsDA.ref <- plsDA(variables.ref, group, validation, learn, test, autosel=T)
		if(model.plsDA.ref$R2[dim(model.plsDA.ref$R2)[1],3] < tol){
			a.ref <- which(model.plsDA.ref$R2[,3] < tol)
			if(a.ref[1] > 1){ R2.mat.ref <- model.plsDA.ref$R2[1:(a.ref[1]-1),] }
			if(a.ref[1] == 1){ R2.mat.ref <- model.plsDA.ref$R2[1,] }
		}
		if(model.plsDA.ref$R2[dim(model.plsDA.ref$R2)[1],3] >= tol){
			R2.mat.ref <- model.plsDA.ref$R2
		}

		if( is.null(dim(R2.mat.ref)) ){
		  vips.ref <- model.plsDA.ref$VIP[,1]
		}else{
		  vips.ref <- apply(model.plsDA.ref$VIP[,1:(dim(R2.mat.ref)[2])],1,max)
		}
		
		vips.ref.df <- data.frame(targets=names(vips.ref),vip.value=vips.ref)
		vips.ref.df <- vips.ref.df[order(-vips.ref.df$vip.value),]
		
		# p-value using fixed vip variables while shuffling individuals
		R2.perm.ref1 <- R2PermutationVector(variables.ref, group, validation, learn, test, tol, nperm)

		if(is.matrix(R2.mat.ref)){
		  p.val.ref1 <- sum((R2.mat.ref[dim(R2.mat.ref)[1],4]) <= R2.perm.ref1, na.rm=TRUE)/sum(!is.na(R2.perm.ref1))
		} else {
		  p.val.ref1 <- sum((R2.mat.ref[4]) <= R2.perm.ref1, na.rm=TRUE)/sum(!is.na(R2.perm.ref1))
		}
		
		# p-value based on performing the whole refinement process in  each permutation iteration
		R2.perm.ref2 <- R2RefinedPermutationVector(variables, group, validation, learn, test, tol, nperm, vip)
		
		if(is.matrix(R2.mat.ref)){
		  p.val.ref2 <- sum((R2.mat.ref[dim(R2.mat.ref)[1],4]) <= R2.perm.ref2, na.rm=TRUE)/sum(!is.na(R2.perm.ref2))
		} else {
		  p.val.ref2 <- sum((R2.mat.ref[4]) <= R2.perm.ref2, na.rm=TRUE)/sum(!is.na(R2.perm.ref2))
		}

		
		if(is.matrix(R2.mat)){
		  if(is.matrix(R2.mat.ref)){
		    res <- list(R2.mat, model.plsDA$components[,1:dim(R2.mat)[1]], p.val, R2.perm, R2.mat.ref, model.plsDA.ref$components[,1:dim(R2.mat.ref)[1]], p.val.ref2, R2.perm.ref2, p.val.ref1, R2.perm.ref1, vips.ref.df)
		    names(res) <- c("R2Matrix", "components", "p-val", "R2PermutationVector", "R2RefinedMatrix", "componentsRefinedModel", "p-valRefined", "R2RefinedPermutationVector", "p-valRefinedFixed", "R2RefinedFixedPermutationVector", "VIPs")
		  }else{
		    res <- list(R2.mat, model.plsDA$components[,1:dim(R2.mat)[1]], p.val, R2.perm, R2.mat.ref, model.plsDA.ref$components[,1], p.val.ref2, R2.perm.ref2, p.val.ref1, R2.perm.ref1, vips.ref.df)
		    names(res) <- c("R2Matrix", "components", "p-val", "R2PermutationVector", "R2RefinedMatrix", "componentsRefinedModel", "p-valRefined", "R2RefinedPermutationVector", "p-valRefinedFixed", "R2RefinedFixedPermutationVector", "VIPs")
		  }
		}else{
		  if(is.matrix(R2.mat.ref)){
		    res <- list(R2.mat, model.plsDA$components[,1], p.val, R2.perm, R2.mat.ref, model.plsDA.ref$components[,1:dim(R2.mat.ref)[1]], p.val.ref2, R2.perm.ref2, p.val.ref1, R2.perm.ref1, vips.ref.df)
		    names(res) <- c("R2Matrix", "components", "p-val", "R2PermutationVector", "R2RefinedMatrix", "componentsRefinedModel", "p-valRefined", "R2RefinedPermutationVector", "p-valRefinedFixed", "R2RefinedFixedPermutationVector", "VIPs")
		  }else{
		    res <- list(R2.mat, model.plsDA$components[,1], p.val, R2.perm, R2.mat.ref, model.plsDA.ref$components[,1], p.val.ref2, R2.perm.ref2, p.val.ref1, R2.perm.ref1, vips.ref.df)
		    names(res) <- c("R2Matrix", "components", "p-val", "R2PermutationVector", "R2RefinedMatrix", "componentsRefinedModel", "p-valRefined", "R2RefinedPermutationVector", "p-valRefinedFixed", "R2RefinedFixedPermutationVector", "VIPs")
		  }
		}

	}

	if(refinment == FALSE){
	  if(is.matrix(R2.mat)){
		  res <- list(R2.mat, model.plsDA$components[,1:dim(R2.mat)[1]], p.val, R2.perm)
		  names(res) <- c("R2Matrix", "components", "p-val", "R2PermutationVector")
	  }else{
	    res <- list(R2.mat, model.plsDA$components[,1], p.val, R2.perm)
	    names(res) <- c("R2Matrix", "components", "p-val", "R2PermutationVector")
	  }
	}
	
	return(res)
}
	
	
###############################################################################################################################################


###############################################################################################################################################
###############################################       AUXILIARY FUNCTIONS      ################################################################ 
###############################################################################################################################################

#### Function that computes p-values when only individuals are considered to be permuted

R2PermutationVector <- function(variables, group, validation, learn, test, tol, nperm){

	# intitialize R2 vector
	R2perm <- rep(NA,nperm)

	# number of individuals
	n <- length(group)

	# permutation loop
	for(p in 1:nperm){
	
	  tryCatch({
	  # shuffle individuals
		mysample <- group[sample(1:length(group), n, replace=FALSE)]
		#while((sum(mysample[1:7]==1)>4) | (sum(mysample[8:14]==1)>4)){	mysample <- group[sample(1:length(group), n, replace=FALSE)]	}
		
		# pls-da with groups shuffled
		model.perm <- plsDA(variables, mysample, validation, learn, test, autosel = T)

		# select components based on R2 contribution 
		if(model.perm$R2[dim(model.perm$R2)[1],3] <= tol){
			a.perm <- which(model.perm$R2[,3] < tol)
			if(a.perm[1] > 1){ R2perm[p] <- model.perm$R2[a.perm[1]-1,4] }
			if(a.perm[1] == 1){ R2perm[p] <- model.perm$R2[1,4] }
		}
		if(model.perm$R2[dim(model.perm$R2)[1],3] > tol){
			R2perm[p] <- model.perm$R2[dim(model.perm$R2)[1],4]
		}
	  }, error=function(e){
	    print(p)
	    cat("ERROR :",conditionMessage(e), "\n")})
	  
	}

	return(R2perm)

}


#### Function that computes p-values when a refinment process is considered per each permutation iteration

R2RefinedPermutationVector <- function(variables, group, validation, learn, test, tol, nperm, vip){

	# Auxiliar data containing variable names and numeric ID per variable
	dataVariables <- data.frame( variable = colnames(variables), id = c(1:dim(variables)[2]))

	# number of individuals
	n <- length(group)

	# intitialize R2 vector
	R2Refined.perm <- rep(NA,nperm)

	# permutation loop
	for(p in 1:nperm){

	  tryCatch({
	  # shuffle individuals
		mysample <- group[sample(1:length(group), n, replace=FALSE)]
		#while((sum(mysample[1:7]==1)>4) | (sum(mysample[8:14]==1)>4)){	mysample <- group[sample(1:length(group), n, replace=FALSE)]	}
		# pls-da with groups shuffled
		model.perm <- plsDA(variables, mysample, validation, learn, test, autosel = T)
	
		if(model.perm$R2[dim(model.perm$R2)[1],3] < tol){
			a.perm <- which(model.perm$R2[,3] < tol)
			if(a.perm[1] > 1){ v <- (a.perm[1]-1) }
			if(a.perm[1] == 1){ v <- 1 }
		}
		if(model.perm$R2[dim(model.perm$R2)[1],3] >= tol){
			v <- dim(model.perm$R2)[1]
		}

		# refine model based on VIPs
		if(v > 1){
			vip.perm.max <- apply(model.perm$VIP[,1:v], 1, max)	
		}

		if(v == 1){	vip.perm.max <- model.perm$VIP[,1]	}
		dataVIP.perm <- data.frame(variable = row.names(model.perm$VIP), VIP = vip.perm.max)
		
		dataVIP.perm <- dataVIP.perm[order(dataVIP.perm$VIP,decreasing = T),]
		
		cutoff <- max(length(which(dataVIP.perm$VIP>=vip)) , (n+1))
		
		dataVIP.perm.ref <- dataVIP.perm[1:cutoff,]
		
		sel.vars.perm <- merge(dataVariables , dataVIP.perm.ref, by.x="variable", by.y="variable")
		variables.perm.ref <- variables[,sel.vars.perm[,2]]

		if(!is.null(dim(variables.perm.ref)[2])){

		  model.perm.ref <- plsDA(scale(variables.perm.ref,center = T, scale = T), mysample, autosel = T, validation, learn, test)
		  
			# select components based on R2 contribution 
			if(model.perm.ref$R2[dim(model.perm.ref$R2)[1],3] <= tol){
				a.perm.ref <- which(model.perm.ref$R2[,3] < tol)
				if(a.perm.ref[1] > 1){ R2Refined.perm[p] <- model.perm.ref$R2[a.perm.ref[1]-1,4] }
				if(a.perm.ref[1] == 1){ R2Refined.perm[p] <- model.perm.ref$R2[1,4] }
			}
			if(model.perm.ref$R2[dim(model.perm.ref$R2)[1],3] > tol){
				R2Refined.perm[p] <- model.perm.ref$R2[dim(model.perm.ref$R2)[1],4]
			}
		}
	  }, error=function(e){
	    print(p)
	    cat("ERROR :",conditionMessage(e), "\n")})
	}

	return(R2Refined.perm)

}