# varQTL v1.01
# Cheng-Ruei Lee 2014

VarQTL.BFtest <- function(pheno.use,geno.use,permutation.time,pheno.name,marker.name,allele.freq.threshold) {
	library(lawstat)
	# Returns two objects
	# First object, named "Summary.table", is the summary table
	# Second object, named "Permutation", is a vector with permutation.time number of statistics, used to determine the P value
	# pheno.use is a vector of phenotypic values
	# geno.use is a matrix. Rows equal to the length of pheno.use, and columns are different markers
	# permutation.time is an integer, denoting the number of permutation
	# pheno.names is one single string, denoting the name of that phenotype. Used in output table
	# marker.name is vector, denoting the names of markers. Used in output table
	# allele.freq.threshold is a value from 0 to 1. A SNP is skip if the minor allele freq is less than this number
	if (length(pheno.use) != dim(geno.use)[1]) {
		stop('The number of samples is different in input phenotype and genotype~!')
	}
	if (length(pheno.name) != 1) {
		stop('Parameter pheno.name must have only one element~!')
	}
	if (length(marker.name) != dim(geno.use)[2]) {
		stop('Parameter marker.name must be a vector of length the same as number of columns in parameter geno.use~!')
	}

	# This chunk deals with permuted data
	permute.maxBFdiff.vector <- c()
	for (permute.num in 1: permutation.time) {
		permute.BFdiff.vector <- c()
		permute.pheno <- sample(pheno.use)
		for (marker.num in 1:dim(geno.use)[2]) {
			temp.data <- cbind(permute.pheno,as.character(geno.use[,marker.num]))
			temp.data <- temp.data[complete.cases(temp.data),]
			permute.dataA <- as.double(temp.data[temp.data[,dim(temp.data)[2]]==unique(geno.use[,marker.num])[1], -dim(temp.data)[2]])
			permute.dataB <- as.double(temp.data[temp.data[,dim(temp.data)[2]]==unique(geno.use[,marker.num])[2], -dim(temp.data)[2]])
			permute.A.freq <- length(permute.dataA) / (length(permute.dataA) + length(permute.dataB))
			permute.B.freq <- length(permute.dataB) / (length(permute.dataA) + length(permute.dataB))
			if (min(permute.A.freq,permute.B.freq) >= allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, skip this SNP
				permute.BF.statistic <- levene.test(as.double(temp.data[,1]),temp.data[,2],location="median")$statistic
				permute.BFdiff.vector <- c(permute.BFdiff.vector,permute.BF.statistic)
			}
		}
		permute.maxBFdiff.vector <- c(permute.maxBFdiff.vector,max(permute.BFdiff.vector,na.rm=TRUE))
	}
	permute.maxBFdiff.vector.sort <- sort(permute.maxBFdiff.vector)

	all.meanA <- c()
	all.meanB <- c()
	all.varA <- c()
	all.varB <- c()
	all.BF.statistic <- c()
	all.P.value <- c()

	# This chunk deals with real data and output format
	for (marker.num in 1:dim(geno.use)[2]) {
		temp.data <- cbind(pheno.use,as.character(geno.use[,marker.num]))
		temp.data <- temp.data[complete.cases(temp.data),]
		dataA <- as.double(temp.data[temp.data[,2]=="AA", 1])
		dataB <- as.double(temp.data[temp.data[,2]=="BB", 1])
		A.freq <- length(dataA) / (length(dataA) + length(dataB))
		B.freq <- length(dataB) / (length(dataA) + length(dataB))
		meanA <- mean(dataA,na.rm=TRUE)
		meanB <- mean(dataB,na.rm=TRUE)
		varA <- var(dataA,na.rm=TRUE)
		varB <- var(dataB,na.rm=TRUE)
		BF.statistic <- levene.test(as.double(temp.data[,1]),temp.data[,2],location="median")$statistic
		if (min(A.freq,B.freq) < allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, don't give P value for this SNP
			P.value <- NA
		} else {
			P.value <- 1
			# One tail test
			P.value <- 1 - (rank(c(BF.statistic,permute.maxBFdiff.vector.sort))[1]/(permutation.time+1))
		}
		all.meanA <- c(all.meanA,meanA)
		all.meanB <- c(all.meanB,meanB)
		all.varA <- c(all.varA,varA)
		all.varB <- c(all.varB,varB)
		all.BF.statistic <- c(all.BF.statistic,BF.statistic)
		all.P.value <- c(all.P.value,P.value)
	}

	to.export.table <- data.frame(rep(pheno.name,dim(geno.use)[2]),marker.name,all.meanA,all.meanB,all.varA,all.varB,all.BF.statistic,all.P.value)
	names(to.export.table) <- c("trait","marker","meanA","meanB","varA","varB","Brown-Forsythe","P.value")
	return(list("Summary.table"=to.export.table,"Permutation"=permute.maxBFdiff.vector.sort))
}



















VarQTL.Krzanowski <- function(pheno.use,geno.use,permutation.time,marker.name,allele.freq.threshold,subsp.dimension) {
	# Returns two objects
	# First object, named "Summary.table", is the summary table
	# Second object, named "Permutation", is a vector with permutation.time number of statistics, used to determine the P value
	# pheno.use is a matrix of phenotypic values
	# geno.use is a matrix. Rows equal to the number of rows of pheno.use (samples), and columns are different markers
	# permutation.time is an integer, denoting the number of permutation
	# pheno.names is a vector, denoting the names of phenotypes. Used in output table
	# marker.name is vector, denoting the names of markers. Used in output table
	# allele.freq.threshold is a value from 0 to 1. A SNP is skip if the minor allele freq is less than this number
	# subsp.dimension is an integer specific for the Krzanowski method. This denotes the dimension of subspace you want to compare between the two cov matrix. This number must be <= half of the number of all traits.
	if (dim(pheno.use)[1] != dim(geno.use)[1]) {
		stop('The number of samples is different in input phenotype and genotype~!')
	}
	if (length(marker.name) != dim(geno.use)[2]) {
		stop('Parameter marker.name must be a vector of length the same as number of columns in parameter geno.use~!')
	}
	if (subsp.dimension > dim(pheno.use)[2]) {
		stop('The subsp.dimension variable should be <= half of the number of phenotypes~!')
	}

	permute.maxnegativeKrzanowski.vector <- c()
	for (permute.num in 1: permutation.time) {
		permute.negativeKrzanowski.vector <- c()
		permute.pheno <- pheno.use[sample(dim(pheno.use)[1],dim(pheno.use)[1],replace=FALSE),]
		for (marker.num in 1:dim(geno.use)[2]) {
			temp.data <- cbind(permute.pheno,as.character(geno.use[,marker.num]))
			temp.data <- temp.data[complete.cases(temp.data),]
			permute.dataA <- temp.data[temp.data[,dim(temp.data)[2]]=="AA", -dim(temp.data)[2]]
			permute.dataB <- temp.data[temp.data[,dim(temp.data)[2]]=="BB", -dim(temp.data)[2]]
			permute.A.freq <- dim(permute.dataA)[1] / (dim(permute.dataA)[1] + dim(permute.dataB)[1])
			permute.B.freq <- dim(permute.dataB)[1] / (dim(permute.dataA)[1] + dim(permute.dataB)[1])
			if (min(permute.A.freq,permute.B.freq) >= allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, skip this SNP
				permute.A.PCA <- prcomp(permute.dataA)
				permute.B.PCA <- prcomp(permute.dataB)
				permute.A.subsp <- permute.A.PCA$rotation[,1:subsp.dimension]
				permute.B.subsp <- permute.B.PCA$rotation[,1:subsp.dimension]
				permute.A.subsp.scaled <- c()
				permute.B.subsp.scaled <- c()
				for (i in 1:subsp.dimension) {
					permute.A.subsp.scaled <- cbind(permute.A.subsp.scaled , permute.A.subsp[,i] / sqrt(sum((permute.A.subsp[,i])^2)))
					permute.B.subsp.scaled <- cbind(permute.B.subsp.scaled , permute.B.subsp[,i] / sqrt(sum((permute.B.subsp[,i])^2)))
				}
				permute.S.subsp <- t(permute.A.subsp.scaled) %*% permute.B.subsp.scaled %*% t(permute.B.subsp.scaled) %*% permute.A.subsp.scaled
				permute.negativeKrzanowski <- 0 - sum(eigen(permute.S.subsp)$values)
				permute.negativeKrzanowski.vector <- c(permute.negativeKrzanowski.vector,permute.negativeKrzanowski)
			}
		}
		permute.maxnegativeKrzanowski.vector <- c(permute.maxnegativeKrzanowski.vector,max(permute.negativeKrzanowski.vector,na.rm=TRUE))
	}
	permute.maxnegativeKrzanowski.vector.sort <- sort(permute.maxnegativeKrzanowski.vector)


	all.negativeKrzanowski <- c()
	all.P.value <- c()

	# This chunk deals with real data and output format
	for (marker.num in 1:dim(geno.use)[2]) {
		temp.data <- cbind(pheno.use,as.character(geno.use[,marker.num]))
		temp.data <- temp.data[complete.cases(temp.data),]
		dataA <- temp.data[temp.data[,dim(temp.data)[2]]=="AA", -dim(temp.data)[2]]
		dataB <- temp.data[temp.data[,dim(temp.data)[2]]=="BB", -dim(temp.data)[2]]
		A.freq <- dim(dataA)[1] / (dim(dataA)[1] + dim(dataB)[1])
		B.freq <- dim(dataB)[1] / (dim(dataA)[1] + dim(dataB)[1])
		A.PCA <- prcomp(dataA)
		B.PCA <- prcomp(dataB)
		A.subsp <- A.PCA$rotation[,1:subsp.dimension]
		B.subsp <- B.PCA$rotation[,1:subsp.dimension]
		A.subsp.scaled <- c()
		B.subsp.scaled <- c()
		for (i in 1:subsp.dimension) {
			A.subsp.scaled <- cbind(A.subsp.scaled , A.subsp[,i] / sqrt(sum((A.subsp[,i])^2)))
			B.subsp.scaled <- cbind(B.subsp.scaled , B.subsp[,i] / sqrt(sum((B.subsp[,i])^2)))
		}
		S.subsp <- t(A.subsp.scaled) %*% B.subsp.scaled %*% t(B.subsp.scaled) %*% A.subsp.scaled
		negativeKrzanowski <- 0 - sum(eigen(S.subsp)$values)
		if (min(A.freq,B.freq) < allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, don't give P value for this SNP
			P.value <- NA
		} else {
			P.value <- 1
			# One tail test
			P.value <- 1 - (rank(c(negativeKrzanowski,permute.maxnegativeKrzanowski.vector.sort))[1]/(permutation.time+1))
		}
		all.negativeKrzanowski <- c(all.negativeKrzanowski,negativeKrzanowski)
		all.P.value <- c(all.P.value,P.value)
	}

	to.export.table <- data.frame(marker.name,all.negativeKrzanowski,all.P.value)
	names(to.export.table) <- c("marker","Negative.Krzanowski","P.value")
	return(list("Summary.table"=to.export.table,"Permutation"=permute.maxnegativeKrzanowski.vector.sort))
}









VarQTL.covGmaxangle <- function(pheno.use,geno.use,permutation.time,marker.name,allele.freq.threshold) {
	# Returns two objects
	# First object, named "Summary.table", is the summary table
	# Second object, named "Permutation", is a vector with permutation.time number of statistics, used to determine the P value
	# pheno.use is a matrix of phenotypic values
	# geno.use is a matrix. Rows equal to the number of rows of pheno.use (samples), and columns are different markers
	# permutation.time is an integer, denoting the number of permutation
	# pheno.names is a vector, denoting the names of phenotypes. Used in output table
	# marker.name is vector, denoting the names of markers. Used in output table
	# allele.freq.threshold is a value from 0 to 1. A SNP is skip if the minor allele freq is less than this number
	if (dim(pheno.use)[1] != dim(geno.use)[1]) {
		stop('The number of samples is different in input phenotype and genotype~!')
	}
	if (length(marker.name) != dim(geno.use)[2]) {
		stop('Parameter marker.name must be a vector of length the same as number of columns in parameter geno.use~!')
	}

	permute.maxanglediff.vector <- c()
	for (permute.num in 1: permutation.time) {
		permute.anglediff.vector <- c()
		permute.pheno <- pheno.use[sample(dim(pheno.use)[1],dim(pheno.use)[1],replace=FALSE),]
		for (marker.num in 1:dim(geno.use)[2]) {
			temp.data <- cbind(permute.pheno,as.character(geno.use[,marker.num]))
			temp.data <- temp.data[complete.cases(temp.data),]
			permute.dataA <- temp.data[temp.data[,dim(temp.data)[2]]=="AA", -dim(temp.data)[2]]
			permute.dataB <- temp.data[temp.data[,dim(temp.data)[2]]=="BB", -dim(temp.data)[2]]
			permute.A.freq <- dim(permute.dataA)[1] / (dim(permute.dataA)[1] + dim(permute.dataB)[1])
			permute.B.freq <- dim(permute.dataB)[1] / (dim(permute.dataA)[1] + dim(permute.dataB)[1])
			if (min(permute.A.freq,permute.B.freq) >= allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, skip this SNP
				permute.Gmax.A <- prcomp(permute.dataA,scale=F)$rotation[,1]
				permute.Gmax.B <- prcomp(permute.dataB,scale=F)$rotation[,1]
				permute.angle.raw.AB <- acos( sum(permute.Gmax.A*permute.Gmax.B) / ( sqrt(sum(permute.Gmax.A * permute.Gmax.A)) * sqrt(sum(permute.Gmax.B * permute.Gmax.B)) ) )
				if (is.na(permute.angle.raw.AB)) {
					# Then don't do anything. Go to the next step. In some rare permuted occasions, this value will be NaN. Probably because of 0/0?
				} else if (permute.angle.raw.AB <= pi/2) {
					permute.angle.AB <- permute.angle.raw.AB
					permute.anglediff.vector <- c(permute.anglediff.vector,permute.angle.AB)
				} else {
					permute.angle.AB <- pi - permute.angle.raw.AB
					permute.anglediff.vector <- c(permute.anglediff.vector,permute.angle.AB)
				}
			}
		}
		permute.maxanglediff.vector <- c(permute.maxanglediff.vector,max(permute.anglediff.vector,na.rm=TRUE))
	}
	permute.maxanglediff.vector.sort <- sort(permute.maxanglediff.vector)

	all.angle.AB <- c()
	all.P.value <- c()

	# This chunk deals with real data and output format
	for (marker.num in 1:dim(geno.use)[2]) {
		temp.data <- cbind(pheno.use,as.character(geno.use[,marker.num]))
		temp.data <- temp.data[complete.cases(temp.data),]
		dataA <- temp.data[temp.data[,dim(temp.data)[2]]=="AA", -dim(temp.data)[2]]
		dataB <- temp.data[temp.data[,dim(temp.data)[2]]=="BB", -dim(temp.data)[2]]
		A.freq <- dim(dataA)[1] / (dim(dataA)[1] + dim(dataB)[1])
		B.freq <- dim(dataB)[1] / (dim(dataA)[1] + dim(dataB)[1])

		Gmax.A <- prcomp(dataA,scale=F)$rotation[,1]
		Gmax.B <- prcomp(dataB,scale=F)$rotation[,1]
		angle.raw.AB <- acos( sum(Gmax.A*Gmax.B) / ( sqrt(sum(Gmax.A * Gmax.A)) * sqrt(sum(Gmax.B * Gmax.B)) ) )
		if (is.na(angle.raw.AB)) {
			angle.AB <- NA
		} else if (angle.raw.AB <= pi/2) {
			angle.AB <- angle.raw.AB
		} else {
			angle.AB <- pi - angle.raw.AB
		}
		if (min(A.freq,B.freq) < allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, don't give P value for this SNP
			P.value <- NA
		} else if (is.na(angle.AB)) {
			P.value <- NA
		} else {
			P.value <- 1
			# One tail test
			P.value <- 1 - (rank(c(angle.AB,permute.maxanglediff.vector.sort))[1]/(permutation.time+1))
		}
		all.angle.AB <- c(all.angle.AB,angle.AB)
		all.P.value <- c(all.P.value,P.value)
	}

	to.export.table <- data.frame(marker.name,all.angle.AB,all.P.value)
	names(to.export.table) <- c("marker","radian.angle","P.value")
	return(list("Summary.table"=to.export.table,"Permutation"=permute.maxanglediff.vector.sort))
}












BoxM.cov <- function(x.matrix,category) {
	# This function only returns the BoxM statistic
	temp.data <- cbind(x.matrix,as.character(category))
	temp.data <- temp.data[complete.cases(temp.data),]
	complete.category <- temp.data[,dim(temp.data)[2]]
	complete.x.matrix <- temp.data[, -dim(temp.data)[2]]
	rm(temp.data)
	category.type <- levels(complete.category)
	total.sample.size <- dim(complete.x.matrix)[1]
	group.number <- length(category.type)
	variable.number <- dim(complete.x.matrix)[2]
	separate.cov <- array(0,dim=c(variable.number,variable.number,group.number))
	list.of.group.sample.size <- c()
	for (my.level in 1:group.number) {
		separate.cov[,,my.level] <- cov(complete.x.matrix[complete.category == category.type[my.level] ,])
		list.of.group.sample.size <- c(list.of.group.sample.size,length(complete.category[complete.category == category.type[my.level]]))
	}
	pool.cov.matrix <- array(0,dim=dim(separate.cov[,,1]))
	for (my.level in 1:group.number) {
		pool.cov.matrix <- pool.cov.matrix + ( (list.of.group.sample.size[my.level] - 1)*separate.cov[,,my.level] )
	}
	pool.cov.matrix <- pool.cov.matrix / (total.sample.size - group.number)
	to.be.subtracted <- 0
	for (my.level in 1:group.number) {
		if (det(separate.cov[,,group.number]) <= 0) {
			stop("The determinant of cov matrix is equal to or less than 0~!!")
		}
		to.be.subtracted <- to.be.subtracted + ( (list.of.group.sample.size[my.level] - 1)*log(det(separate.cov[,,my.level])) )
	}
	if (det(pool.cov.matrix) <= 0) {
		stop("The determinant of cov matrix is equal to or less than 0~!!")
	}
	BoxM <- ((total.sample.size - group.number)*log(det(pool.cov.matrix))) - to.be.subtracted
	return(BoxM)
}








BoxM.cor <- function(x.matrix,category) {
	# This function only returns the BoxM statistic
	temp.data <- cbind(x.matrix,as.character(category))
	temp.data <- temp.data[complete.cases(temp.data),]
	complete.category <- temp.data[,dim(temp.data)[2]]
	complete.x.matrix <- temp.data[, -dim(temp.data)[2]]
	rm(temp.data)
	category.type <- levels(complete.category)
	total.sample.size <- dim(complete.x.matrix)[1]
	group.number <- length(category.type)
	variable.number <- dim(complete.x.matrix)[2]
	separate.cor <- array(0,dim=c(variable.number,variable.number,group.number))
	list.of.group.sample.size <- c()
	for (my.level in 1:group.number) {
		separate.cor[,,my.level] <- cor(complete.x.matrix[complete.category == category.type[my.level] ,])
		list.of.group.sample.size <- c(list.of.group.sample.size,length(complete.category[complete.category == category.type[my.level]]))
	}
	pool.cor.matrix <- array(0,dim=dim(separate.cor[,,1]))
	for (my.level in 1:group.number) {
		pool.cor.matrix <- pool.cor.matrix + ( (list.of.group.sample.size[my.level] - 1)*separate.cor[,,my.level] )
	}
	pool.cor.matrix <- pool.cor.matrix / (total.sample.size - group.number)
	to.be.subtracted <- 0
	for (my.level in 1:group.number) {
		if (det(separate.cor[,,group.number]) <= 0) {
			stop("The determinant of cor matrix is equal to or less than 0~!!")
		}
		to.be.subtracted <- to.be.subtracted + ( (list.of.group.sample.size[my.level] - 1)*log(det(separate.cor[,,my.level])) )
	}
	if (det(pool.cor.matrix) <= 0) {
		stop("The determinant of cor matrix is equal to or less than 0~!!")
	}
	BoxM <- ((total.sample.size - group.number)*log(det(pool.cor.matrix))) - to.be.subtracted
	return(BoxM)
}







BoxM.permute <- function(x.matrix,category,permutation.time,method="cov") {
	# This function only did permutation. The statistic is calculated by function BoxM()
	# This function is for general use to get the significance threshold of BoxM, independent of the VarQTL.BoxM QTL mapping function
	# method should be either "cov" or "cor", denoting whether the BoxM method should be based on covariance or correlation matrix. "cov" is default
	to.export <- c()
	if ((method != "cov") && (method != "cor")) {
		stop("The method variable should be equal to either 'cov' or 'cor'~!!")
	}
	permute.BoxM.vector <- c()
	for (permute.num in 1: permutation.time) {
		permute.x.matrix <- x.matrix[sample(dim(x.matrix)[1],dim(x.matrix)[1],replace=FALSE),]
		if (method == "cov") {
			permute.BoxM <- BoxM.cov(permute.x.matrix,category)
		} else {
			permute.BoxM <- BoxM.cor(permute.x.matrix,category)
		}
		permute.BoxM.vector <- c(permute.BoxM.vector,permute.BoxM)
	}
	permute.BoxM.vector.sort <- sort(permute.BoxM.vector)
	if (method == "cov") {
		real.BoxM <- BoxM.cov(x.matrix,category)
	} else {
		real.BoxM <- BoxM.cor(x.matrix,category)
	}
	P.value <- 1
	# One tail test
	P.value <- 1 - (rank(c(real.BoxM,permute.BoxM.vector.sort))[1]/(permutation.time+1))

	return(list("BoxM"=real.BoxM,"Permutation"=permute.BoxM.vector.sort,"P.value"=P.value))
}










VarQTL.BoxM <- function(pheno.use,geno.use,permutation.time,marker.name,method="cov",allele.freq.threshold) {
	# Returns two objects
	# First object, named "Summary.table", is the summary table
	# Second object, named "Permutation", is a vector with permutation.time number of statistics, used to determine the P value
	# pheno.use is a matrix of phenotypic values
	# geno.use is a matrix. Rows equal to the number of rows of pheno.use (samples), and columns are different markers
	# permutation.time is an integer, denoting the number of permutation
	# pheno.names is a vector, denoting the names of phenotypes. Used in output table
	# marker.name is vector, denoting the names of markers. Used in output table
	if (dim(pheno.use)[1] != dim(geno.use)[1]) {
		stop('The number of samples is different in input phenotype and genotype~!')
	}
	if (length(marker.name) != dim(geno.use)[2]) {
		stop('Parameter marker.name must be a vector of length the same as number of columns in parameter geno.use~!')
	}
	if ((method != "cov") && (method != "cor")) {
		stop("The method variable should be equal to either 'cov' or 'cor'~!!")
	}

	to.export <- c()

	permute.maxBoxM.vector <- c()
	for (permute.num in 1: permutation.time) {
		permute.BoxM.vector <- c()
		permute.pheno <- pheno.use[sample(dim(pheno.use)[1],dim(pheno.use)[1],replace=FALSE),]
		for (marker.num in 1:dim(geno.use)[2]) {
			temp.data <- cbind(permute.pheno,as.character(geno.use[,marker.num]))
			temp.data <- temp.data[complete.cases(temp.data),]
			permute.dataA <- temp.data[temp.data[,dim(temp.data)[2]]=="AA", -dim(temp.data)[2]]
			permute.dataB <- temp.data[temp.data[,dim(temp.data)[2]]=="BB", -dim(temp.data)[2]]
			permute.A.freq <- dim(permute.dataA)[1] / (dim(permute.dataA)[1] + dim(permute.dataB)[1])
			permute.B.freq <- dim(permute.dataB)[1] / (dim(permute.dataA)[1] + dim(permute.dataB)[1])
			if (min(permute.A.freq,permute.B.freq) >= allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, skip this SNP
				if (method == "cov") {
					permute.BoxM <- BoxM.cov(permute.pheno,geno.use[,marker.num])	# Missing data is dealt with within the BoxM function
				} else {
					permute.BoxM <- BoxM.cor(permute.pheno,geno.use[,marker.num])	# Missing data is dealt with within the BoxM function
				}
				permute.BoxM.vector <- c(permute.BoxM.vector,permute.BoxM)
			}
		}
		permute.maxBoxM.vector <- c(permute.maxBoxM.vector,max(permute.BoxM.vector,na.rm=TRUE))
	}
	permute.maxBoxM.vector.sort <- sort(permute.maxBoxM.vector)

	all.real.BoxM <- c()
	all.P.value <- c()

	# This chunk deals with real data and output format
	for (marker.num in 1:dim(geno.use)[2]) {
		temp.data <- cbind(pheno.use,as.character(geno.use[,marker.num]))
		temp.data <- temp.data[complete.cases(temp.data),]
		dataA <- temp.data[temp.data[,dim(temp.data)[2]]=="AA", -dim(temp.data)[2]]
		dataB <- temp.data[temp.data[,dim(temp.data)[2]]=="BB", -dim(temp.data)[2]]
		A.freq <- dim(dataA)[1] / (dim(dataA)[1] + dim(dataB)[1])
		B.freq <- dim(dataB)[1] / (dim(dataA)[1] + dim(dataB)[1])
		if (method == "cov") {
			real.BoxM <- BoxM.cov(pheno.use,geno.use[,marker.num])	# Missing data is dealt with within the BoxM function
		} else {
			real.BoxM <- BoxM.cor(pheno.use,geno.use[,marker.num])	# Missing data is dealt with within the BoxM function
		}
		if (min(A.freq,B.freq) < allele.freq.threshold) {	# If the minor allele freq is less than a pre-set threshold, don't give P value for this SNP
			P.value <- NA
		} else {
			P.value <- 1
			# One tail test
			P.value <- 1 - (rank(c(real.BoxM,permute.maxBoxM.vector.sort))[1]/(permutation.time+1))
		}
		all.real.BoxM <- c(all.real.BoxM,real.BoxM)
		all.P.value <- c(all.P.value,P.value)
	}

	to.export.table <- data.frame(marker.name,all.real.BoxM,all.P.value)
	names(to.export.table) <- c("marker","BoxM","P.value")
	return(list("Summary.table"=to.export.table,"Permutation"=permute.maxBoxM.vector.sort))
}



