# input:
# y                 count or proportion matrix, with row cell types and column samples
# design            design matrix
# weights           weights for the quasi-binomial GLM fit. Default to the total number of cells in each sample.
#                   Should be a vector of total cell numbers when y is a proportion matrix.
# coef              testing coefficient
# contrast          testing contrast
# sort              the column of the output by which the results are sorted
# 
# output:
# A data frame consists of coefficient, std.error, t-statistics, dispersion, p-value, and FDR
library(limma)
library(edgeR)
diffProp <- function(y, design, weights = NULL, coef = ncol(design), contrast = NULL, sort = NULL) {
  z <- t(as.matrix(y))
  design <- as.matrix(design)
  
  if (is.null(weights)) {
    weights <- rowSums(z)
    z <- z / matrix(weights, nrow(z), ncol(z))
  } else {
    weights <- as.numeric(weights)
  }
  
  if (!is.null(contrast)) {
    design <- limma::contrastAsCoef(design, contrast = contrast)$design
    coef <- 1L
  }
  
  gfit <- function(j) {
    fit <- glm.fit(x = design, y = z[,j], family = quasibinomial(), weights = weights)
    smry <- summary.glm(fit)
    c(
      coefficient = smry$coefficients[coef, 1],
      std.error   = smry$coefficients[coef, 2],
      t           = smry$coefficients[coef, 3],
      dispersion  = unname(smry$dispersion),
      PValue      = smry$coefficients[coef, 4]
    )
  }
  
  out <- t(sapply(seq_len(ncol(z)), gfit))
  out <- as.data.frame(out)
  rownames(out) <- rownames(y)
  out$FDR <- p.adjust(out$PValue, "BH")
  
  if (!is.null(sort)) {
    sort <- match.arg(tolower(sort),
                      choices = tolower(c("coefficient","std.error","t","dispersion","pvalue","fdr")))
    col <- names(out)[match(sort, tolower(names(out)))]
    out <- out[order(out[[col]]), , drop = FALSE]
  }
  
  out
}
