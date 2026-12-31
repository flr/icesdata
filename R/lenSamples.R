#' Generate Length Samples from Operating Model
#' 
#' @title lenSamples
#' 
#' @description Generates length frequency samples from an FLStock operating model.
#' Mean length at age comes from the catch weights of each year. The key and the
#' sampling are \code{FLCore::invALK} and \code{FLCore::lenSamples}. Other inputs
#' go straight to \code{FLCore::lenSamples}.
#' 
#' @param object \code{FLStock} object with catch data
#' @param invALK \code{FLPar} object with life history parameters (\code{linf}, and
#'   \code{a}, \code{b} for weight to length)
#' @param n Numeric. Sample size for length frequencies
#' @param bin Numeric. Length bin width (default: 0.5)
#' @param cv Numeric. CV of length at age (default: 0.1)
#' @param ... any additional arguments
#' 
#' @return \code{FLQuant} with length frequency data
#' 
#' @author Based on code from generic.Rmd and case.Rmd
#' 
#' @aliases lenSamples lenSamples-method lenSamples,FLStock-method
#' 
#' @docType methods
#' 
#' @rdname lenSamples
#' 
#' @export lenSamples
#' @exportMethod lenSamples
#' 
#' @examples
#' \dontrun{
#' lsmps = lenSamples(om, par, n = 5000)
#' }
setGeneric('lenSamples', function(object, invALK, n = 300, ...) standardGeneric('lenSamples'),
           signature = c('object', 'invALK'))

setMethod('lenSamples', signature(object = 'ANY', invALK = 'ANY'),
  function(object, invALK, n = 300, ...) FLCore::lenSamples(object, invALK, n = n))

#' @rdname lenSamples
setMethod('lenSamples', signature(object = 'FLStock', invALK = 'FLPar'),
  function(object, invALK, n = 300, bin = 0.5, cv = 0.1, ...) {

    par = invALK
    ctn = catch.n(object)
    ctn[is.na(ctn)] = 0

    # mean length at age from catch weight
    len = FLife::wt2len(catch.wt(object), par)
    len[is.na(len)] = 0

    ages = an(dimnames(len)$age)
    lmax = ceiling(1.2 * max(c(par["linf"]), c(len)))

    # one key for each year and iteration, as weights change
    smp = lapply(seq(dim(ctn)[6]), function(i)
      lapply(seq(dim(ctn)[2]), function(y) {
        alk = FLCore::invALK(par, model = function(age) c(iter(len, i)[, y]),
                             age = ages, cv = cv, bin = bin, max = lmax)
        FLCore::lenSamples(iter(ctn, i)[, y], alk, n = n)
      }))

    dmns = dimnames(ctn)
    FLQuant(unlist(lapply(unlist(smp, recursive = FALSE), c)),
            dimnames = list(len = dimnames(smp[[1]][[1]])$len, year = dmns$year,
                            iter = dmns$iter))
  })
