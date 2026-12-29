#  File tests/testthat/test-term-dgwesp-ml.R in package ergm.multi, part of the
#  Statnet suite of packages for network analysis, https://statnet.org .
#
#  This software is distributed under the GPL-3 license.  It is free, open
#  source, and has the attribution requirements (GPL Section 7) at
#  https://statnet.org/attribution .
#
#  Copyright 2003-2025 Statnet Commons
################################################################################

attach(dgwesp_ml_answers)

#### Some code useful for debugging.

## # Construct a transitive triad base-first and then remove the base:
## testseq1 <- list(matrix(c(1,2),ncol=2,byrow=TRUE), # Base
##                  matrix(c(1+n,3+n),ncol=2,byrow=TRUE), # Segment 1
##                  matrix(c(3+2*n,2+2*n),ncol=2,byrow=TRUE), # Segment 2
##                  matrix(c(1,2),ncol=2,byrow=TRUE)) # -Base

## # Construct a transitive triad base-last and then remove the base:
## testseq2 <- list(matrix(c(1+n,3+n),ncol=2,byrow=TRUE), # Segment 1
##                  matrix(c(3+2*n,2+2*n),ncol=2,byrow=TRUE), # Segment 2
##                  matrix(c(1,2),ncol=2,byrow=TRUE), # Base
##                  matrix(c(1,2),ncol=2,byrow=TRUE)) # -Base


## testseq3 <- list(
##   matrix(c(1,2),ncol=2,byrow=TRUE), # Base in L1
##   matrix(c(1+2*n,3+2*n),ncol=2,byrow=TRUE), # Segment 1 in L3
##   matrix(c(3+1*n,2+1*n),ncol=2,byrow=TRUE), # Segment 2 in L2
##   matrix(c(1,2),ncol=2,byrow=TRUE)) # -Base in L1

## # Construct a transitive triad base-last and then remove the base:
## testseq4 <- list(
##   matrix(c(1+2*n,3+2*n),ncol=2,byrow=TRUE), # Segment 1 in L3
##   matrix(c(3+1*n,2+1*n),ncol=2,byrow=TRUE), # Segment 2 in L2
##   matrix(c(1,2),ncol=2,byrow=TRUE), # Base in L1
##   matrix(c(1+2*n,3+2*n),ncol=2,byrow=TRUE) # -Segment 1 in L3
##   )

## ergm.godfather(lnw~edges+
##                  ## despL(1,type="OTP",L.base=~`1`,Ls.path=c(~`3`,~`2`),L.in_order=TRUE)+
##                  ## despL(1,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
##                  despL(1,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE),
##                changes = testseq4,stats.start=TRUE)

## summary(lnw~despL(1:18,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE))
## ergm.godfather(lnw~edges+despL(1:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE),
##                changes = testseq1,stats.start=TRUE)
## ergm.godfather(lnw~edges+despL(1:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE),
##                changes = testseq2,stats.start=TRUE)

for (cache.sp in c(FALSE, TRUE)) {
  for (decay in decays) {
  options(ergm.term=list(cache.sp=cache.sp))
  sptxt <- if(cache.sp) "with shared partner caching" else "without shared partner caching"

### Heterogeneous directedness.
nw1 <- nw3 <- network.initialize(n,dir=TRUE)
nw2 <- network.initialize(n,dir=FALSE)
lnw <- Layer(nw1,nw2,nw3)

test_that(mkdesc("heterogeneously directed", decay, sptxt), {
  sim <- simulate(lnw~
                    # despL distinct layers
                    despL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    despL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    despL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    despL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    despL(0:n,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`3`))+
                    despL(0:n,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`3`))+
                    # ddspL distinct layers
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ddspL(0:n,type="OSP",Ls.path=c(~`2`,~`3`))+
                    ddspL(0:n,type="ISP",Ls.path=c(~`2`,~`3`))+
                    # dnspL distinct layers
                    dnspL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dnspL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dnspL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dnspL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dnspL(0:n,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`3`))+
                    dnspL(0:n,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`3`))+
                    # despL base and path distinct
                    despL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    despL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    despL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    despL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    despL(0:n,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    despL(0:n,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    # ddspL base and path distinct
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ddspL(0:n,type="OSP",Ls.path=c(~`2`,~`2`))+
                    ddspL(0:n,type="ISP",Ls.path=c(~`2`,~`2`))+
                    # dnspL base and path distinct
                    dnspL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    dnspL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    dnspL(0:n,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    dnspL(0:n,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    dnspL(0:n,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    dnspL(0:n,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    # despL base and path same
                    despL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    despL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    despL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    despL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    despL(0:n,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    despL(0:n,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    # ddspL base and path same
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ddspL(0:n,type="OSP",Ls.path=c(~`2`,~`2`))+
                    ddspL(0:n,type="ISP",Ls.path=c(~`2`,~`2`))+
                    # dnspL base and path same
                    dnspL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    dnspL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    dnspL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    dnspL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    dnspL(0:n,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    dnspL(0:n,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    # despL distinct base and one layer
                    despL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    despL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    despL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    despL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    despL(0:n,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`3`))+
                    despL(0:n,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`3`))+
                    # ddspL distinct base and one layer
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ddspL(0:n,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ddspL(0:n,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ddspL(0:n,type="OSP",Ls.path=c(~`2`,~`3`))+
                    ddspL(0:n,type="ISP",Ls.path=c(~`2`,~`3`))+
                    # dnspL distinct base and one layer
                    dnspL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dnspL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dnspL(0:n,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dnspL(0:n,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dnspL(0:n,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`3`))+
                    dnspL(0:n,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`3`))+
                    # Geometrically weighted
                    # despL distinct layers
                    dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dgwespL(decay,fixed=TRUE,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`3`))+
                    dgwespL(decay,fixed=TRUE,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`3`))+
                    # ddspL distinct layers
                    dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dgwdspL(decay,fixed=TRUE,type="OSP",Ls.path=c(~`2`,~`3`))+
                    dgwdspL(decay,fixed=TRUE,type="ISP",Ls.path=c(~`2`,~`3`))+
                    # dnspL distinct layers
                    dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    dgwnspL(decay,fixed=TRUE,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`3`))+
                    dgwnspL(decay,fixed=TRUE,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`3`))## +
                    ## # despL base and path distinct
                    ## dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwespL(decay,fixed=TRUE,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    ## dgwespL(decay,fixed=TRUE,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    ## # ddspL base and path distinct
                    ## dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwdspL(decay,fixed=TRUE,type="OSP",Ls.path=c(~`2`,~`2`))+
                    ## dgwdspL(decay,fixed=TRUE,type="ISP",Ls.path=c(~`2`,~`2`))+
                    ## # dnspL base and path distinct
                    ## dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`1`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwnspL(decay,fixed=TRUE,type="OSP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    ## dgwnspL(decay,fixed=TRUE,type="ISP",L.base=~`1`,Ls.path=c(~`2`,~`2`))+
                    ## # despL base and path same
                    ## dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwespL(decay,fixed=TRUE,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    ## dgwespL(decay,fixed=TRUE,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    ## # ddspL base and path same
                    ## dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwdspL(decay,fixed=TRUE,type="OSP",Ls.path=c(~`2`,~`2`))+
                    ## dgwdspL(decay,fixed=TRUE,type="ISP",Ls.path=c(~`2`,~`2`))+
                    ## # dnspL base and path same
                    ## dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=TRUE)+
                    ## dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`2`),L.in_order=FALSE)+
                    ## dgwnspL(decay,fixed=TRUE,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    ## dgwnspL(decay,fixed=TRUE,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`2`))+
                    ## # despL distinct base and one layer
                    ## dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ## dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ## dgwespL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ## dgwespL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ## dgwespL(decay,fixed=TRUE,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`3`))+
                    ## dgwespL(decay,fixed=TRUE,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`3`))+
                    ## # ddspL distinct base and one layer
                    ## dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ## dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ## dgwdspL(decay,fixed=TRUE,type="OTP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ## dgwdspL(decay,fixed=TRUE,type="ITP",Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ## dgwdspL(decay,fixed=TRUE,type="OSP",Ls.path=c(~`2`,~`3`))+
                    ## dgwdspL(decay,fixed=TRUE,type="ISP",Ls.path=c(~`2`,~`3`))+
                    ## # dnspL distinct base and one layer
                    ## dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ## dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=TRUE)+
                    ## dgwnspL(decay,fixed=TRUE,type="OTP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ## dgwnspL(decay,fixed=TRUE,type="ITP",L.base=~`2`,Ls.path=c(~`2`,~`3`),L.in_order=FALSE)+
                    ## dgwnspL(decay,fixed=TRUE,type="OSP",L.base=~`2`,Ls.path=c(~`2`,~`3`))+
                    ## dgwnspL(decay,fixed=TRUE,type="ISP",L.base=~`2`,Ls.path=c(~`2`,~`3`))
                 , coef = setNames(0, ""),
                  control=ctrl,
                  nsim=200)

  stats <- sapply(sim,
                  function(nw){
                    m <- unLayer(nw) |> lapply(as.matrix)

                    c(
                      # despL distinct layers
                      despL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      despL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      despL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      despL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      despL(0:n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      despL(0:n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # ddspL distinct layers
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ddspL(0:n,OSP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ddspL(0:n,ISP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # dnspL distinct layers
                      dnspL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dnspL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dnspL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dnspL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dnspL(0:n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      dnspL(0:n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # despL base and path distinct
                      despL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      despL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      despL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      despL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      despL(0:n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      despL(0:n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # ddspL base and path distinct
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ddspL(0:n,OSP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ddspL(0:n,ISP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # dnspL base and path distinct
                      dnspL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      dnspL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      dnspL(0:n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      dnspL(0:n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      dnspL(0:n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      dnspL(0:n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # despL base and path same
                      despL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      despL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      despL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      despL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      despL(0:n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      despL(0:n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # ddspL base and path same
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ddspL(0:n,OSP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ddspL(0:n,ISP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # dnspL base and path same
                      dnspL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      dnspL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      dnspL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      dnspL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      dnspL(0:n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      dnspL(0:n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # despL distinct base and one layer
                      despL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      despL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      despL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      despL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      despL(0:n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      despL(0:n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # ddspL distinct base and one layer
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ddspL(0:n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ddspL(0:n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ddspL(0:n,OSP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ddspL(0:n,ISP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # dnspL distinct base and one layer
                      dnspL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dnspL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dnspL(0:n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dnspL(0:n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dnspL(0:n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      dnspL(0:n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # Geometrically weighted
                      # despL distinct layers
                      dgwespL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dgwespL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dgwespL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dgwespL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dgwespL(decay,n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      dgwespL(decay,n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # ddspL distinct layers
                      dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dgwdspL(decay,n,OSP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      dgwdspL(decay,n,ISP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # dnspL distinct layers
                      dgwnspL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dgwnspL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      dgwnspL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dgwnspL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      dgwnspL(decay,n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      dgwnspL(decay,n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[3]])## ,
                      ## # despL base and path distinct
                      ## dgwespL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwespL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwespL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwespL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwespL(decay,n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## dgwespL(decay,n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## # ddspL base and path distinct
                      ## dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwdspL(decay,n,OSP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## dgwdspL(decay,n,ISP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## # dnspL base and path distinct
                      ## dgwnspL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwnspL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwnspL(decay,n,OTP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwnspL(decay,n,ITP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwnspL(decay,n,OSP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## dgwnspL(decay,n,ISP,L.base=m[[1]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## # despL base and path same
                      ## dgwespL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwespL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwespL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwespL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwespL(decay,n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## dgwespL(decay,n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## # ddspL base and path same
                      ## dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwdspL(decay,n,OSP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## dgwdspL(decay,n,ISP,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## # dnspL base and path same
                      ## dgwnspL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwnspL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=TRUE),
                      ## dgwnspL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwnspL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]], in.order=FALSE),
                      ## dgwnspL(decay,n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## dgwnspL(decay,n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      ## # despL distinct base and one layer
                      ## dgwespL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ## dgwespL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ## dgwespL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ## dgwespL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ## dgwespL(decay,n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ## dgwespL(decay,n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ## # ddspL distinct base and one layer
                      ## dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ## dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ## dgwdspL(decay,n,OTP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ## dgwdspL(decay,n,ITP,Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ## dgwdspL(decay,n,OSP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ## dgwdspL(decay,n,ISP,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ## # dnspL distinct base and one layer
                      ## dgwnspL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ## dgwnspL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=TRUE),
                      ## dgwnspL(decay,n,OTP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ## dgwnspL(decay,n,ITP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]], in.order=FALSE),
                      ## dgwnspL(decay,n,OSP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ## dgwnspL(decay,n,ISP,L.base=m[[2]],Ls.path1=m[[2]],Ls.path2=m[[3]])
                    )
                  }) %>% t()

  expect_false(anyNA(attr(sim, "stats")))
  expect_false(anyNA(stats))
  expect_equal(attr(sim,"stats"), stats, ignore_attr=TRUE)
})
}
}

detach(dgwesp_ml_answers)
