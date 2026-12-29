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

  ### Bipartite.
  n <- 10
  b1 <- 4
  b2 <- n - b1
  nw1 <- nw2 <- nw3 <- network.initialize(n, dir = FALSE, bipartite = b1)
  lnw <- Layer(nw1,nw2,nw3)

  test_that(mkdesc("bipartite", decay, sptxt), {
    sim <- simulate(lnw~
                      ## b1
                      b1dspL(0:n,Ls.path=c(~`2`,~`3`))+
                      # dspL base and path distinct
                      b1dspL(0:n,Ls.path=c(~`2`,~`2`))+
                      # dspL base and path same
                      b1dspL(0:n,Ls.path=c(~`2`,~`2`))+
                      # dspL distinct base and one layer
                      b1dspL(0:n,Ls.path=c(~`2`,~`3`))+
                      # Geometrically weighted
                      # dspL distinct layers
                      gwb1dspL(decay,fixed=TRUE,Ls.path=c(~`2`,~`3`))+
                      ## b2
                      b2dspL(0:n,Ls.path=c(~`2`,~`3`))+
                      # dspL base and path distinct
                      b2dspL(0:n,Ls.path=c(~`2`,~`2`))+
                      # dspL base and path same
                      b2dspL(0:n,Ls.path=c(~`2`,~`2`))+
                      # dspL distinct base and one layer
                      b2dspL(0:n,Ls.path=c(~`2`,~`3`))+
                      # Geometrically weighted
                      # dspL distinct layers
                      gwb2dspL(decay,fixed=TRUE,Ls.path=c(~`2`,~`3`))
                  , coef = setNames(0, ""),
                    control=ctrl,
                  nsim=200)

  stats <- sapply(sim,
                  function(nw){
                    m <- unLayer(nw) |> lapply(as.matrix)

                    c(
                      ## b1
                      # dspL distinct layers
                      b1dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # dspL base and path distinct
                      b1dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # dspL base and path same
                      b1dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # dspL distinct base and one layer
                      b1dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # Geometrically weighted
                      # dspL distinct layers
                      gwb1dspL(decay,n,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      ## b2
                      # dspL distinct layers
                      b2dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # dspL base and path distinct
                      b2dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # dspL base and path same
                      b2dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[2]]),
                      # dspL distinct base and one layer
                      b2dspL(0:n,Ls.path1=m[[2]],Ls.path2=m[[3]]),
                      # Geometrically weighted
                      # dspL distinct layers
                      gwb2dspL(decay,n,Ls.path1=m[[2]],Ls.path2=m[[3]])
                    )
                  }) %>% t()

    expect_false(anyNA(attr(sim, "stats")))
    expect_false(anyNA(stats))
    expect_equal(attr(sim, "stats"), stats, ignore_attr=TRUE)
  })
}
}

detach(dgwesp_ml_answers)
