#  File tests/testthat/test-term-dgwesp-ml.R in package ergm.multi, part of the
#  Statnet suite of packages for network analysis, https://statnet.org .
#
#  This software is distributed under the GPL-3 license.  It is free, open
#  source, and has the attribution requirements (GPL Section 7) at
#  https://statnet.org/attribution .
#
#  Copyright 2003-2025 Statnet Commons
################################################################################
# "Correct" transitivity calculators

dgwesp_ml_answers <- new.env()

with(dgwesp_ml_answers, {

  dediag <- function(m, x=0) {diag(m) <- x; m}

  UTP <- function(m1, m2){
    dediag(m1%*%m2+m2%*%m1-(m1*m2)%*%(m1*m2))
  }

  OTP <- function(m1, m2, in.order=TRUE){
    if(in.order) dediag(m1%*%m2)
    else dediag(m1%*%m2+m2%*%m1-(m1*m2)%*%(m1*m2))
  }

  ITP <- function(m1, m2, in.order=TRUE){
    if(in.order) dediag(t(m1%*%m2))
    else dediag(t(m1%*%m2+m2%*%m1-(m1*m2)%*%(m1*m2)))
  }

  OSP <- function(m1, m2){
    dediag(m1%*%t(m2)+m2%*%t(m1)-(m1*m2)%*%t(m1*m2))
  }

  ISP <- function(m1, m2){
    dediag(t(m1)%*%m2+t(m2)%*%m1-t(m1*m2)%*%(m1*m2))
  }

  espL <- function(x, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- UTP(Ls.path1, Ls.path2, ...)
    L.base[L.base==0] <- NA # I.e., those with base=0 don't count at all.
    espL <- dediag(L.base*TP, NA)[upper.tri(TP)]
    tabulate(match(espL, x),length(x))
  }

  dspL <- function(x, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- UTP(Ls.path1, Ls.path2, ...)
    dspL <- dediag(TP, NA)[upper.tri(TP)]
    tabulate(match(dspL, x),length(x))
  }

  b1dspL <- function(x, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- OSP(Ls.path1, Ls.path2, ...)
    dspL <- dediag(TP, NA)[upper.tri(TP)]
    tabulate(match(dspL, x),length(x))
  }

  b2dspL <- function(x, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- ISP(Ls.path1, Ls.path2, ...)
    dspL <- dediag(TP, NA)[upper.tri(TP)]
    tabulate(match(dspL, x),length(x))
  }

  nspL <- function(x, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- UTP(Ls.path1, Ls.path2, ...)
    L.base[L.base==1] <- NA # I.e., those with base=1 don't count at all.
    nspL <- dediag((1-L.base)*TP, NA)[upper.tri(TP)]
    tabulate(match(nspL, x),length(x))
  }


  despL <- function(x, type, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- type(Ls.path1, Ls.path2, ...)
    L.base[L.base==0] <- NA # I.e., those with base=0 don't count at all.
    espL <- dediag(L.base*TP, NA)
    tabulate(match(espL, x),length(x))
  }

  ddspL <- function(x, type, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- type(Ls.path1, Ls.path2, ...)
    dspL <- dediag(TP, NA)
    tabulate(match(dspL, x),length(x))
  }

  dnspL <- function(x, type, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    TP <- type(Ls.path1, Ls.path2, ...)
    L.base[L.base==1] <- NA # I.e., those with base=1 don't count at all.
    nspL <- dediag((1-L.base)*TP, NA)
    tabulate(match(nspL, x),length(x))
  }

  log1mexp <- statnet.common::log1mexp

  GW <- function(decay, n){
    i <- 1:n
    exp(decay + log1mexp(-log1mexp(decay) * i))
  }

  dgwespL <- function(decay, n, type, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- despL(1:n, type, L.base, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  dgwdspL <- function(decay, n, type, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- ddspL(1:n, type, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  dgwnspL <- function(decay, n, type, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- dnspL(1:n, type, L.base, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  gwespL <- function(decay, n, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- espL(1:n, L.base, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  gwdspL <- function(decay, n, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- dspL(1:n, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  gwnspL <- function(decay, n, L.base, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- nspL(1:n, L.base, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  gwb1dspL <- function(decay, n, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- b1dspL(1:n, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  gwb2dspL <- function(decay, n, Ls.path1, Ls.path2=Ls.path1, ...){
    w <- GW(decay,n)
    sp <- b2dspL(1:n, Ls.path1, Ls.path2, ...)
    sum(w*sp)
  }

  ctrl <- control.simulate.formula(MCMC.burnin=1, MCMC.interval=1)
  decays <- c(0, 0.5, 20, 100)
  mkdesc <- function(type, decay, sptxt) sprintf("Multilayer dgw*sp statistics for %s networks with decay=%f %s", type, decay, sptxt)

  n <- 5
})
