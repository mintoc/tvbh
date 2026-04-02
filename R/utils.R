##----------------------------
## Functions to fit
## time-varying Beverton-Holt via Extended Kalman Filter, TMB, BSSM
## CM: 23/4/2023 
##----------------------------
library(TMB)
## eKF code

Zf <- function(x, fec, s0, tau){
    q <- exp(x[1])
    p <- exp(x[2])
    yhat <- -log(p/q * (exp(q * tau) - 1) + exp(q*tau)/(fec * s0))
    return(yhat)
}

## from chain rule, check with
## lnr_expr <- expression(-log(exp(lnp)/exp(lnq) * (exp(exp(lnq) * tau) - 1) + exp(exp(lnq) * tau)/(fec * s)))
## D(lnr_expr, "lnp")
## D(lnr_expr, "lnq")

ddlnq <- function(lnq, lnp, fec, s0, tau) {
  q <- exp(lnq)
  p <- exp(lnp)
  eqt <- exp(q * tau)
  u <- (p/q) * (eqt - 1) + (eqt / (fec * s0))
  res <- -(1/u) *(-(p/q) * (eqt - 1) + (p * tau * eqt) + (eqt * tau * q) / (fec * s0))
  return(res)
}  

ddlnp <- function(lnq, lnp, fec, s0, tau) {
  q <- exp(lnq)
  p <- exp(lnp)
  eqt <- exp(q * tau)
  res <- -(p / q) * (eqt - 1)/((p / q) * (eqt - 1) + eqt / (fec * s0))
  return(res)
}

Zprimef <- function(x, fec, s0, tau){
    lnq <- x[1]
    lnp <- x[2]
    ddlnq0 <- ddlnq(lnq = lnq, lnp = lnp, fec, s0, tau)
    ddlnp0 <- ddlnp(lnq = lnq, lnp = lnp, fec, s0, tau)
    return(matrix(c(as.numeric(ddlnq0), as.numeric(ddlnp0)), nrow = 1))
}

bh_ekf <- function(mod, fec, data, tau){
    y <- c(NA_real_, log(data$Recruits)) ## easier for initial state and subsequent indexing
    s <- c(NA_real_, data$SSB) ## aligned with r
    n <- length(y)
    H <- mod$H
    T <- mod$T; R <- mod$R; Q <- mod$Q
    a0 <- mod$a0
    P0 <- mod$P0
    ## dimension of state vector
    m <- length(a0)
    ## predicted state a at time t given data to time t-1 and
    ## updated state at time t given data to time t
    attm1 <- at <- matrix(0, nc = n, nr = m)
    F <- matrix(0, nc = n, nr = 1)
    Pttm1 <- Pt <- array(0, dim = c(m, m, n))
    ## initial state vector
    at[,1] <- a0
    Pt[,,1] <- P0
    ## innovation residuals
    yresid <- rep(NA_real_, length(y))
    ## log-likelihood
    ll <- rep(0,n)
    for(i in 2:n){
        ## prediction
        attm1[,i] <- T %*% at[,i-1]###
        Pttm1[,,i] <- T %*% Pt[,,i-1] %*% t(T) + Q
        ## update
        Z1 <- Zprimef(attm1[,i], fec, s[i], tau)
        ##ytilde <- y[i] - Zf(attm1[,i]) + Zprimef(attm1[,i]) %*% attm1[,i]
        ## innovation residual
        yresid[i] <- y[i] - Zf(attm1[,i], fec, s[i], tau = tau)
        ## innovation/residual covariance
        F[i] <- Z1 %*% Pttm1[,,i] %*% t(Z1) + H
        ## Kalman gain
        K <- Pttm1[,,i] %*% t(Z1) %*% solve(F[i])
        ## 
        ## updated state
        at[,i] <- attm1[,i] +  K %*% yresid[i]
        ## usual form
        ##Pt[,,i] <- Pttm1[,,i] - K %*% Z1 %*% Pttm1[,,i]
        ## Joseph form
        IKZ <- diag(m) - K %*% Z1
        Pt[,,i] <- IKZ %*% Pttm1[,,i] %*% t(IKZ) + K %*% H %*% t(K)        
        ## F is scalar so no need for determinant here
        ##ll[i] <- -1/2 * log(F[i]) - 1/2 * t(yresid[i]) %*% solve(F[i]) %*% (yresid[i])
        ll[i] <- -1/2 * (log(2 * pi) + log(F[i]) + (yresid[i]^2)/F[i])
    }
    ## negative log-likelihood
    nll <- -sum(ll)
    res <- list(at = at, Pt = Pt, attm1 = attm1, F = F, Pttm1 = Pttm1, yresid = yresid, nll = nll)
    return(res)
}

## negative log likelihood
nll_ekf <- function(theta, fec, data, mod, tau){
    mod1 <- build(theta, mod)
    filt <- bh_ekf(mod = mod1, fec, data, tau)
    nll <- filt$nll
    rm(list = c("filt", "mod1"))
    return(nll)
}

## FIXED INTERVAL SMOOTHER
my_ks <- function(mod, at, Pt, Pttm1){
    ## section 3.6.2 of Harvey
    n <- length(at[1,])
    T <- mod$T;
    ## dimension of state vector
    m <- length(at[,1])
    ## predicted state a at time t given data to time t-1 and
    ## updated state at time t given data to time t
    atT <- matrix(0, nc = n, nr = m)
    PtT <- array(0, dim = c(m, m, n))
    ## last smoothed state is filtered state
    atT[,n] <- at[,n]
    PtT[,,n] <- Pt[,,n]
    for(i in (n-1):1){
        Pstar <- Pt[,,i] %*% t(T) %*% solve(Pttm1[,,i+1])
        atT[,i] <- at[,i] + Pstar %*% (atT[,i+1] - T %*% at[,i])
        PtT[,,i] <- Pt[,,i] + Pstar %*% (PtT[,,i+1] - Pttm1[,,i+1]) %*% t(Pstar)
    }
    res <- list(atT = atT, PtT = PtT)
    return(res)
}

## TMB CODE
compile("tvbh.cpp")
dyn.load(dynlib("tvbh"))

fit_bh_tv <- function(data, fec, tau){
    s <- data$SSB
    r <- data$Recruits
    year <- data$Year
    n <- length(year)
    starts <- get_start(data, fec = fec, tau = tau)
    ##print(starts["fec0"])
    ##fec <- as.numeric(10 * 1/b_bh)
    tau <- 1
    ##
    obj <- MakeADFun(
        data = list(ssb = s,
                    y = log(r),
                    tau = tau,
                    fec = fec),
        parameters = list(
            lnq = rep(starts["lnq0"], n),
            lnsdq = log(starts["sd0"]),
            lnp = rep(starts["lnp0"], n),
            lnsdp = log(starts["sd0"]),
            lnsde = log(starts["sd0"])
        ),
        ##map = list(lnsdq = factor(NA), lnsdrs = factor(NA)),
        random = c("lnq", "lnp"),
        DLL = "tvbh",
        silent = TRUE)
    ##
    opt <- try(  
        optim(par = obj$par,
              fn = obj$fn,
              gr = obj$gr,
              method = "BFGS",
              hessian = TRUE),
        silent = TRUE)
    if(class(opt) != "try-error"){
        rep <- sdreport(obj)
        srep <- summary(rep)
        rm(rep)
        lnq <- as.data.frame(srep[rownames(srep) == "lnq", ])
        names(lnq)[names(lnq) == "Std. Error"] <- "SE"
        names(lnq)[names(lnq) == "Estimate"] <- "est"
        qhat <- data.frame(qhat_tmb = exp(lnq$est))
        qhat$qlwr_tmb <- exp(lnq$est - 2 * lnq$SE)
        qhat$qupr_tmb <- exp(lnq$est + 2 * lnq$SE)
        qhat$year <- year
        ## HERE!
        lnp <- as.data.frame(srep[rownames(srep) == "lnp", ])
        names(lnp)[names(lnp) == "Std. Error"] <- "SE"
        names(lnp)[names(lnp) == "Estimate"] <- "est"
        phat <- data.frame(phat_tmb = exp(lnp$est))
        phat$plwr_tmb <- exp(lnp$est - 2 * lnp$SE)
        phat$pupr_tmb <- exp(lnp$est + 2 * lnp$SE)
        phat$year <- year
    }else{
        qhat <- data.frame(qhat_tmb = NA_real_, qlwr_tmb = NA_real_, qupr_tmb = NA_real_, year = year)
        phat <- data.frame(phat_tmb = NA_real_, plwr_tmb = NA_real_, pupr_tmb = NA_real_, year = year)
        opt <- NA_real_
        srep <- NA_real_
    }
    return(list(opt = opt, qhat = qhat, phat = phat, srep = srep))
}

## q-varying only version
compile("tvbh_qvary.cpp")
dyn.load(dynlib("tvbh_qvary"))

fit_bh_tv_q_only <- function(data, fec, tau){
    s <- data$SSB
    r <- data$Recruits
    year <- data$Year
    n <- length(year)
    starts <- get_start(data, fec = fec, tau)
    tau <- 1
    ##
    obj <- MakeADFun(
        data = list(ssb = s,
                    y = log(r),
                    tau = tau,
                    fec = fec),
        parameters = list(
            lnq = rep(starts["lnq0"], n),
            lnsdq = log(0.1),
            lnp = starts["lnp0"],
            lnsde = log(starts["sd0"])
        ),
        random = c("lnq"),
        DLL = "tvbh_q_only",
        silent = TRUE)
    ##
    opt <- try(optim(par = obj$par,
                     fn = obj$fn,
                     gr = obj$gr,
                     method = "BFGS",
                     hessian = TRUE),
               silent = TRUE)
    if(class(opt) != "try-error"){
        rep <- sdreport(obj)
        srep <- summary(rep)
        rm(rep)
        lnq <- as.data.frame(srep[rownames(srep) == "lnq", ])
        names(lnq)[names(lnq) == "Std. Error"] <- "SE"
        names(lnq)[names(lnq) == "Estimate"] <- "est"
        qhat <- data.frame(qhat_tmb = exp(lnq$est))
        qhat$qlwr_tmb <- exp(lnq$est - 2 * lnq$SE)
        qhat$qupr_tmb <- exp(lnq$est + 2 * lnq$SE)
        qhat$year <- year
        ## HERE!
        lnp <- as.data.frame(t(srep[rownames(srep) == "lnp", ]))
        names(lnp)[names(lnp) == "Std. Error"] <- "SE"
        names(lnp)[names(lnp) == "Estimate"] <- "est"
        phat <- data.frame(phat_tmb = exp(lnp$est))
        phat$plwr_tmb <- exp(lnp$est - 2 * lnp$SE)
        phat$pupr_tmb <- exp(lnp$est + 2 * lnp$SE)
        phat <- cbind(phat, year)
    }else{
        qhat <- data.frame(qhat_tmb = NA_real_, qlwr_tmb = NA_real_, qupr_tmb = NA_real_, year = year)
        phat <- data.frame(phat_tmb = NA_real_, plwr_tmb = NA_real_, pupr_tmb = NA_real_, year = year)
        opt <- NA_real_
        srep <- NA_real_
    }
    return(list(opt = opt, qhat = qhat, phat = phat, srep = srep))
}


## p-varying only version
compile("tvbh_pvary.cpp")
dyn.load(dynlib("tvbh_pvary"))

fit_bh_tv_p_only <- function(data, fec, tau){
    s <- data$SSB
    r <- data$Recruits
    year <- data$Year
    n <- length(year)
    starts <- get_start(data, fec = fec, tau = tau)
    tau <- 1
    ##
    obj <- MakeADFun(
        data = list(ssb = s,
                    y = log(r),
                    tau = tau,
                    fec = fec),
        parameters = list(
            lnq = starts["lnq0"],
            lnp = rep(starts["lnq0"], n),
            lnsdp = log(0.1),
            lnsde = log(starts["sd0"])
        ),
        random = c("lnp"),
        DLL = "tvbh_p_only",
        silent = TRUE)
    ##
    opt <- try(optim(par = obj$par,
                     fn = obj$fn,
                     gr = obj$gr,
                     method = "BFGS",
                     hessian = TRUE),
               silent = TRUE)
    if(class(opt) != "try-error"){
        rep <- sdreport(obj)
        srep <- summary(rep)
        rm(rep)
        lnq <- as.data.frame(t(srep[rownames(srep) == "lnq", ]))
        names(lnq)[names(lnq) == "Std. Error"] <- "SE"
        names(lnq)[names(lnq) == "Estimate"] <- "est"
        qhat <- data.frame(qhat_tmb = exp(lnq$est))
        qhat$qlwr_tmb <- exp(lnq$est - 2 * lnq$SE)
        qhat$qupr_tmb <- exp(lnq$est + 2 * lnq$SE)
        qhat <- cbind(qhat, year)
        ## HERE!
        lnp <- as.data.frame(srep[rownames(srep) == "lnp", ])
        names(lnp)[names(lnp) == "Std. Error"] <- "SE"
        names(lnp)[names(lnp) == "Estimate"] <- "est"
        phat <- data.frame(phat_tmb = exp(lnp$est))
        phat$plwr_tmb <- exp(lnp$est - 2 * lnp$SE)
        phat$pupr_tmb <- exp(lnp$est + 2 * lnp$SE)
        phat <- cbind(phat, year)
        phat$year <- year        
    }else{
        qhat <- data.frame(qhat_tmb = NA_real_, qlwr_tmb = NA_real_, qupr_tmb = NA_real_, year = year)
        phat <- data.frame(phat_tmb = NA_real_, plwr_tmb = NA_real_, pupr_tmb = NA_real_, year = year)
        opt <- NA_real_
        srep <- NA_real_
    }
    return(list(opt = opt, qhat = qhat, phat = phat, srep = srep))
}

## static version
compile("bh_static.cpp")
dyn.load(dynlib("bh_static"))


## function to calculate the deviance for bssm model fit
get_deviance_bssm_mcmc <- function(model, fit, particles = 10){
    posterior <- fit$posterior
    theta <- fit$theta
    ll <- sapply(1:nrow(theta), function(z){
        model$theta[] <- theta[z,]
        ll_smooth <-  particle_smoother(model, particles = particles, method = "psi")$logLik
        mcmc_static$posterior[z] - dnorm(exp(par$log_H.sd0), 0, 2, 1) - ll
    })
    return(list(D = -2 * ll))
}

DIC <- function(fit, prior){
    ## extract the marginal log likelihood
    log_posterior <- fit$posterior
    ## extract the prior
    log_prior <- apply(fit$theta, 1, function(z){prior(z)})
    ## extract the weights
    wts <- rep(fit$weights[, 1], times = fit$counts)
    ##
    log_like_short <- log_posterior - log_prior
    log_like_long <- rep(log_like_short, times = fit$counts)
    idx <- which(wts > 0)
    wts <- wts[idx]
    log_like_long <- log_like_long[idx]
    D <- -2 * log_like_long
    pD <- 1/2 * weighted_var(D, wts)
    dic <- weighted_mean(D, wts) + pD
    return(dic)
}

get_start <- function(s, r, ager, fec = 100, srmodel) {
    if(srmodel == "bevholt"){
        ## glm fit
        fit <- glm(I(r/s) ~ s, family = Gamma)
        alpha0 <- as.numeric(coef(fit)[2])
        beta0 <- as.numeric(coef(fit)[1])
        if(alpha0 < 0 | beta0 < 0){
            ## assume reach 90% of maximal recruitment at median ssb
            alpha0 <- as.numeric(1/quantile(r, 0.5))
            beta0 <- median(s) * (alpha0/0.9 - alpha0)
        }
        q0 <- log(fec * beta0) / ager
        p0 <- alpha0 * q0 / (exp(q0 * ager) - 1)
    }
    if(srmodel == "ricker"){
        ## lm fit
        f <- log(rep(fec, length(r)))
        fit <- nls(I(log(r/s)) ~ a + b*s + f, 
                   start = list(a = 1, b = -0.1), 
                   algorithm = "port", 
                   upper = list(a = Inf, b = -1e-8)) # b must be negative
        ##fit <- lm(I(log(r/s)) ~ s, offset = log(rep(fec, length(r))))
        q0 <- as.numeric(-coef(fit)["a"] / ager)
        p0 <- as.numeric(-coef(fit)["b"] / ager)
        ## usual parameterisation
        alpha0 <- exp(-q0 * ager)
        beta0 <- p0 * ager
    }
    ##
    res <- c(q0 = q0, p0 = p0, alpha0 = alpha0, beta0 = beta0)
    return(res)
}

## TMB RICKER CODE
compile("ricker_static.cpp")
dyn.load(dynlib("ricker_static"))

compile("tvricker_qvary.cpp")
dyn.load(dynlib("tvricker_qvary"))

compile("tvricker_pvary.cpp")
dyn.load(dynlib("tvricker_pvary"))

