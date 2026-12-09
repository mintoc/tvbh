##--------------------------
## Simulated data and fits 
## CM: 9/9/24
## 25-Feb-2026 updated to run on latest code
##--------------------------

library(ggplot2); theme_set(theme_bw())
library(viridis)

##------------
## SIMULATION 
##------------

## steepness - forms sr typologies here
h <- c(0.4, 0.7, 0.9)

## 1/a is maximum recruitment
a <- 1/80

## S0 - value we want for unfished biomass
S0 <- 300

## define the SPRF0 to result in that unfished biomass
phi0 <- a * S0 / (1 - (1 - h)/(4 * h))

## define b 1/b is the slope at the origin
b <- (phi0 - h * phi0) / (4 *h)

## check S0 is correct
(phi0 - b)/a

## visualise contrast and steepness

sr <- contrast <- list()

for(i in 1:length(b)){
    ## sr curve
    S <- seq(0, S0, length = 100)
    R <- S / (a * S + b[i])
    sr[[i]] <- data.frame(S = S, R = R, Steepness = h[i])
    ## contrast
    ## unfished equilibrium recruitment
    R0 <- (phi0[i] - b[i])/(a * phi0[i])
    ## boundaries for the contrast box
    all_x <- c(0, S0, S0, 0)
    all_y <- c(0, 0, 1.2 * R0, 1.2 * R0) ## so asymptote not at top
    all_df <- data.frame(x = all_x, y = all_y, Steepness = h[i], Contrast = "Full")
    ## lower
    lower_x <- c(0, S0/2, S0/2, 0)
    lower_y <- c(0, 0, 1.2 * R0, 1.2 * R0)
    lower_df <- data.frame(x = lower_x, y = lower_y, Steepness = h[i], Contrast = "Lower")    
    ## upper
    upper_x <- c(S0/2, S0, S0, S0/2)
    upper_y <- c(0, 0, 1.2 * R0, 1.2 * R0)
    upper_df <- data.frame(x = upper_x, y = upper_y, Steepness = h[i], Contrast = "Upper")
    contrast[[i]] <- rbind(all_df, lower_df, upper_df)
}

sr_df <- do.call(rbind, sr)

## repeat for each level of contrast
sr_df <- rbind(data.frame(sr_df, Contrast = "Full"),
               data.frame(sr_df, Contrast = "Lower"),
               data.frame(sr_df, Contrast = "Upper"))


contrast_df <- do.call(rbind, contrast)

sr_df$Contrast <- factor(sr_df$Contrast, levels = c("Lower", "Upper", "Full"))
contrast_df$Contrast <- factor(contrast_df$Contrast, levels = c("Lower", "Upper", "Full"))

pdf("../../../tex/Ecology/final/main/figures/Fig_2_bh_sr_steepness_contrast.pdf", height = 7, width = 8)
ggplot(sr_df, aes(x = S, y = R)) +
    geom_line() + 
    facet_grid(Steepness ~ Contrast, labeller = label_both, scales = "free_y") +
    geom_polygon(data = contrast_df, aes(x = x, y = y), fill = "#FF000040") +
    xlab("Spawner biomass") +
    ylab("Recruitment") +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
dev.off()

## note only h, S0 and a define scenarios
scen <- data.frame(h, a, b, phi0, S0)

scen$tau <- 1

## expand grid for dataframes
expand.grid.df <- function(...) Reduce(function(...) merge(..., by=NULL), list(...))

## 50 iterations per scenario
niter <- 50
sim_df <- expand.grid.df(scen,
                         expand.grid(
                             fec_true = 100, ## fecundity
                             sde = c(0.2, 0.4),
                             sdlnq = c(0, 0.1, 0.2),
                             sdlnp = c(0, 0.1, 0.2),
                             contrast = c("lower", "upper", "full"),
                             n = c(40, 80),
                             iter = 1:niter))

sim_df <- subset(sim_df, !(sdlnq > 0 & sdlnp > 0))

sim_df$ID <- 1:nrow(sim_df)

## list to hold the simulated series
sim_list <- list()

for(i in 1:nrow(sim_df)){
    print(i)
    pars <- sim_df[i,]
    set.seed(pars$iter)
    ## fecundity
    fec <- pars$fec_true
    ## age at recruitment
    tau <- pars$tau
    ## main parameters
    a <- pars$a ## 1/a is maximal recruitment
    b <- pars$b ## 1/b is slope at origin
    ## mortality terms
    ## density-independent mortality
    q <- log(b * fec)/tau
    ## density-dependent mortality
    p <- a * q / (exp(q * tau) - 1)
    ## check
    ## p/q * (exp(q * tau) - 1) ## should be a
    ## exp(q * tau)/fec ## should be b
    ##
    n <- pars$n
    year <- 1:n    
    ##
    sde <- pars$sde
    ## process sds
    sdlnq <- pars$sdlnq
    sdlnp <- pars$sdlnp
    ##
    lnq0 <- log(q)    
    lnp0 <- log(p)
    ##
    ## process deviations
    eta_lnq <- cumsum(rnorm(n, 0, sdlnq))
    eta_lnp <- cumsum(rnorm(n, 0, sdlnp))
    ## time-varying pars - centred on lnq0 or lnp0
    lnqt <- lnq0 + (eta_lnq - mean(eta_lnq)) 
    lnpt <- lnp0 + (eta_lnp - mean(eta_lnp))
    ##
    qt <- exp(lnqt)
    pt <- exp(lnpt)
    ## ensure that the mean is q
    qt <- qt/mean(qt) * q
    pt <- pt/mean(pt) * p
    ##
    at <- pt/qt * (exp(qt * tau) - 1)
    bt <- exp(qt * tau)/fec
    ## max and min ssb from contrast
    contrast <- pars$contrast
    sprf0 <- pars$phi0    
    S0 <- (sprf0 - b)/a
    ##
    if(contrast == "lower"){        
        mins <- 0
        maxs <- S0/2
    }
    if(contrast == "upper"){
        mins <- S0/2
        maxs <- S0
    }
    if(contrast == "full"){
        mins <- 0
        maxs <- S0
    }
    ## uniform distribution on s
    s <- runif(n, mins, maxs)
    r <- rlnorm(n, meanlog = log(1/(at + bt/s)), sdlog = sde)
    ##
    dat <- data.frame(s, r, qt, pt, year = 1:n)
    rownames(pars) <- NULL
    dat <- cbind(dat, pars)
    ##timeseries <- rbind(timeseries, dat)
    sim_list[[i]] <- dat
    rm(dat)
}

timeseries <- do.call(rbind, sim_list)

library(viridis)

## visualise some sr examples
pdf("../../../tex/Ecology/final/appendices/figures/sr_sim_visualisation_new.pdf", height = 6, width = 9)
for(j in h){
    for(i in c(0.2, 0.4)){
        ##p <- ggplot(subset(timeseries, h == j & iter == 1 & sde == i & n == 40),
        p <- ggplot(subset(timeseries, h == j & iter == 2 & sde == i & n == 40),
                    aes(x = s, y = r, colour = year)) +
            geom_point() +
            ##geom_hline(data = qmeans, aes(yintercept = qmean)) +
            facet_grid(contrast ~ sdlnq + sdlnp, labeller = label_both) +
            scale_colour_viridis() +
            xlab("Spawner biomass") +
            ylab("Recruitment") +
            ggtitle(paste("steepness =", j, "; sde =", i)) +
            theme(legend.position = "bottom")
        print(p)
    }
}
dev.off()

##------------
## ESTIMATION
##------------
## load in the estimation code for eKF and TMB
source("utils.R")

## BSSM code
library(bssm)
library(dplyr)
library(diagis)

## create shared library for BSSM fit 
Rcpp::sourceCpp("ppm_bssm.cpp")
pntrs <- create_xptrs()

## containers for results
m <- nrow(sim_df)

names_df <- expand.grid(c("q", "p"), c("hat_ekf", "hat_tmb", "hat_bssm"))

new_names <- apply(names_df, 1, paste, collapse = "")

new_names <- new_names[order(new_names)]

timeseries[, new_names] <- NA

## slots for information criteria
names <- expand.grid(method = c("ekf", "tmb"),
                     ic = c("aic", "bic"),
                     model = c("static", "qvary", "pvary"))

names <- rbind(names,
               expand.grid(method = "bssm", ic = "dic", model = c("static", "qvary", "pvary")))

sim_df[, apply(names, 1, paste, collapse = "_")] <- NA

## variables to remove at end of each iteration
vars2remove <- c("dat", "fec0", "starts", "mod", "build", "f0", "f1", "f2", "ic_idx", "best", "smooth0", "smooth1", "smooth2", "smooth", "initial_theta_static", "initial_theta_qvary", "initial_theta_pvary", "known_params_static", "known_params_q_or_p_vary", "known_tv_params", "model", "mcmc_static", "dic", "mcmc_qvary", "states1", "mcmc_pvary", "states2", "states", "s", "r", "year", "n", "tau", "obj0", "opt0", "srep", "srep_df0", "obj1", "opt1", "srep_df1", "obj2", "opt2", "srep_df2")

## track progress in a file
cat("", file = "progress.txt")

time0 <- Sys.time()

## prior on sd of initial log state ekf and bssm
prior_sd <- 1
## variance of proposal distribution
S_diag <- 0.1
for(j in 1:m){
    set.seed(j)
    print(j)
    ##
    idx <- which(timeseries$ID == j)
    dat <- timeseries[idx,]
    dat$SSB <- dat$s
    dat$Recruits <- dat$r
    dat$Year <- dat$year
    ## pretend fec known
    fec0 <- unique(dat$fec_true)
    tau <- dat$tau[1]
    starts <- try(get_start(s = dat$SSB, r = dat$Recruits, fec = fec0, ager = tau, srmodel = "bevholt"), silent = TRUE)
    if(class(starts) == "try-error") next
    ## with(dat, plot(SSB, r, xlim = c(0, max(SSB)), ylim = c(0, max(r))))
    ## curve(1/(starts["alpha0"] + starts["beta0"]/x), add = TRUE)
    sd0e <- 0.2 ## starting value for observation error
    sd0p <- 0.2 ## starting value for process error
    ##~~~~~~~~~~~~~
    ## eKF fits
    ##~~~~~~~~~~~~~
    ##--------------
    ## STATIC MODEL
    ##--------------
    mod <- list(H = matrix(sd0e^2),
                T = diag(2),
                Q = diag(2),
                a0 = c(log(starts["q0"]), log(starts["p0"])),
                P0 = diag(2) * prior_sd) ## initialisation variance smaller than linear due exp(exp(lnq))
    ## build function
    ## no process variation
    build <- function(theta, mod){
        mod$Q[1,1] <- 1e-8
        mod$Q[2,2] <- 1e-8
        mod$H[1,1] <- exp(theta[1])^2
        return(mod)
    }
    ## fit
    f0 <- try(optim(
        par = log(sd0e),
        fn = nll_ekf,
        fec = fec0,
        mod = mod,
        data = dat,
        tau = tau,
        control = list(maxit = 1e3),
        method = "BFGS"),
        silent = TRUE)
    if(class(f0) != "try-error"){
        if(f0$convergence == 0){
            sim_df$ekf_aic_static[j] <- 2 * f0$value + 2 * 3
            sim_df$ekf_bic_static[j] <- 2 * f0$value + log(nrow(dat)) * 3
            ## smoothed states
            mod_hat <- build(f0$par, mod)
            filt <- bh_ekf(mod = mod_hat, fec0, data = dat, tau = tau)
            smooth0 <- my_ks(mod_hat, at = filt$at, Pt = filt$Pt, Pttm1 = filt$Pttm1)
        }
    }
    ##--------
    ## q-vary 
    ##--------
    build <- function(theta, mod){
        mod$Q[1,1] <- exp(theta[1])^2 ## so thetas are log sds
        mod$Q[2,2] <- 1e-8
        mod$H[1,1] <- exp(theta[2])^2 
        return(mod)
    }
    ##
    f1 <- try(optim(
        par = log(c(sd0e, sd0p)),
        fn = nll_ekf,
        fec = fec0,
        mod = mod,
        data = dat,
        tau = tau,
        control = list(maxit = 1e3),
        method = "BFGS"),
        silent = TRUE)
    ##
    if(class(f1) != "try-error" ){
        ## sometimes matrix is singular so calculating all pieces first
        ## smoothed states
        mod_hat <- build(f1$par, mod)
        filt <- bh_ekf(mod = mod_hat, fec0, data = dat, tau = tau)
        smooth1 <- try(my_ks(mod_hat, at = filt$at, Pt = filt$Pt, Pttm1 = filt$Pttm1), silent = TRUE)
        if(f1$convergence == 0 & class(smooth1) != "try-error"){
            sim_df$ekf_aic_qvary[j] <- 2 * f1$value + 2 * 4
            sim_df$ekf_bic_qvary[j] <- 2 * f1$value + log(nrow(dat)) * 4
        }
    }
    ##--------
    ## p-vary 
    ##--------
    build <- function(theta, mod){
        mod$Q[1,1] <- 1e-8
        mod$Q[2,2] <- exp(theta[1])^2 
        mod$H[1,1] <- exp(theta[2])^2 
        return(mod)
    }
    ##
    f2 <- try(optim(
        par = log(c(sd0e, sd0p)),
        fn = nll_ekf,
        fec = fec0,
        mod = mod,
        data = dat,
        tau = tau,
        control = list(maxit = 1e3),
        method = "BFGS"),
        silent = TRUE)
    ##
    if(class(f2) != "try-error" ){
        ## smoothed states
        mod_hat <- build(f2$par, mod)
        filt <- bh_ekf(mod = mod_hat, fec0, data = dat, tau = tau)
        smooth2 <- try(my_ks(mod_hat, at = filt$at, Pt = filt$Pt, Pttm1 = filt$Pttm1), silent = TRUE)
        ##
        if(f2$convergence == 0 & class(smooth2) != "try-error"){
            sim_df$ekf_aic_pvary[j] <- 2 * f2$value + 2 * 4
            sim_df$ekf_bic_pvary[j] <- 2 * f2$value + log(nrow(dat)) * 4
        }
    }
    ## get best ekf model
    ic_idx <- grep(paste0("^", "ekf_aic"), names(sim_df))
    best <- apply(sim_df[j, ic_idx], 1, function(z){
        if(all(is.na(z))){
            3
        }else{
            which.min(z)-1 ## as smooths start at 0
        }
    })
    ## and the best fitting states
    if(best == 3){
        ## all are unconverged - left as NA's
    }else{
        smooth <- get(paste0("smooth", best))
        if(class(smooth) == "try-error"){
            dat$qhat_ekf <- NA
            dat$phat_ekf <- NA
        }else{
            dat$qhat_ekf <- exp(smooth$atT[1,-1])
            dat$phat_ekf <- exp(smooth$atT[2,-1])
        }
    }
    ##~~~~~~~
    ## BSSM
    ##~~~~~~~
    ##-------------
    ## BSSM STATIC
    ##-------------
    initial_theta_static <- c(
        ln_H = log(sd0e),
        lnq  = as.numeric(log(starts["q0"])),
        lnp  = as.numeric(log(starts["p0"]))
    )
    ## known parameters and priors
    known_params_static <- c(tau = tau,
                             fec = fec0,
                             lnq_mu  = log(starts["q0"]),
                             lnq_sd  = prior_sd, 
                             lnp_mu  = log(starts["p0"]),
                             lnp_sd  = prior_sd
                             )
    known_tv_params <- matrix(dat$SSB)
    ## proposal distribution
    S_static <- diag(rep(S_diag, length(initial_theta_static)))
    ##
    model <- ssm_nlg(y = log(dat$Recruits),
                     a1 = pntrs$a0_fn,
                     P1 = pntrs$P0_fn, 
                     Z = pntrs$Z_fn_bh_static,
                     H = pntrs$H_fn,
                     T = pntrs$T_fn,
                     R = pntrs$R0_fn, 
                     Z_gn = pntrs$Z_gn_bh_static,
                     T_gn = pntrs$T_gn,
                     theta = initial_theta_static,
                     log_prior_pdf = pntrs$log_prior_pdf_static,
                     known_params = known_params_static,
                     known_tv_params = known_tv_params,
                     n_states = 1,
                     n_etas = 1)
    mcmc_static <- try(run_mcmc(model, particles = 50, iter = 1e4, mcmc_type = "is2", sampling_method = "psi", verbose = FALSE, S = S_static, target_acceptance = 0.35), silent = TRUE)
    ##
    if(class(mcmc_static) != "try-error"){
        dic <- try(DIC(mcmc_static, prior = log_prior_pdf_static), silent = TRUE)
        if(class(dic) != "try-error" & !is.nan(dic)){
            sim_df$bssm_dic_static[j] <- dic
            tmp <- summary(mcmc_static)
            states0 <- rbind(
                tmp[tmp$variable == "lnq", ][rep(1, dat$n[1]),],
                tmp[tmp$variable == "lnp", ][rep(1, dat$n[1]),])
            states0$time <- rep(1:dat$n[1], 2)
        }
    }
    ##-------------
    ## BSSM q vary
    ##-------------
    initial_theta_qvary <- c(
        ln_H = log(sd0e),
        ln_R  = log(sd0p),
        lnp  = as.numeric(log(starts["p0"]))
    )
    ##
    known_params_q_or_p_vary <- c(tau = tau,
                                  fec = fec0,
                                  lnq_mu  = log(starts["q0"]),
                                  lnq_sd  = prior_sd, 
                                  lnp_mu  = log(starts["p0"]),
                                  lnp_sd  = prior_sd
                                  )
    ## proposal distribution
    S_qvary <- diag(rep(S_diag, length(initial_theta_qvary)))
    ##
    model <- ssm_nlg(y = log(dat$Recruits),
                     a1 = pntrs$a1_fn,
                     P1 = pntrs$P1_fn, 
                     Z = pntrs$Z_fn_bh_qvary,
                     H = pntrs$H_fn,
                     T = pntrs$T_fn,
                     R = pntrs$R1_fn, 
                     Z_gn = pntrs$Z_gn_bh_qvary,
                     T_gn = pntrs$T_gn,
                     theta = initial_theta_qvary,
                     log_prior_pdf = pntrs$log_prior_pdf_p_or_qvary,
                     known_params = known_params_q_or_p_vary,
                     known_tv_params = known_tv_params,
                     n_states = 1,
                     n_etas = 1,
                     state_names = "lnq")
    mcmc_qvary <- try(run_mcmc(model, particles = 50, iter = 1e4, mcmc_type = "is2", sampling_method = "psi", verbose = FALSE, S = S_qvary, target_acceptance = 0.35), silent = TRUE)
    ##
    if(class(mcmc_qvary) != "try-error"){
        dic <- try(DIC(mcmc_qvary, prior = log_prior_pdf_p_or_qvary), silent = TRUE)
        test <- try(summary(mcmc_qvary, variable = "states"), silent = TRUE)
        if(class(dic) != "try-error" & !is.nan(dic) & class(test) != "try-error"){
            sim_df$bssm_dic_qvary[j] <- dic
            tmp0 <- summary(mcmc_qvary, variable = "states")
            tmp1 <- summary(mcmc_qvary)
            tmp1 <- tmp1[tmp1$variable == "lnp", ]
            rownames(tmp1) <- NULL
            tmp1 <- cbind(variable = tmp1$variable, time = 1:dat$n[1], tmp1[,-1])
            states1 <- rbind(tmp0, tmp1)
        }
    }
    ##-------------
    ## BSSM p vary
    ##-------------
    initial_theta_pvary <- c(
        ln_H = log(sd0e),
        ln_R  = log(sd0p),
        lnq  = as.numeric(log(starts["q0"]))
    )
    ##
    known_params_q_or_p_vary <- c(tau = tau,
                                  fec = fec0,
                                  lnp_mu  = log(starts["p0"]),
                                  lnp_sd  = prior_sd, 
                                  lnq_mu  = log(starts["q0"]),
                                  lnq_sd  = prior_sd
                                  )
    ## proposal distribution
    S_pvary <- diag(rep(S_diag, length(initial_theta_pvary)))
    ##
    model <- ssm_nlg(y = log(dat$Recruits),
                     a1 = pntrs$a1_fn,
                     P1 = pntrs$P1_fn, 
                     Z = pntrs$Z_fn_bh_pvary,
                     H = pntrs$H_fn,
                     T = pntrs$T_fn,
                     R = pntrs$R1_fn, 
                     Z_gn = pntrs$Z_gn_bh_pvary,
                     T_gn = pntrs$T_gn,
                     theta = initial_theta_pvary,
                     log_prior_pdf = pntrs$log_prior_pdf_p_or_qvary,
                     known_params = known_params_q_or_p_vary,
                     known_tv_params = known_tv_params,
                     n_states = 1,
                     n_etas = 1,
                     state_names = "lnp")
    mcmc_pvary <- try(run_mcmc(model, particles = 50, iter = 1e4, mcmc_type = "is2", sampling_method = "psi", verbose = FALSE, S = S_pvary, target_acceptance = 0.35), silent = TRUE)
    ##
    if(class(mcmc_pvary) != "try-error"){
        dic <- try(DIC(mcmc_pvary, prior = log_prior_pdf_p_or_qvary), silent = TRUE)
        test <- try(summary(mcmc_pvary, variable = "states"), silent = TRUE)
        if(class(dic) != "try-error" & !is.nan(dic) & class(test) != "try-error"){
            sim_df$bssm_dic_pvary[j] <- dic
            tmp0 <- summary(mcmc_pvary, variable = "states")
            tmp1 <- summary(mcmc_pvary)
            tmp1 <- tmp1[tmp1$variable == "lnq", ]
            rownames(tmp1) <- NULL
            tmp1 <- cbind(variable = tmp1$variable, time = 1:dat$n[1], tmp1[,-1])
            states2 <- rbind(tmp0, tmp1)
        }
    }
    ## get best bssm model
    ic_idx <- grep(paste0("^", "bssm_dic"), names(sim_df))
    best <- apply(sim_df[j, ic_idx], 1, function(z){
        if(all(is.na(z))){
            3
        }else{
            which.min(z)-1 ## as smooths start at 0
        }
    })
    ## and the best fitting states
    if(best == 3){
        ## all are unconverged
    }else{
        states <- get(paste0("states", best))
        states <- subset(states, time != (dat$n[1] + 1))
        ## might be better of exponentiating this and then taking the mean
        ## do this later
        dat$qhat_bssm <- exp(subset(states, variable == "lnq")$Mean)
        dat$phat_bssm <- exp(subset(states, variable == "lnp")$Mean)
    }
    ##~~~~~~~
    ## TMB
    ##~~~~~~~
    s <- dat$SSB
    r <- dat$Recruits
    year <- dat$Year
    n <- length(year)
    ##------------
    ## TMB static
    ##------------
    obj0 <- MakeADFun(
        data = list(ssb = s,
                    y = log(r),
                    tau = tau,
                    fec = fec0),
        parameters = list(
            lnq = log(starts["q0"]),
            lnp = log(starts["p0"]),
            lnsde = log(sd0e)
        ),
        DLL = "bh_static",
        silent = TRUE)
    ##
    opt0 <- try(  
        optim(par = obj0$par,
              fn = obj0$fn,
              gr = obj0$gr,
              method = "BFGS",
              control = list(maxit = 1e3)),
        silent = TRUE)
    if(class(opt0) != "try-error"){
        if(opt0$convergence == 0){
            sim_df$tmb_aic_static[j] <- 2 * opt0$value + 2 * 3
            sim_df$tmb_bic_static[j] <- 2 * opt0$value + log(nrow(dat)) * 3
            ## states
            srep <- try(summary(sdreport(obj0)), silent = TRUE)
            if(class(srep)[1] != "try-error"){
                srep <- srep[c("lnq", "lnp"), ][rep(c(1, 2), each = dat$n[1]),]
                srep_df0 <- as.data.frame(srep)
                srep_df0$variable <- rownames(srep)
            }else{
                srep_df0 <- expand.grid("Estimate" = NA, "Std. Error" = NA, variable = rep(c("lnq", "lnp"), each = nrow(dat)))
            }
        }
    }
    ##------------
    ## TMB qvary
    ##------------
    obj1 <- MakeADFun(
        data = list(ssb = s,
                    y = log(r),
                    tau = tau,
                    fec = fec0),
        parameters = list(
            lnq = rep(log(starts["q0"]), n),
            lnsdq = log(sd0p),
            lnp = log(starts["p0"]),
            lnsde = log(sd0e)
        ),
        random = c("lnq"),
        DLL = "tvbh_qvary",
        silent = TRUE)
    ##
    opt1 <- try(
        optim(par = obj1$par,
              fn = obj1$fn,
              gr = obj1$gr,
              method = "BFGS",
              control = list(maxit = 1e3)),
        silent = TRUE)
    if(class(opt1) != "try-error"){
        if(opt1$convergence == 0){
            sim_df$tmb_aic_qvary[j] <- 2 * opt1$value + 2 * 4
            sim_df$tmb_bic_qvary[j] <- 2 * opt1$value + log(nrow(dat)) * 4
            ## states
            srep <- try(summary(sdreport(obj1)), silent = TRUE)
            if(class(srep)[1] != "try-error"){
                srepq <- srep[rownames(srep) == "lnq", ]
                srepp <- t(srep[rownames(srep) == "lnp", ])[rep(1, dat$n[1]),]
                ##
                srepq_df <- as.data.frame(srepq)
                srepq_df$variable <- rownames(srepq)
                ##
                srepp_df <- as.data.frame(srepp)
                srepp_df$variable <- "lnp"
                srep_df1 <- rbind(srepq_df, srepp_df)
            }else{
                srep_df1 <- expand.grid("Estimate" = NA, "Std. Error" = NA, variable = rep(c("lnq", "lnp"), each = nrow(dat)))
            }
        }
    }
    ##-----------
    ## TMB pvary 
    ##-----------
    obj2 <- MakeADFun(
        data = list(ssb = s,
                    y = log(r),
                    tau = tau,
                    fec = fec0),
        parameters = list(
            lnq = log(starts["q0"]),
            lnp = rep(log(starts["p0"]), n),
            lnsdp = log(sd0p),
            lnsde = log(sd0e)
        ),
        random = c("lnp"),
        DLL = "tvbh_pvary",
        silent = TRUE)
        ##
    opt2 <- try(  
        optim(par = obj2$par,
              fn = obj2$fn,
              gr = obj2$gr,
              method = "BFGS",
              control = list(maxit = 1e3)),
        silent = TRUE)
    if(class(opt2) != "try-error"){
        if(opt2$convergence == 0){
            sim_df$tmb_aic_pvary[j] <- 2 * opt2$value + 2 * 4
            sim_df$tmb_bic_pvary[j] <- 2 * opt2$value + log(nrow(dat)) * 4
            ## states
            srep <- try(summary(sdreport(obj2)), silent = TRUE)
            if(class(srep)[1] != "try-error"){
                srepp <- srep[rownames(srep) == "lnp", ]
                srepq <- t(srep[rownames(srep) == "lnq", ])[rep(1, dat$n[1]),]
                ##
                srepp_df <- as.data.frame(srepp)
                srepp_df$variable <- rownames(srepp)
                ##
                srepq_df <- as.data.frame(srepq)
                srepq_df$variable <- "lnq"
                srep_df2 <- rbind(srepq_df, srepp_df)
            }else{
                srep_df2 <- expand.grid("Estimate" = NA, "Std. Error" = NA, variable = rep(c("lnq", "lnp"), each = nrow(dat)))
            }
        }
    }
    ## get best tmb model
    ic_idx <- grep(paste0("^", "tmb_aic"), names(sim_df))
    best <- apply(sim_df[j, ic_idx], 1, function(z){
        if(all(is.na(z))){
            3
        }else{
            which.min(z)-1 ## as smooths start at 0
        }
    })
    ## and the best fitting states
    if(best == 3){
        ## all are unconverged
    }else{
        srep_df <- get(paste0("srep_df", best))
        dat$qhat_tmb <- exp(subset(srep_df, variable == "lnq")$Estimate)
        dat$phat_tmb <- exp(subset(srep_df, variable == "lnp")$Estimate)
    }
    ##---------------------
    ## fill in the results
    ##---------------------
    for(nn in new_names){
        timeseries[idx, nn] <- dat[, nn]
    }    
    ##clean up temporary objects in loop
    rm(list = vars2remove)
    gc()
    ## progress
    cat(paste0(j, "/", m, " = ", round(j/m * 100, 2),"% \n"), file = "progress.txt", append = TRUE)
}

time1 <- Sys.time()

time1 - time0

save(list = c("sim_df", "timeseries"), file = paste0("inference_", format(Sys.time(), "%d_%m_%Y"), ".RData"))

##-----------------------
## PARAMETER EFFECT PLOT 
##-----------------------
q <- 5
p <- 1e-8
phi <- 100
tau <- 1
sprf0 <- 6
## signal to noise ratio
snr <- 2
sde <- 0.2
sdq <- sqrt(snr * sde^2)
##
lnq0 <- log(q^2/sqrt(q^2 + sdq^2))
sdlnq <- 0.1

psi <- 0.9 ## highly autocorrelated AR(1) for illustration

n <- 40
year <- 1:n
## draw initial from stationary distribution
aseed <- 12
set.seed(aseed)
lnq <- rnorm(1, log(q), sqrt(sdlnq^2/(1 - psi^2)))
for(j in 2:n){
    lnq[j] <- lnq0 + psi * (lnq[j - 1] - lnq0) + rnorm(1, 0, sdlnq)
}
qt <- exp(lnq)
at <- p/qt * (exp(qt * tau) - 1)
bt <- exp(qt * tau)/phi

maxs <- max(1/at) * sprf0
mins <- 0

s <- seq(mins, maxs, length = 50)

df <- expand.grid(year = year, s = s)
df$at <- at[df$year]
df$bt <- bt[df$year]

df$r <- with(df, 1/(at + bt/s))

rmat <- matrix(df$r, ncol = length(s))

lo <- matrix(0, nrow = 20, ncol = 20)
lo[2:8, 1:9] <- 1
lo[12:18, 1:9] <- 3
lo[1:10, 10:20] <- 2
lo[11:20, 10:20] <- 4
##image(t(lo))

mycex <- 0.7
myphi <- 30
mytheta <- 30

library(shape)

pdf("../../../tex/Ecology/final/main/figures/Fig_1_parameters_effect.pdf", height = 7, width = 7)
layout(lo)
par(mar = c(2, 2, 1, 1))
plot(qt, type = "l", bty = "l", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
mtext(side = 1, text = "Year", line = 1, cex = mycex)
mtext(side = 2, text = "Density-independent mortality rate (q)", line = 1, cex = mycex)
par(xpd = NA)
text(0, 1.11 * max(qt), labels = "(A)")
##legend("topleft", legend = "(A)", bty = "n")
par(mar = c(0, 0.4, 0, 0))
p0 <- persp(x = year, y = s, z = rmat, theta = mytheta, phi = myphi, expand = 0.5, col = "white", border = "darkgrey", lwd = 0.5, xlab = "Year", ylab = "Spawner biomass", zlab = "Recruitment", zlim = c(0, 1.3 * max(df$r)))
## add in slopes at the origin
rmax <- max(df$r)
yi <- year[seq(5, n-5, by = 5)]
for(y in yi){
    tmp <- subset(df, year == y)
    ##si <- c(0, max(tmp$s))
    si <- c(0, tmp$bt[1] / tmp$at[1])
    lines(trans3d(rep(y, 2), si, si/tmp$bt[1], p0), col = 1)
    ## horizontal lines
    si <- c(tmp$bt[1] / tmp$at[1], max(tmp$s))
    lines(trans3d(rep(y, 2), si, 1/tmp$at[1], p0), col = 1)
}
legend("topleft", legend = "(B)", bty = "n")
## arrow
par(new = T)
plot(1, type = "n", axes = F, ann = F)
Arrows(0.5, 1.25, 0.65, 1.25, arr.type = "triangle", arr.length = 0.2)
##-----------
## p varying 
##-----------
snr <- 2
sde <- 0.2
sdp <- sqrt(snr * sde^2)
##
##lnp0 <- log(p^2/sqrt(p^2 + sdp^2)) ## this doesn't look right
lnp0 <- log(p)
sdlnp <- 0.1##sqrt(log(1 + sdq^2/q^2)) ## see sdq.R
## draw initial from stationary distribution
set.seed(aseed)
lnp <- rnorm(1, log(p), sqrt(sdlnp^2/(1 - psi^2)))
for(j in 2:n){
    lnp[j] <- lnp0 + psi * (lnp[j - 1] - lnp0) + rnorm(1, 0, sdlnp)
}
pt <- exp(lnp)
par(mar = c(2, 2, 1, 1))
plot(pt, type = "l", bty = "l", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
mtext(side = 1, text = "Year", line = 1, cex = mycex)
mtext(side = 2, text = "Density-dependent mortality rate (p)", line = 1, cex = mycex)
##legend("topleft", legend = "(C)", bty = "n")
text(0, 1.11 * max(pt), labels = "(C)")
##
at <- pt/q * (exp(q * tau) - 1)
bt <- exp(q * tau)/phi
maxs <- max(1/at) * sprf0
mins <- 0
s <- seq(mins, maxs, length = 50)
df2 <- expand.grid(year = year, s = s)
df2$at <- at[df2$year]
df2$bt <- rep(bt, nrow(df2))
df2$r <- with(df2, 1/(at + bt/s))
rmat2 <- matrix(df2$r, ncol = length(s))
par(mar = c(0, 0.4, 0, 0))
p2 <- persp(x = year, y = s, z = rmat2, theta = mytheta, phi = myphi, expand = 0.5, col = "white", border = "darkgrey", lwd = 0.5, xlab = "Year", ylab = "Spawner biomass", zlab = "Recruitment", zlim = c(0, 1.3 * max(df2$r)))
## add in slopes at the origin
yi <- year[seq(5, n-5, by = 5)]
for(y in yi){
    tmp <- subset(df2, year == y)
    ##si <- c(0, max(tmp$s))
    si <- c(0, tmp$bt[1] / tmp$at[1])
    lines(trans3d(rep(y, 2), si, si/tmp$bt[1], p2), col = 1)
    ## horizontal lines
    si <- c(tmp$bt[1] / tmp$at[1], max(tmp$s))
    ##print(1/tmp$bt[1])
    lines(trans3d(rep(y, 2), si, 1/tmp$at[1], p2), col = 1)
}
legend("topleft", legend = "(D)", bty = "n")
## arrow
par(new = T)
plot(1, type = "n", axes = F, ann = F)
##Arrows(0.5, .85, 0.65, .85, arr.type = "triangle", arr.length = 0.2)
Arrows(0.5, 1.25, 0.65, 1.25, arr.type = "triangle", arr.length = 0.2)
dev.off()



