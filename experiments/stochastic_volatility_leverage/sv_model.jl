using Random, ComponentArrays, LogExpFunctions

import LinearAlgebra: norm

# Most code from: https://github.com/mvihola/CBPFCouplingPaperCodes/blob/main/paper-numerics/sv/svModelGradient.jl

# Log-density of observation y given current log volatility lv
@inline function _svLogLikelihood(lv, y, par)
    par.normConst - .5*lv - .5*y^2*exp(-lv)
end

function svLogG(p, x_prev, x, scr)
    # (12) of https://doi.org/10.1016/j.jeconom.2006.07.008
    _svLogLikelihood(x.x, scr.ys[p], scr.par)
end

@inline function _mu_x(x, p, scr)
    par = scr.par
    @inbounds y_ = scr.ys[p]
    y_cond = par.rho*par.sigma*exp(-x.x/2)*y_
    par.mu + par.phi*(x.x - par.mu) + y_cond
end

function svM!(x, rng, p, x_prev, scr)
    par = scr.par
    if p == 1
        x.x = randn(rng)*sqrt(par.statVar) + par.mu
    else
        # simulate from (13) of https://doi.org/10.1016/j.jeconom.2006.07.008
        y_ = scr.ys[p-1]
        sigma_p = par.sigma*sqrt(1.0-par.rho^2)
        x.x = _mu_x(x_prev, p-1, scr) + randn(rng)*sigma_p
    end
end

function svLogM(p, x_prev, x, scr)
    par = scr.par
    if p == 1
        par.normConstStat -.5*(x.x - par.mu)^2/par.statVar
    else
        # evaluate log (13) of https://doi.org/10.1016/j.jeconom.2006.07.008
        y_ = scr.ys[p-1]
        csigmarho = 1.0/(par.sigma^2*(1.0-par.rho^2))
        par.normConst2 - .5*(x.x - _mu_x(x_prev, p-1, scr))^2*csigmarho
    end
end

function setSvModelParam!(scratch, theta)
    parFromTheta!(scratch.par, theta)
end

function parFromTheta!(par, theta)
    # Transformed parameter values
    logisticRho = logistic(theta.logitRho)
    rho = 2logisticRho-1
    sigma = exp(theta.logSigma)
    logisticPhi = logistic(theta.logitPhi)
    phi = 2logisticPhi-1
    mu = theta.mu
    # Set also auxiliary variables:
    setParam!(par, rho, sigma, phi, mu)
    nothing
end

newReparameterised() = ComponentVector(logitRho=0.0, logSigma=0.0, logitPhi=0.0, mu=0.0)

function thetaFromPar(par)
    theta = newReparameterised()
    theta.mu = par.mu
    theta.logSigma = log(par.sigma)
    theta.logitRho = logit((par.rho+1)/2)
    theta.logitPhi = logit((par.phi+1)/2)
    theta
end

function setParam!(par, rho, sigma, phi, mu)
    par.rho = rho
    par.sigma = sigma
    par.phi = phi
    par.mu = mu
    par.normConst2 = par.normConst -.5log(sigma^2*(1-rho^2))
    par.statVar = sigma^2/(1-phi^2)
    par.normConstStat = par.normConst -.5*log(par.statVar)
    nothing
end

newPar() = ComponentVector(rho = 0.0, sigma = 0.0, phi = 0.0, mu = 0.0, statVar = 0.0, normConst = -.2log(2pi), normConst2 = 0.0, normConstStat = 0.0)

function setupSvScratch(y; rho=-0.7, sigma=0.1, phi=0.9, mu=0.1)
    par = newPar()
    setParam!(par, rho, sigma, phi, mu)
    scratch = (par=par, ys=y)
end

function initializeParameters(scratch)
    par = scratch.par
    par.rho = 0.0
    par.sigma = 1.0
    par.phi = 0.0
    par.mu = log(var(scratch.ys))
    theta0 = thetaFromPar(par)
    par0 = ComponentVector(rho=par.rho, sigma=par.sigma, phi=par.phi, mu=par.mu)
    theta0, par0
end

# Just reference values (from  doi:10.1093/jrsssb/qkaf078)
const par0_ML = ComponentVector(mu = -9.24, phi = 0.97, rho = -0.67, sigma = 0.20)
const theta0_ML = thetaFromPar(par0_ML)

function svLogPrior(theta)
    return 0.0
end