"""
Exact thermodynamics for the non-interacting (α = 0) case with PBC.
Uses dispersion ε(k) = -2 t cos(k a) on the momentum grid k_n = 2π n / (L a).
"""
function k_grid(params::ModelParams)
    factor = 2π / (params.a * params.L)
    return [factor * n for n in 0:(params.L - 1)]
end

dispersion(k, params::ModelParams) = -2 * params.t * cos(k * params.a)

_LOG_CUTOFF = 50.0
_LOG_CUTOFF_NEG = -50.0
_INVLOG2 = 1 / log(2)

"""
    exact_free_thermo(params; mu=params.mu)

Return a NamedTuple with beta, logZ, Omega, E, N, Kexp for the free model.
logZ(0) = L log 2; Omega is NaN at β=0.
"""
function exact_free_thermo(params::ModelParams; mu=params.mu)
    ks = k_grid(params)
    eps = [dispersion(k, params) for k in ks]
    betas = params.beta_grid
    nb = length(betas)
    logZ = zeros(nb)
    Omega = fill(NaN, nb)
    E = zeros(nb)
    N = zeros(nb)
    Kexp = zeros(nb)

    for (i, β) in enumerate(betas)
        if β == 0
            logZ[i] = params.L * log(2)
            N[i] = 0.5 * params.L
            E[i] = 0.5 * sum(eps)
            Kexp[i] = E[i] - mu * N[i]
            Omega[i] = NaN
            continue
        end
        logZβ = 0.0
        Nβ = 0.0
        Eβ = 0.0
        for e in eps
            x = β * (e - mu)
            if x > _LOG_CUTOFF
                occ = 0.0
                logadd = exp(-x)
            elseif x < _LOG_CUTOFF_NEG
                occ = 1.0
                logadd = -x
            else
                occ = 1 / (1 + exp(x))
                logadd = log1p(exp(-x))
            end
            Nβ += occ
            Eβ += e * occ
            logZβ += logadd
        end
        logZ[i] = logZβ
        Omega[i] = -(1 / β) * logZβ
        N[i] = Nβ
        E[i] = Eβ
        Kexp[i] = Eβ - mu * Nβ
    end
    return (beta = betas, logZ = logZ, Omega = Omega, E = E, N = N, Kexp = Kexp)
end
