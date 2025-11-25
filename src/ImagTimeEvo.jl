"""
Parameters controlling imaginary-time evolution.
"""
struct ImagTimeParams
    tau::Float64
    maxdim::Int
    cutoff::Float64
    num_sweeps::Int
    method::Symbol  # :TEBD (gate-based) or :TDVP (MPO-based)
end

"""
On-site gate for the chemical potential term -μ n_i: exp(step * μ * n_i).
"""
function onsite_gate(s, step, mu)
    n = op("N", s)
    H1 = -mu * n
    return exp(-step * H1)
end

"""
Two-site gate for H_ij = -t (c†_i c_j + c†_j c_i) + V n_i n_j.
"""
function two_site_gate(s1, s2, step; t, V)
    n1 = op("N", s1)
    n2 = op("N", s2)
    c1 = op("C", s1)
    c2 = op("C", s2)
    cd1 = op("Cdag", s1)
    cd2 = op("Cdag", s2)

    Hhop = -t * (cd1 * c2 + cd2 * c1)
    Hint = V * n1 * n2
    H = Hhop + Hint
    return exp(-step * H)
end

"""
    measure_E_N_K(psi, mpo_H, mpo_N, mpo_K) -> (E, N, Kexp)
"""
function measure_E_N_K(psi::MPS, mpo_H::MPO, mpo_N::MPO, mpo_K::MPO)
    E = real(inner(prime(psi), mpo_H, psi))
    Nval = real(inner(prime(psi), mpo_N, psi))
    Kexp = real(inner(prime(psi), mpo_K, psi))
    return E, Nval, Kexp
end

"""
    imag_time_evolve!(psi, mpo_K_pur, params, evo_params; mpo_H, mpo_N)

Purification-based imaginary-time evolution along `params.beta_grid`.
If `method == :TDVP`, uses MPO-based TDVP (recommended). If `:TEBD`,
falls back to long-range gate sweeps (O(L^2) per step).
"""
function imag_time_evolve!(psi::MPS,
                           mpo_K_pur::MPO,
                           params::ModelParams,
                           evo_params::ImagTimeParams;
                           mpo_H::Union{MPO,Nothing}=nothing,
                           mpo_N::Union{MPO,Nothing}=nothing)
    result = FiniteTResult(params.beta_grid)
    beta = 0.0

    if mpo_H === nothing || mpo_N === nothing
        @warn "mpo_H/mpo_N not provided; setting observables to zero."
        E = 0.0
        Nval = 0.0
        Kexp = real(inner(psi, mpo_K_pur, psi))
    else
        E, Nval, Kexp = measure_E_N_K(psi, mpo_H, mpo_N, mpo_K_pur)
    end
    result.E[1] = E
    result.N[1] = Nval
    result.Kexp[1] = Kexp

    # Evolution loop up to each target β
    sweeps = ITensors.Sweeps(evo_params.num_sweeps)
    setmaxdim!(sweeps, evo_params.maxdim)
    setcutoff!(sweeps, evo_params.cutoff)
    Vr_table = compute_Vr(params)
    # Prefer ITensorTDVP.tdvp if available (signature: tdvp(operator, t, init; kwargs...))
    tdvp_fun = nothing
    if evo_params.method == :TDVP
        if Base.find_package("ITensorTDVP") !== nothing
            @eval import ITensorTDVP
            # Use invokelatest to avoid world-age issues with dynamically imported methods
            tdvp_fun = (op, tstep, state; kwargs...) -> Base.invokelatest(ITensorTDVP.tdvp, op, tstep, state; kwargs...)
        elseif isdefined(ITensors, :tdvp)
            tdvp_fun = (op, tstep, state; kwargs...) -> ITensors.tdvp(op, state, tstep; kwargs...)
        else
            @warn "TDVP requested but no tdvp found; falling back to gate-based TEBD."
        end
    end

    for (offset, beta_target) in enumerate(params.beta_grid[2:end])
        idx = offset + 1
        while beta < beta_target - 1e-12
            step = min(evo_params.tau, beta_target - beta)

            if tdvp_fun !== nothing
                # ITensorTDVP signature: tdvp(operator, t, init; nsweeps, maxdim, cutoff, normalize, observer, ...)
                psi = tdvp_fun(mpo_K_pur, -step, psi;
                               nsweeps=evo_params.num_sweeps,
                               maxdim=evo_params.maxdim,
                               cutoff=evo_params.cutoff,
                               normalize=true)
            else
                # Gate-based fallback (long-range, O(L^2))
                for i in 1:params.L
                    pos = phys_site_index(i)
                    gate = onsite_gate(siteind(psi, pos), step, params.mu)
                    psi = apply(gate, psi; maxdim=evo_params.maxdim, cutoff=evo_params.cutoff)
                end
                for i in 1:params.L-1
                    for j in i+1:params.L
                        r = distance_pbc(i, j, params.L)
                        r <= params.Rmax_sites || continue
                        pos_i = phys_site_index(i)
                        pos_j = phys_site_index(j)
                        gate = two_site_gate(siteind(psi, pos_i), siteind(psi, pos_j), step; t=params.t, V=Vr_table[r])
                        psi = apply(gate, psi; maxdim=evo_params.maxdim, cutoff=evo_params.cutoff)
                    end
                end
                normalize!(psi)
            end

            beta += step
        end

        if mpo_H === nothing || mpo_N === nothing
            E = 0.0
            Nval = 0.0
            Kexp = real(inner(prime(psi), mpo_K_pur, psi))
        else
            E, Nval, Kexp = measure_E_N_K(psi, mpo_H, mpo_N, mpo_K_pur)
        end

        result.E[idx] = E
        result.N[idx] = Nval
        result.Kexp[idx] = Kexp
    end

    return psi, result
end
