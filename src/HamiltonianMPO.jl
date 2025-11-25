"""
Distance on a ring with periodic boundary conditions.
"""
distance_pbc(i::Int, j::Int, L::Int) = min(abs(i - j), L - abs(i - j))

"""
Kinetic OpSum for PBC: H_kin = -t ∑ (c†_i c_{i+1} + h.c.), with c_{L+1} ≡ c_1.
"""
function _kinetic_opsum(params::ModelParams, sites)
    Lsites = length(sites)
    os = OpSum()
    t = params.t
    for i in 1:Lsites
        j = i == Lsites ? 1 : i + 1
        os += -t, "Cdag", i, "C", j
        os += -t, "Cdag", j, "C", i
    end
    return os
end

"""
Interaction OpSum using truncated V_r table and PBC distance convention.
Each unordered pair (i,j) is included once without a 1/2 prefactor.
"""
function _interaction_opsum(params::ModelParams, Vr::AbstractVector, sites)
    Lsites = length(sites)
    os = OpSum()
    for i in 1:Lsites-1
        for j in i+1:Lsites
            r = distance_pbc(i, j, Lsites)
            r <= length(Vr) || continue
            os += Vr[r], "N", i, "N", j
        end
    end
    return os
end

"""
Number OpSum: N = ∑ n_i.
"""
function _number_opsum(sites)
    os = OpSum()
    for i in 1:length(sites)
        os += 1.0, "N", i
    end
    return os
end

"""
    build_Hkin_mpo(params, sites)
"""
function build_Hkin_mpo(params::ModelParams, sites)
    os = _kinetic_opsum(params, sites)
    return MPO(os, sites)
end

"""
    build_Hint_mpo_direct(params, sites, Vr)
"""
function build_Hint_mpo_direct(params::ModelParams, sites, Vr::AbstractVector)
    os = _interaction_opsum(params, Vr, sites)
    return MPO(os, sites)
end

"""
    build_N_mpo(params, sites)
"""
function build_N_mpo(params::ModelParams, sites)
    os = _number_opsum(sites)
    return MPO(os, sites)
end

"""
    build_K_mpo(params, sites, Vr)

Construct K = H_kin + H_int - μ N as a single MPO.
"""
function build_K_mpo(params::ModelParams, sites, Vr::AbstractVector)
    os = _kinetic_opsum(params, sites)
    os += _interaction_opsum(params, Vr, sites)
    for i in 1:length(sites)
        os += -params.mu, "N", i
    end
    return MPO(os, sites)
end
