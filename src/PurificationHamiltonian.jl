"""
    lift_K_to_purification(params, pur_sites; Vr=compute_Vr(params))

Build an MPO acting as K on physical sites (odd positions) and identity on ancillas (even).
"""
function lift_K_to_purification(params::ModelParams, pur_sites; Vr=compute_Vr(params))
    Lphys = params.L
    length(pur_sites) == 2 * Lphys || throw(ArgumentError("pur_sites length must be 2L"))
    os = OpSum()

    # Kinetic terms between physical neighbors with PBC
    for i in 1:Lphys
        pi = phys_site_index(i)
        pj = (i == Lphys) ? phys_site_index(1) : phys_site_index(i + 1)
        os += -params.t, "Cdag", pi, "C", pj
        os += -params.t, "Cdag", pj, "C", pi
    end

    # Long-range density-density interactions with cutoff
    for i in 1:Lphys-1
        for j in i+1:Lphys
            r = distance_pbc(i, j, Lphys)
            r <= length(Vr) || continue
            pi = phys_site_index(i)
            pj = phys_site_index(j)
            os += Vr[r], "N", pi, "N", pj
        end
    end

    # Chemical potential term
    for i in 1:Lphys
        os += -params.mu, "N", phys_site_index(i)
    end

    return MPO(os, pur_sites)
end

"""
    lift_H_to_purification(params, pur_sites; Vr=compute_Vr(params))

Build an MPO for H = H_kin + H_int acting only on physical sites.
"""
function lift_H_to_purification(params::ModelParams, pur_sites; Vr=compute_Vr(params))
    Lphys = params.L
    length(pur_sites) == 2 * Lphys || throw(ArgumentError("pur_sites length must be 2L"))
    os = OpSum()

    # Kinetic terms between physical neighbors with PBC
    for i in 1:Lphys
        pi = phys_site_index(i)
        pj = (i == Lphys) ? phys_site_index(1) : phys_site_index(i + 1)
        os += -params.t, "Cdag", pi, "C", pj
        os += -params.t, "Cdag", pj, "C", pi
    end

    # Long-range density-density interactions with cutoff
    for i in 1:Lphys-1
        for j in i+1:Lphys
            r = distance_pbc(i, j, Lphys)
            r <= length(Vr) || continue
            pi = phys_site_index(i)
            pj = phys_site_index(j)
            os += Vr[r], "N", pi, "N", pj
        end
    end

    return MPO(os, pur_sites)
end

"""
    lift_N_to_purification(params, pur_sites)

Build an MPO for N = ∑ n_i acting on physical sites only.
"""
function lift_N_to_purification(params::ModelParams, pur_sites)
    Lphys = params.L
    length(pur_sites) == 2 * Lphys || throw(ArgumentError("pur_sites length must be 2L"))
    os = OpSum()
    for i in 1:Lphys
        os += 1.0, "N", phys_site_index(i)
    end
    return MPO(os, pur_sites)
end
