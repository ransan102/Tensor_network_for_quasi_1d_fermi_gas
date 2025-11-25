"""
    build_purification_sites(params; conserve_qns=false)

Return 2L Fermion sites ordered as [p1, a1, p2, a2, ..., pL, aL].
"""
function build_purification_sites(params::ModelParams; conserve_qns::Bool=false)
    return siteinds("Fermion", 2 * params.L; conserve_qns)
end

phys_site_index(i::Int) = 2 * i - 1
anc_site_index(i::Int) = 2 * i
