"""
    build_phys_sites(params; conserve_qns=false)

Build ITensors Fermion site indices for the physical lattice.
"""
function build_phys_sites(params::ModelParams; conserve_qns::Bool=false)
    return siteinds("Fermion", params.L; conserve_qns)
end
