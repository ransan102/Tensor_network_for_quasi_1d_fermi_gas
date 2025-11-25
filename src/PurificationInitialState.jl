"""
    initial_purified_state(params, pur_sites) -> MPS

Return the β=0 purified state
    ⊗_i (|00⟩_{p_i,a_i} + |11⟩_{p_i,a_i}) / √2
ordered as [p1, a1, p2, a2, ..., pL, aL].
"""
function initial_purified_state(params::ModelParams, pur_sites)
    nsites = length(pur_sites)
    nsites == 2 * params.L || throw(ArgumentError("pur_sites length must be 2L"))
    tensors = Vector{ITensor}(undef, nsites)
    invsqrt2 = 1 / sqrt(2.0)

    left_sep = nothing
    for i in 1:params.L
        ppos = phys_site_index(i)
        apos = anc_site_index(i)
        pair_link = Index(2, "pair_$(i)")
        right_sep = i == params.L ? nothing : Index(1, "sep_$(i)")

        # Physical site tensor
        if left_sep === nothing
            tensors[ppos] = ITensor(pur_sites[ppos], pair_link)
            tensors[ppos][pur_sites[ppos] => 1, pair_link => 1] = invsqrt2
            tensors[ppos][pur_sites[ppos] => 2, pair_link => 2] = invsqrt2
        else
            tensors[ppos] = ITensor(left_sep, pur_sites[ppos], pair_link)
            tensors[ppos][left_sep => 1, pur_sites[ppos] => 1, pair_link => 1] = invsqrt2
            tensors[ppos][left_sep => 1, pur_sites[ppos] => 2, pair_link => 2] = invsqrt2
        end

        # Ancilla site tensor
        if right_sep === nothing
            tensors[apos] = ITensor(pair_link, pur_sites[apos])
            tensors[apos][pair_link => 1, pur_sites[apos] => 1] = 1.0
            tensors[apos][pair_link => 2, pur_sites[apos] => 2] = 1.0
        else
            tensors[apos] = ITensor(pair_link, pur_sites[apos], right_sep)
            tensors[apos][pair_link => 1, pur_sites[apos] => 1, right_sep => 1] = 1.0
            tensors[apos][pair_link => 2, pur_sites[apos] => 2, right_sep => 1] = 1.0
        end

        left_sep = right_sep
    end

    psi = MPS(tensors)
    normalize!(psi)
    return psi
end
