# Purification Scheme

- Chain order: `[p1, a1, p2, a2, ..., pL, aL]` (physical sites odd, ancillas even).
- β=0 purified state per pair:
  \[
  |\phi\rangle_i = (|00\rangle_{p_i,a_i} + |11\rangle_{p_i,a_i})/\sqrt{2}.
  \]
- Global state: tensor product of the pair states; tracing ancillas gives `ρ_phys(0) = I / 2^L`.
- `initial_purified_state` builds this as an MPS with entanglement only within each pair (bond dimension 2 between `p_i` and `a_i`, bond dimension 1 between different pairs).
