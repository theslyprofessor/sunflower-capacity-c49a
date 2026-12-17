# C_49a Lower Bound: Erdos-Szemeredi 3-Sunflower-Free Capacity

## Claim

For the Erdos-Szemeredi 3-sunflower-free capacity (constant `49a` of `teorth/optimizationproblems`),

    C_49a = lim_{n -> infinity} f(n)^(1/n) > 1571635184070193 / 10^15 = 1.571635184070193.

The 14-state, 15-bit finite-state automaton in `automaton.txt` has Perron root

    rho(M) = 881.609256569781065756201275502310...
    rho(M)^(1/15) = 1.571635184070193401717442222581...

which strictly improves upon:
- `[NW2026-49a]` (`1.571635112267*`, exact Perron rate `1.571635112273233`): gain `+7.1803e-8` over the certified bound (`+7.1797e-8` over the exact Perron rate).
- `[DuC492026b]` (`1.571634061627*`): gain `+1.1224e-6`.
- `[KirC492026b]` (`1.57162506806634606505*`): gain `+1.0116e-5`.

## Construction

Starting from the 10-state, 15-bit automaton of `[NW2026-49a]` (49 non-empty edges, 3,257 words, 715 forward-closed allowed state triples; itself adapting `[DuC492026b]` and `[KirC492026b]`), we adjoin four new states `10, 11, 12, 13` seeded by high-leverage 15-bit transitions from state `3` (`w = 16639, 5968, 13704, 1680`), followed by Perron-sensitivity-ordered greedy word insertion alternating between the forward-closed allowed triple relation `R` and the maximal backward-closed valid relation `R_max`.

The resulting automaton has:
- `14` states (`0..13`)
- `1,358` forward-closed, symmetric allowed ordered state triples in `R`
- `82` non-empty edges
- `4,040` total 15-bit edge words (`+783` words over `[NW2026-49a]`)

All 3,257 upstream words on states `0..9` are retained; states `10..13` contribute 33 new edges and 783 new words (including high-weight return paths to states `0, 1, 2, 4, 5, 7, 8, 9` and mutual transitions among `10..13`).

## Exact Verification

Run the standalone, zero-dependency, zero-float Python 3 verifier:

```bash
python3 -W error verify_c49a.py
```

The verifier (`verify_c49a.py`, AST-audited for zero float literals, zero true-division operators, and zero `float`/`math`/`Decimal` imports) checks:
1. All hypotheses `(H1)-(H3)` of the Kirschenman-Du walk lemma on `automaton.txt`, exhaustively verifying all `27,956` unordered triples of non-empty edges with allowed source triples via binary tries (`0` violations).
2. The exact integer Perron sub-eigenvector certificate in `certificate.json` against the transition matrix `M` recomputed directly from `automaton.txt`:
   - `P * v[i] <= Q * (M v)[i]` for all `i in 0..13` (`P = 881609256569781065`, `Q = 10^15`)
   - `0 < v[i] <= D * (M^K0 finish)[i]` for all `i in 0..13` (`K0 = 2`, `D = 1658677524732`, `finish = [1, 1, 0, ..., 0]`)
   - `1571635184070193^15 * Q < P * (10^15)^15`
   - Strict gain over `1571635112267 / 10^12`
3. `8/8` planted adversarial negative controls (forbidden end triple, broken symmetry, missing diagonal, dropped reachable triple, planted same-edge sunflower, pure cross-edge same-destination collision, inflated `bound_num`, inflated `P_num`), all rejected.

Runtime: ~4.7 s (`4721 ms`) with zero warnings. Also independently cross-checked with `[NW2026-49a]`'s `check2.py` (`0` violations across `27,956` triples in `12.9 s`).

## Files and Checksums (SHA-256)

- `automaton.txt`: `c69d34232f95b200a9f2074e717264946ea8dec35d1abf4a8325415a0d3a2c90`
- `certificate.json`: `5b4d9d05e62bd58f2b6bdd54a19465fc27532cc3798cb9ae375043f9a32c4eea`
- `verify_c49a.py`: `630a59e12625e3fe4c2007d8372bae8dbfc14b14a683f705463007e6e2136b8d`
- `README.md`: this file
