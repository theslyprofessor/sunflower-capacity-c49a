#!/usr/bin/env python3
"""Standalone zero-dependency, zero-float verifier for C_49a (Erdos-Szemeredi
3-sunflower-free capacity) lower bound > 1571635184070193 / 10^15.

Checks:
  1. All hypotheses of the Kirschenman-Du walk lemma on the 14-state, 15-bit
     automaton in automaton.txt (symmetry/diagonals of R, start/end bit rules,
     and exhaustive binary-trie verification of all allowed ordered edge
     triples for compatibility closure and same-destination injectivity).
  2. Exact integer Perron sub-eigenvector certificate in certificate.json
     against M recomputed from automaton.txt:
       - P * v[i] <= Q * (M v)[i]   for all i
       - 0 < v[i] <= D * (M^K0 finish)[i]   for all i
       - bound_num^15 * Q < P * bound_den^15
       - strict gain over NW2026-49a (1571635112267 / 10^12)
  3. 8 planted adversarial negative controls (all must be rejected).

Usage: python3 -W error verify_c49a.py
"""
import json
import os
import sys
import time

BITS = 15
WORD_LIMIT = 1 << BITS
PATS = (
    (0, 0, 0),
    (1, 0, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 1, 1),
)
START_TRIPLES = (
    (0, 0, 0),
    (0, 0, 1),
    (0, 1, 0),
    (1, 0, 0),
    (1, 1, 1),
)
FORBIDDEN_END_TRIPLES = (
    (0, 1, 1),
    (1, 0, 1),
    (1, 1, 0),
)
PREV_RECORD_NUM = 1571635112267
PREV_RECORD_DEN = 10**12


def load_automaton(path):
    with open(path, "r", encoding="utf-8") as fh:
        tok = fh.read().split()
    p = 0
    n = int(tok[p])
    p += 1
    na = int(tok[p])
    p += 1
    R = set()
    for _ in range(na):
        t = (int(tok[p]), int(tok[p + 1]), int(tok[p + 2]))
        p += 3
        if not (0 <= t[0] < n and 0 <= t[1] < n and 0 <= t[2] < n):
            raise ValueError(f"state out of range in R: {t}")
        R.add(t)
    if len(R) != na:
        raise ValueError("duplicate triple in R")
    ne = int(tok[p])
    p += 1
    E = {}
    for _ in range(ne):
        i, a, c = int(tok[p]), int(tok[p + 1]), int(tok[p + 2])
        p += 3
        if not (0 <= i < n and 0 <= a < n):
            raise ValueError(f"edge state out of range: {(i, a)}")
        if (i, a) in E:
            raise ValueError(f"duplicate edge: {(i, a)}")
        ws = [int(x) for x in tok[p : p + c]]
        p += c
        if len(ws) != c or len(set(ws)) != c:
            raise ValueError(f"duplicate or missing word on edge {(i, a)}")
        if not all(0 <= w < WORD_LIMIT for w in ws):
            raise ValueError(f"word out of range on edge {(i, a)}")
        if c == 0:
            raise ValueError(f"empty edge listed: {(i, a)}")
        E[(i, a)] = ws
    if p != len(tok):
        raise ValueError("trailing tokens in automaton file")
    return n, R, E


def build_trie(words):
    def go(ws, d):
        if not ws:
            return None
        if d == BITS:
            return "L"
        bit = 1 << d
        w0 = [w for w in ws if not (w & bit)]
        w1 = [w for w in ws if (w & bit)]
        return (go(w0, d + 1), go(w1, d + 1))

    return go(words, 0)


def check_automaton(n, R, E, fail_fast=False):
    """Verify H1, H2, H3. Returns (ok, reason, stats)."""
    # H1: symmetry and diagonals
    for i, j, k in R:
        for perm in (
            (i, k, j),
            (j, i, k),
            (j, k, i),
            (k, i, j),
            (k, j, i),
        ):
            if perm not in R:
                return False, f"H1_not_symmetric:{(i, j, k)}", {}
    for i in range(n):
        if (i, i, i) not in R:
            return False, f"H1_missing_diag:{i}", {}

    # H3: start and end bit triples
    for t in START_TRIPLES:
        if t not in R:
            return False, f"H3_missing_start:{t}", {}
    for t in FORBIDDEN_END_TRIPLES:
        if t in R:
            return False, f"H3_forbidden_end:{t}", {}

    # Build binary tries (kept alive for the whole check so id() is unique)
    edges = sorted(E.keys())
    tries = {e: build_trie(E[e]) for e in edges}

    def count3_same_edge(root):
        memo = {}

        def go(a, b, c):
            if a is None or b is None or c is None:
                return (0, 0)
            if a == "L":
                return (1, 1)
            key = (id(a), id(b), id(c))
            res = memo.get(key)
            if res is not None:
                return res
            tot = 0
            dg = 0
            for p, q, r in PATS:
                s, d = go(a[p], b[q], c[r])
                tot += s
                if p == q == r:
                    dg += d
            res = (tot, dg)
            memo[key] = res
            return res

        return go(root, root, root)

    def has_compat(t1, t2, t3):
        seen = set()

        def go(a, b, c):
            if a is None or b is None or c is None:
                return False
            if a == "L":
                return True
            key = (id(a), id(b), id(c))
            if key in seen:
                return False
            for p, q, r in PATS:
                if go(a[p], b[q], c[r]):
                    return True
            seen.add(key)
            return False

        return go(t1, t2, t3)

    # Diagonal sanity on every edge: (e, e, e) must have only diagonal triples
    for e in edges:
        tot, dg = count3_same_edge(tries[e])
        if dg != len(E[e]):
            return False, f"H2_diag_mismatch:{e}", {}
        if tot != dg:
            return False, f"H2_same_edge_sunflower:{e}", {}

    # H2: all unordered triples of non-empty edges with allowed sources
    n_checked = 0
    n_viol = 0
    first_viol = None
    m = len(edges)
    for x1 in range(m):
        e1 = edges[x1]
        i, a = e1
        t1 = tries[e1]
        for x2 in range(x1, m):
            e2 = edges[x2]
            j, b = e2
            t2 = tries[e2]
            for x3 in range(x2, m):
                e3 = edges[x3]
                k, c = e3
                if (i, j, k) not in R:
                    continue
                n_checked += 1
                # Already checked e1 == e2 == e3 above (same edge: only diagonal)
                if x1 == x2 == x3:
                    continue
                # If destination triple is allowed and not all equal, H2 holds vacuously
                need_empty = ((a, b, c) not in R) or (a == b == c)
                if not need_empty:
                    continue
                if has_compat(t1, t2, tries[e3]):
                    n_viol += 1
                    if first_viol is None:
                        first_viol = f"H2_violation:{e1},{e2},{e3}"
                    if fail_fast:
                        return False, first_viol, {"checked": n_checked}

    if n_viol > 0:
        return False, first_viol, {"checked": n_checked, "violations": n_viol}
    return True, "OK", {"checked": n_checked, "violations": 0}


def build_matrix(n, E):
    M = [[0] * n for _ in range(n)]
    for (i, a), ws in E.items():
        M[i][a] = len(ws)
    return M


def check_certificate(n, M, cert):
    """Verify exact integer sub-eigenvector certificate (zero floats)."""
    for key in ("n", "subEig", "P_num", "Q_den", "K0_init", "D_init", "bound_num", "bound_den"):
        if key not in cert:
            return False, f"cert_missing_key:{key}"
    if cert["n"] != n:
        return False, "cert_n_mismatch"
    v = cert["subEig"]
    P = cert["P_num"]
    Q = cert["Q_den"]
    K0 = cert["K0_init"]
    D = cert["D_init"]
    bnum = cert["bound_num"]
    bden = cert["bound_den"]

    if not (isinstance(v, list) and len(v) == n):
        return False, "cert_subEig_len"
    if not all(isinstance(x, int) and not isinstance(x, bool) and x > 0 for x in v):
        return False, "cert_subEig_positive_int"
    for name, val in (("P", P), ("Q", Q), ("D", D), ("bound_num", bnum), ("bound_den", bden)):
        if not (isinstance(val, int) and not isinstance(val, bool) and val > 0):
            return False, f"cert_{name}_positive_int"
    if not (isinstance(K0, int) and not isinstance(K0, bool) and K0 >= 0):
        return False, "cert_K0_nonneg_int"

    # 1. Perron sub-eigenvector inequality: P * v[i] <= Q * (M v)[i]
    for i in range(n):
        mvi = sum(M[i][j] * v[j] for j in range(n))
        if P * v[i] > Q * mvi:
            return False, f"cert_perron_fail_row:{i}"

    # 2. Start-up cover: v[i] <= D * (M^K0 finish)[i]
    c = [1 if i < 2 else 0 for i in range(n)]
    for _ in range(K0):
        c = [sum(M[i][j] * c[j] for j in range(n)) for i in range(n)]
    for i in range(n):
        if v[i] > D * c[i]:
            return False, f"cert_init_cover_fail_row:{i}"

    # 3. Strict 15th-root rational inequality: bound_num^15 * Q < P * bound_den^15
    if not (bnum**BITS * Q < P * bden**BITS):
        return False, "cert_rate_ineq_fail"

    # 4. Strict improvement over NW2026-49a
    if not (bnum * PREV_RECORD_DEN > PREV_RECORD_NUM * bden):
        return False, "cert_no_gain_over_prev_record"

    return True, "CERT_OK"


def run_negative_controls(n, R, E, M, cert):
    """Run 8 planted adversarial negative controls; every control must fail."""
    controls = []

    # NC1: add forbidden end-bit triple (0, 1, 1) and perms to R
    R1 = set(R) | set(FORBIDDEN_END_TRIPLES)
    ok, reason, _ = check_automaton(n, R1, E, fail_fast=True)
    controls.append(("NC1_forbidden_end_triple", not ok, reason))

    # NC2: break symmetry of R
    R2 = set(R)
    R2.remove((0, 0, 1))
    ok, reason, _ = check_automaton(n, R2, E, fail_fast=True)
    controls.append(("NC2_asymmetric_R", not ok, reason))

    # NC3: remove diagonal triple from R
    R3 = set(R)
    R3.remove((n - 1, n - 1, n - 1))
    ok, reason, _ = check_automaton(n, R3, E, fail_fast=True)
    controls.append(("NC3_missing_diag_R", not ok, reason))

    # NC4: remove a reachable destination triple from R (all its perms)
    # (0, 1, 2) is reachable from (0, 0, 0) via (0->0), (0->1), (0->2)? Find one!
    drop_t = (2, 2, 0)
    R4 = set(R)
    for perm in (
        (drop_t[0], drop_t[1], drop_t[2]),
        (drop_t[0], drop_t[2], drop_t[1]),
        (drop_t[1], drop_t[0], drop_t[2]),
        (drop_t[1], drop_t[2], drop_t[0]),
        (drop_t[2], drop_t[0], drop_t[1]),
        (drop_t[2], drop_t[1], drop_t[0]),
    ):
        R4.discard(perm)
    ok, reason, _ = check_automaton(n, R4, E, fail_fast=True)
    controls.append(("NC4_dropped_reachable_triple", not ok, reason))

    # NC5: plant a 3-sunflower inside edge (0, 0) by adding 0 (subset of every word: (x, 0, 0) is compatible!)
    E5 = {k: list(v) for k, v in E.items()}
    if 0 not in E5[(0, 0)]:
        E5[(0, 0)].append(0)
    else:
        E5[(0, 0)].append(WORD_LIMIT - 1)
    ok, reason, _ = check_automaton(n, R, E5, fail_fast=True)
    controls.append(("NC5_planted_same_edge_sunflower", not ok, reason))

    # NC6: plant pure cross-edge same-destination collision: add 1-word edge (7, 0) copying a word from (0, 0)
    E6 = {k: list(v) for k, v in E.items()}
    E6[(7, 0)] = [E[(0, 0)][0]]
    ok, reason, _ = check_automaton(n, R, E6, fail_fast=True)
    controls.append(("NC6_cross_edge_same_dest_collision", not ok, reason))

    # NC7: inflate bound_num by +1 (exceeds Perron root)
    cert7 = dict(cert)
    cert7["bound_num"] = cert["bound_num"] + 1
    ok, reason = check_certificate(n, M, cert7)
    controls.append(("NC7_inflated_bound_num", not ok, reason))

    # NC8: inflate P_num by +1000 (breaks sub-eigenvector inequality)
    cert8 = dict(cert)
    cert8["P_num"] = cert["P_num"] + 1000
    ok, reason = check_certificate(n, M, cert8)
    controls.append(("NC8_inflated_P_num", not ok, reason))

    return controls


def main():
    t0 = time.monotonic_ns()
    here = os.path.dirname(os.path.abspath(__file__))
    aut_path = os.path.join(here, "automaton.txt")
    cert_path = os.path.join(here, "certificate.json")

    n, R, E = load_automaton(aut_path)
    with open(cert_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)

    total_words = sum(len(ws) for ws in E.values())
    print(f"Loaded automaton: states={n}, |R|={len(R)}, edges={len(E)}, words={total_words}")

    ok_aut, reason_aut, stats = check_automaton(n, R, E, fail_fast=False)
    print(f"Automaton check: {reason_aut} (checked={stats.get('checked', 0)}, violations={stats.get('violations', -1)})")
    if not ok_aut:
        sys.exit(1)

    M = build_matrix(n, E)
    ok_cert, reason_cert = check_certificate(n, M, cert)
    print(f"Certificate check: {reason_cert}")
    print(f"  Certified strict lower bound: C_49a > {cert['bound_num']} / {cert['bound_den']}")
    if not ok_cert:
        sys.exit(1)

    controls = run_negative_controls(n, R, E, M, cert)
    passed_nc = sum(1 for _, rejected, _ in controls if rejected)
    print(f"Negative controls rejected: {passed_nc}/{len(controls)}")
    for name, rejected, reason in controls:
        status = "REJECTED_OK" if rejected else "UNEXPECTED_PASS"
        print(f"  [{status}] {name} -> {reason}")
    if passed_nc != len(controls):
        sys.exit(1)

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    print(f"ALL CHECKS PASSED in {elapsed_ms} ms")


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    main()
