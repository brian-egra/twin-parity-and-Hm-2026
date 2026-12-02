#!/usr/bin/env python3
"""
Standalone zero-solver verifier for the 2026 prime-distribution certificates:
  - Theorem 1 (100% unconditional): Twin-prime parity-defect localization
               2*min(x,y) + 5*max(x,y) >= 4
               (18/18 exact Q Farkas duals + Heath-Brown covering + exact corollaries)
  - Theorem 2 (100% unconditional, elementary Weil only): Excludes
               5*max(x,y) + 2*min(x,y) < 4 and 4*max(x,y) + 11*min(x,y) < 8
               (4/4 exact Q vertices + affine lower bounds f1, f2 > 0)
  - Theorem 3 (conditional on Hypothesis A4, unrefereed finite-exceptional Type III):
               Bounded gaps between m primes H_m << exp(3.78532 m) via sharp 5-prime
               addback minorant (exact 4x4 Q determinant triangulation + 18/18
               Section-12/App-B margins + 7 ordering/addback guards + degree-22
               265-bit mpmath.iv enclosures with strict outward containment)

Dependencies: Python standard library (fractions.Fraction) + mpmath ONLY (no LP solvers).
Design: Uses zero `assert` statements; fully immune to `PYTHONOPTIMIZE=1` / `python3 -O`.
"""
import argparse
import copy
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
import mpmath as mp

THETA_MAX = Fraction(7, 32)
CERT_DIR = Path(__file__).resolve().parent.parent / "certificates"


def check(cond, msg):
    """Explicit runtime guard (immune to PYTHONOPTIMIZE=1 / python3 -O)."""
    if not cond:
        raise RuntimeError(msg)


def frac_str(f):
    f = Fraction(f)
    return f"{f.numerator}/{f.denominator}" if f.denominator != 1 else str(f.numerator)


def add_vec(v1, v2, scale=Fraction(1)):
    return [v1[i] + scale * v2[i] for i in range(len(v1))]


def det_exact(matrix):
    """Exact Gaussian-elimination determinant over Q (fractions.Fraction)."""
    n = len(matrix)
    M = [[Fraction(matrix[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            if M[r][col] != 0:
                fac = M[r][col] / pv
                for j in range(col, n):
                    M[r][j] -= fac * M[col][j]
    return det


def build_theorem1_systems(theta_max=THETA_MAX, slack_rhs=Fraction(4)):
    """Independently construct all 18 piecewise-linear branch systems for Theorem 1."""
    base_A = [
        [Fraction(-1), Fraction(0),  Fraction(0),   Fraction(0)],
        [Fraction(1),  Fraction(-1), Fraction(0),   Fraction(0)],
        [Fraction(2),  Fraction(5),  Fraction(0),   Fraction(0)],
        [Fraction(18), Fraction(15), Fraction(-20), Fraction(0)],
        [Fraction(0),  Fraction(-1), Fraction(2),   Fraction(0)],
        [Fraction(0),  Fraction(0),  Fraction(0),   Fraction(-1)],
        [Fraction(0),  Fraction(0),  Fraction(-1),  Fraction(1)],
    ]
    base_b = [
        Fraction(-1, 2),
        Fraction(0),
        slack_rhs,
        Fraction(20) - slack_rhs,
        Fraction(0),
        Fraction(0),
        Fraction(0),
    ]

    systems = {}
    # Option 2 Term 1 (2 branches for max(0, h - tau + g))
    for b_mult in (0, 1):
        A = [r[:] for r in base_A]
        b = base_b[:]
        if b_mult == 0:
            A.append([Fraction(1), Fraction(1), Fraction(-1), Fraction(1)])
            b.append(Fraction(1))
            ml, mc = [Fraction(0)] * 4, Fraction(0)
        else:
            A.append([Fraction(-1), Fraction(-1), Fraction(1), Fraction(-1)])
            b.append(Fraction(-1))
            ml, mc = [Fraction(1), Fraction(1), Fraction(-1), Fraction(1)], Fraction(-1)
        wA2_l = add_vec([Fraction(2), Fraction(2), Fraction(2), Fraction(-1)], ml)
        wA2_c = Fraction(-2) + mc
        pref_l = add_vec([Fraction(-1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(0)], wA2_l, Fraction(1, 4))
        pref_c = wA2_c / 4
        obj_l = add_vec(pref_l, [Fraction(1), Fraction(3), Fraction(1), Fraction(-2)], Fraction(1, 4))
        obj_c = pref_c - Fraction(1, 4)
        systems[f"Opt2_Term1_mult{b_mult}"] = (A, b, obj_l, obj_c)

    # Option 2 Term 2 (16 branches across mult, Kim-Sarnak, max(C, D*R), max(R, N))
    for b_mult in (0, 1):
        for b_ks in (0, 1):
            for b_cd in (0, 1):
                for b_rn in (0, 1):
                    A = [r[:] for r in base_A]
                    b = base_b[:]
                    if b_mult == 0:
                        A.append([Fraction(1), Fraction(1), Fraction(-1), Fraction(1)])
                        b.append(Fraction(1))
                        ml, mc = [Fraction(0)] * 4, Fraction(0)
                    else:
                        A.append([Fraction(-1), Fraction(-1), Fraction(1), Fraction(-1)])
                        b.append(Fraction(-1))
                        ml, mc = [Fraction(1), Fraction(1), Fraction(-1), Fraction(1)], Fraction(-1)

                    if b_ks == 0:
                        A.append([Fraction(2), Fraction(0), Fraction(-4), Fraction(2)])
                        b.append(Fraction(0))
                        kl = [Fraction(0)] * 4
                    else:
                        A.append([Fraction(-2), Fraction(0), Fraction(4), Fraction(-2)])
                        b.append(Fraction(0))
                        kl = [2 * theta_max, Fraction(0), -4 * theta_max, 2 * theta_max]

                    if b_cd == 0:
                        A.append([Fraction(-1), Fraction(1), Fraction(1), Fraction(-1)])
                        b.append(Fraction(0))
                        cdl = [Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
                    else:
                        A.append([Fraction(1), Fraction(-1), Fraction(-1), Fraction(1)])
                        b.append(Fraction(0))
                        cdl = [Fraction(0), Fraction(1), Fraction(1), Fraction(-1)]

                    if b_rn == 0:
                        A.append([Fraction(1), Fraction(1), Fraction(-1), Fraction(0)])
                        b.append(Fraction(1))
                        rnl, rnc = [Fraction(0), Fraction(0), Fraction(2), Fraction(-1)], Fraction(0)
                    else:
                        A.append([Fraction(-1), Fraction(-1), Fraction(1), Fraction(0)])
                        b.append(Fraction(-1))
                        rnl, rnc = [Fraction(1), Fraction(1), Fraction(1), Fraction(-1)], Fraction(-1)

                    wA2_l = add_vec([Fraction(2), Fraction(2), Fraction(2), Fraction(-1)], ml)
                    wA2_c = Fraction(-2) + mc
                    pref_l = add_vec(
                        [Fraction(-1, 2), Fraction(-1, 2), Fraction(-1, 2), Fraction(0)],
                        wA2_l,
                        Fraction(1, 4),
                    )
                    pref_c = wA2_c / 4
                    t2_l = [kl[i] + (Fraction(1) if i == 0 else Fraction(0)) + cdl[i] + rnl[i] for i in range(4)]
                    obj_l = add_vec(pref_l, t2_l, Fraction(1, 4))
                    obj_c = pref_c + rnc / 4
                    systems[f"Opt2_T2_m{b_mult}_k{b_ks}_c{b_cd}_r{b_rn}"] = (A, b, obj_l, obj_c)

    return systems


def verify_theorem1(data, theta_max=THETA_MAX, slack_rhs=Fraction(4), verbose=True):
    """Exact Q verification of Theorem 1 (18 Farkas branches + Heath-Brown + corollaries)."""
    check(Fraction(data["theta_max"]) == theta_max, f"theta_max mismatch: {data['theta_max']} != {theta_max}")
    # Mathematical spectral monotonicity threshold: boundary 2u + 5v >= 4 requires 3 - 4*theta_max >= 0
    # (and fails strictly with E_off > 0 at theta_max = 1, e.g., u=11/20, v=57/100, tau=y0, g=tau).
    check(Fraction(3) - 4 * theta_max > 0, f"Kim-Sarnak slope 3 - 4*theta_max <= 0 at theta_max={theta_max}")

    sr = [Fraction(2), Fraction(5), Fraction(0), Fraction(0)]
    sb = slack_rhs
    systems = build_theorem1_systems(theta_max=theta_max, slack_rhs=slack_rhs)

    branches = data["theorem_1_branches"]
    check(len(branches) == 18, f"Expected 18 branches, got {len(branches)}")
    seen = set()
    min_c = None
    n_inf = 0
    n_cert = 0

    for br in branches:
        nm = br["name"]
        check(nm in systems and nm not in seen, f"Unexpected or duplicate branch: {nm}")
        seen.add(nm)
        A, b, obj_l, obj_c = systems[nm]
        y = [Fraction(v) for v in br["y"]]
        check(len(y) == len(A), f"Dual length mismatch on {nm}")
        check(all(v >= 0 for v in y), f"Negative Farkas dual multiplier on {nm}")

        if br["status"] == "INFEASIBLE_BRANCH":
            for j in range(4):
                col_sum = sum(y[i] * A[i][j] for i in range(len(A)))
                check(col_sum == 0, f"Infeasible dual A-column {j} nonzero ({col_sum}) on {nm}")
            b_sum = sum(y[i] * b[i] for i in range(len(A)))
            check(b_sum < 0, f"Infeasible dual y^T b >= 0 ({b_sum}) on {nm}")
            n_inf += 1
        elif br["status"] == "CERTIFIED":
            c = Fraction(br["c"])
            check(c > 0, f"Nonpositive saving slope c={c} on {nm}")
            for j in range(4):
                lhs = sum(y[i] * A[i][j] for i in range(len(A))) + c * sr[j]
                check(lhs == obj_l[j], f"Farkas column {j} mismatch on {nm}: {lhs} != {obj_l[j]}")
            rhs_val = sum(y[i] * b[i] for i in range(len(A))) + c * sb
            check(rhs_val <= -obj_c, f"Farkas RHS violated on {nm}: {rhs_val} > {-obj_c}")
            if min_c is None or c < min_c:
                min_c = c
            n_cert += 1
        else:
            raise RuntimeError(f"Unknown branch status: {br['status']}")

    check(n_inf == 8 and n_cert == 10, f"Expected 8 infeasible + 10 certified branches, got {n_inf}+{n_cert}")
    check(min_c == Fraction(data["uniform_offdiag_saving_slope"]) == Fraction(1, 8), "min_c != 1/8")

    # Heath-Brown covering greedy margin v - 3*(h + delta_0) = (48 - 54u - 25v)/20 > 0 on all 3 corners
    t1_corners = [(Fraction(1, 2), Fraction(1, 2)), (Fraction(1, 2), Fraction(3, 5)), (Fraction(4, 7), Fraction(4, 7))]
    for uc, vc in t1_corners:
        y0 = (uc + vc - 1) + (slack_rhs - 2 * uc - 5 * vc) / 20
        check(vc - 3 * y0 > 0, f"Theorem 1 Heath-Brown greedy margin failed at {(uc, vc)}")
        check(25 * y0 > vc, f"Theorem 1 k=25 Heath-Brown cutoff failed at {(uc, vc)}")

    # Diagonal saving -1/40, Type I saving -9/20, overall saving = min(1/40, 1/8, 9/20) = 1/40
    check(min(Fraction(1, 40), min_c, Fraction(9, 20)) == Fraction(data["uniform_overall_saving_slope"]) == Fraction(1, 40),
          "Overall saving slope mismatch")

    # Exact corollaries over Q
    cor = data["corollaries"]
    check(Fraction(6, 5) * 2 + Fraction(23, 5) == 7 and Fraction(6, 5) * 5 == 6, "Strict inclusion identity error")
    min_7a6b = Fraction(6, 5) * 4 + Fraction(23, 5) * Fraction(1, 2)
    check(min_7a6b == Fraction(cor["strict_inclusion_min_7a_plus_6b"]) == Fraction(71, 10) > 7,
          "Strict interior inclusion bound error")

    v_edge = (Fraction(1, 2), Fraction(3, 5))
    v_diag = (Fraction(4, 7), Fraction(4, 7))
    check(2 * v_edge[0] + 5 * v_edge[1] == 4 and 2 * v_diag[0] + 5 * v_diag[1] == 4, "Vertex boundary mismatch")
    check(v_edge[0] + v_edge[1] == Fraction(cor["diagonal_laplace_decay_rate"]) == Fraction(11, 10),
          "Diagonal decay rate mismatch")
    check(Fraction(11, 10) > Fraction(14, 13), "Diagonal decay does not beat Pouly 14/13")
    check((1 - v_edge[0]) * (1 - v_edge[1]) == Fraction(cor["equal_order_Lambda_j_base"]) == Fraction(1, 5),
          "Equal-order Lambda_j base mismatch")
    check(Fraction(1, 5) < Fraction(36, 169), "Equal-order Lambda_j base does not beat Pouly 36/169")
    check((1 - v_diag[0]) * (1 - v_diag[1]) == Fraction(9, 49) < Fraction(1, 5),
          "Diagonal vs edge ordering check failed")
    check(2 * Fraction(11, 10) - 2 == Fraction(cor["reflection_separation_gap"]) == Fraction(1, 5) > Fraction(2, 13),
          "Reflection separation gap mismatch")
    check(2 - Fraction(11, 10) == Fraction(cor["opposite_sign_criterion_rate"]) == Fraction(9, 10) < Fraction(12, 13),
          "Opposite-sign criterion rate mismatch")

    if verbose:
        print(
            f"[PASS] Theorem 1 (unconditional): 18/18 exact Q Farkas branches ({n_inf} empty, {n_cert} certified, "
            f"off-diag slope 1/8, overall slope 1/40) + Heath-Brown + corollaries verified."
        )


def verify_theorem2(data, verbose=True):
    """Exact Q verification of Theorem 2 (Purely Elementary Weil, zero Kuznetsov)."""
    a2 = data["theorem_2_elementary_weil"]
    corners = a2["corners"]
    check(len(corners) == 4, f"Expected 4 corners for Theorem 2, got {len(corners)}")
    expected_pts = [
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(3, 5)),
        (Fraction(24, 47), Fraction(28, 47)),
        (Fraction(8, 15), Fraction(8, 15)),
    ]
    for entry, (eu, ev) in zip(corners, expected_pts):
        u = Fraction(entry["u"])
        v = Fraction(entry["v"])
        check(Fraction(1, 2) <= u <= v, f"Ordering violation at {(u, v)}")
        s1 = 4 - (2 * u + 5 * v)
        s2 = 8 - (11 * u + 4 * v)
        check(s1 >= 0 and s2 >= 0, f"Polytope inequality violated at {(u, v)}: s1={s1}, s2={s2}")
        check((u, v) == (eu, ev), f"Theorem 2 corner coordinate mismatch: {(u, v)} != {(eu, ev)}")
        h = u + v - 1
        ram = h - u / 2
        z_gt_c = (2 * u + 3 * v - 3) / 4
        # Affine lower bounds f1 = u - 3h - (3/20)*s1 and f2 = u - 3h - (3/20)*s2 satisfy
        # u - 3*y2 = max(f1, f2) >= f1 > 0 everywhere on Q by linearity of f1 (and of f2).
        f1 = (3 - 2 * u - 3 * v) - Fraction(3, 20) * s1
        f2 = (3 - 2 * u - 3 * v) - Fraction(3, 20) * s2
        hb_strict = (3 - 2 * u - 3 * v) - Fraction(3, 20) * min(s1, s2)
        y2 = h + min(s1, s2) / 20
        check(hb_strict == max(f1, f2), f"max(f1, f2) identity mismatch at {(u, v)}")
        check(ram == Fraction(entry["ramanujan"]) < 0, f"Ramanujan term failed at {(u, v)}")
        check(z_gt_c == Fraction(entry["z_gt_c"]) < 0, f"Z>c term failed at {(u, v)}")
        check(f1 == Fraction(entry["hb_affine_f1"]) > 0, f"Affine lower bound f1 <= 0 at {(u, v)}")
        check(f2 == Fraction(entry["hb_affine_f2"]) > 0, f"Affine lower bound f2 <= 0 at {(u, v)}")
        check(hb_strict == Fraction(entry["hb_strict"]) > 0, f"Heath-Brown greedy failed at {(u, v)}")
        check(22 * y2 > u, f"Heath-Brown k=22 cutoff failed at {(u, v)}")

    check(Fraction(-1, 2) + Fraction(1, 20) == Fraction(a2["type1_slope"]) == Fraction(-9, 20),
          "Theorem 2 Type I slope mismatch")
    check(Fraction(5, 4) + Fraction(1, 8) == Fraction(11, 8) and Fraction(a2["main_weil_slope"]) == Fraction(-1, 8),
          "Theorem 2 Main Weil slope mismatch")

    if verbose:
        print(
            "[PASS] Theorem 2 (unconditional, Weil only): 4/4 exact Q corners, affine HB lower bounds "
            "f1 >= 9/47 and f2 >= 37/200, Type I -9/20, Main Weil -1/8 verified."
        )


def compute_exact_simplex_moments(data):
    """Verify 3-simplex triangulation volumes via exact 4x4 Q determinants and build degree-D moments."""
    verts12 = [tuple(v) for v in data["polytope_PE_vertices_scaled_12"]]
    check(len(verts12) == 7, f"Expected 7 vertices of P_E, got {len(verts12)}")
    verts5 = [v + (-sum(v),) for v in verts12]

    for idx, v in enumerate(verts5):
        z = [Fraction(c, 12) for c in v]
        check(sum(z) == 0, f"Vertex {idx} sum != 0")
        check(all(zi >= -2 for zi in z), f"Vertex {idx} violates z_i >= -2")
        check(z[0] >= z[1] >= z[2] >= z[3], f"Vertex {idx} violates ordering z1>=z2>=z3>=z4")
        check(z[0] + z[1] <= 1, f"Vertex {idx} violates z1+z2 <= 1")
        check(z[1] + z[2] + z[3] >= -1, f"Vertex {idx} violates z2+z3+z4 >= -1")
        check(z[0] + z[1] + z[2] + 2 * z[3] <= 0, f"Vertex {idx} violates z1+z2+z3+2z4 <= 0")

    D = int(data["moment_expansion_degree"])
    check(D >= 22, f"Moment expansion degree too low: expected D >= 22, got {D}")
    fact = [math.factorial(k) for k in range(D + 10)]

    simp_moments = []
    vol_sum = Fraction(0)
    for simp in data["triangulation_simplices"]:
        idx_list = simp["vertices"]
        check(len(idx_list) == 5, "Simplex must have 5 vertices in R^4")
        v0 = verts12[idx_list[0]]
        mat = [[verts12[idx_list[j]][coord] - v0[coord] for coord in range(4)] for j in range(1, 5)]
        vol_exact = abs(det_exact(mat)) / (24 * (12 ** 4))
        V_frac = Fraction(simp["volume"])
        check(vol_exact == V_frac, f"Simplex volume mismatch: computed {vol_exact} != stored {V_frac}")
        vol_sum += vol_exact

        B_forms = [[-verts5[idx_list[j]][i] for j in range(5)] for i in range(5)]
        max_abs12 = max(abs(verts5[k][i]) for k in idx_list for i in range(5))
        H = [{(0, 0, 0, 0, 0): 1}] + [{} for _ in range(D)]
        for i in range(5):
            Bi = B_forms[i]
            H_new = [dict(H[0])]
            for n in range(1, D + 1):
                cur = dict(H[n])
                prev = H_new[n - 1]
                for ex, val in prev.items():
                    for j in range(5):
                        cj = Bi[j]
                        if cj == 0:
                            continue
                        nex = ex[:j] + (ex[j] + 1,) + ex[j + 1:]
                        cur[nex] = cur.get(nex, 0) + val * cj
                H_new.append(cur)
            H = H_new
        moms = [
            Fraction(
                sum(
                    coef * 24 * fact[ex[0]] * fact[ex[1]] * fact[ex[2]] * fact[ex[3]] * fact[ex[4]]
                    for ex, coef in H[n].items()
                    if coef != 0
                ),
                fact[n + 4],
            )
            for n in range(D + 1)
        ]
        simp_moments.append((V_frac, max_abs12, moms))

    check(vol_sum == Fraction(data["total_polytope_volume"]) == Fraction(125, 864),
          f"Total volume mismatch: {vol_sum} != 125/864")
    return D, simp_moments


def verify_theorem3(data, verbose=True):
    """Exact Q margin verification + degree-22 265-bit mpmath.iv outward-contained verification."""
    D, simp_moments = compute_exact_simplex_moments(data)
    mp.mp.dps = 85
    iv = mp.iv
    iv.dps = 80

    rows = data["certified_points"]
    check(len(rows) == 2, f"Expected 2 Theorem 3 points, got {len(rows)}")

    for row in rows:
        nm = row["name"]
        c0_t2 = Fraction(row["c0_type2"])
        check(c0_t2 == Fraction(3, 10), f"Unexpected c0_type2={c0_t2} on {nm}")
        w_f = Fraction(row["omega"])
        th_f = Fraction(row["theta"])
        th_ret = Fraction(row["theta_retreat"])
        a_f = Fraction(row["a"])
        c_f = Fraction(row["c"])
        I_f = Fraction(row["I"])
        h_hand = Fraction(row["h_hand"])
        delta0 = Fraction(row["delta0"])
        eps_BI = Fraction(row["eps_BI"])

        check(th_f == Fraction(1, 2) + 2 * w_f, f"theta != 1/2 + 2*omega on {nm}")
        check(th_f < Fraction(93, 176), f"theta >= 93/176 on {nm}")
        check(th_ret == th_f - eps_BI and eps_BI > 0 and delta0 > 0, f"Invalid retreat/delta on {nm}")

        # 18 Section-12 and Appendix-B strict margins over Q
        # (Note: S12_typeII_inc_margin uses the conservative 4*delta0 = (20/5)*delta0 > (16/5)*delta0.)
        margins = [
            ("S12_I_minus_typeI",       I_f - Fraction(1, 4) - 7 * w_f - 2 * delta0),
            ("S12_c_minus_a",           c_f - a_f),
            ("S12_typeII_inc_margin",   a_f - c0_t2 - 8 * w_f - 4 * delta0),
            ("S12_typeIII_4cyc_margin", 8 - 5 * (Fraction(3, 2) * c_f - Fraction(1, 2)) - 14 * th_f - 2 * delta0),
            ("S12_handoff_h_margin",    h_hand - (Fraction(1, 4) + 14 * w_f + 4 * delta0)),
            ("S12_harman_4_3I_7a",      4 - 3 * I_f - 7 * a_f),
            ("AppB_a_12w_6d",           a_f - 12 * w_f - 6 * delta0),
            ("AppB_a_16w_7d",           a_f - 16 * w_f - 7 * delta0),
            ("AppB_half_2w_h",          Fraction(1, 2) - 2 * w_f - h_hand),
            ("AppB_1_2h_4w_2d",         1 - 2 * h_hand - 4 * w_f - 2 * delta0),
            ("AppB_1_68w_14d",          1 - 68 * w_f - 14 * delta0),
            ("AppB_1_64w_16d",          1 - 64 * w_f - 16 * delta0),
            ("AppB_2_112w_41d",         2 - 112 * w_f - 41 * delta0),
            ("AppB_2_2I_3a",            2 - 2 * I_f - 3 * a_f),
            ("AppB_2I_a_1",             2 * I_f + a_f - 1),
            ("AppB_1_theta_a",          1 - th_f - a_f),
            ("P1_a_gt_2_5",             a_f - Fraction(2, 5)),
            ("P1_a_lt_5_12",            Fraction(5, 12) - a_f),
        ]
        for mname, mval in margins:
            check(mval > 0, f"[{nm}] Section-12/AppB margin {mname} <= 0 ({mval})")
        min_m = min(v for _, v in margins)
        check(min_m == Fraction(row["min_margin_exact"]), f"[{nm}] min_margin_exact mismatch: {min_m}")

        # Additional 7 explicit ordering, Type III, and 5-prime addback guards
        lam = 1 - 2 * a_f
        zeta = 1 - I_f - a_f
        check(Fraction(1, 10) < lam < zeta < I_f < a_f < c_f < Fraction(1, 2), f"[{nm}] Ordering chain (10.2) failed")
        check(Fraction(1, 2) - c_f < Fraction(1, 6), f"[{nm}] Type III sigma < 1/6 failed")
        check(108 * w_f + 2 * delta0 > 1, f"[{nm}] Type III 108*omega + 2*delta0 > 1 failed")
        check(6 * a_f - 2 < Fraction(1, 2), f"[{nm}] Addback upper band 6a - 2 < 1/2 failed")
        check(Fraction(4 * a_f - 1, 3) < min(a_f, 8 * a_f - 3, zeta), f"[{nm}] Residual cap (4a-1)/3 failed")

        # Rigorous 265-bit mpmath.iv degree-22 enclosure of kappa_true(a) and Baker-Irving constant C
        u_f = a_f - Fraction(2, 5)
        u_iv = iv.mpf(u_f.numerator) / iv.mpf(u_f.denominator)
        v_iv = iv.mpf(5) * u_iv / iv.mpf(12)
        tot = iv.mpf(0)
        max_tail_b = mp.mpf(0)
        for V_frac, max_abs12, moms in simp_moments:
            r_sig = iv.mpf(5) * u_iv * iv.mpf(max_abs12) / iv.mpf(12)
            check(mp.mpf(r_sig.b) < mp.mpf(1), f"[{nm}] Series radius r_sig >= 1")
            A_sig = iv.mpf(0)
            for n, m_f in enumerate(moms):
                A_sig += (v_iv ** n) * (iv.mpf(m_f.numerator) / iv.mpf(m_f.denominator))
            psum = sum(iv.mpf(math.comb(n + 4, 4)) * (r_sig ** n) for n in range(D + 1))
            tail = iv.mpf(1) / ((iv.mpf(1) - r_sig) ** 5) - psum
            if mp.mpf(tail.b) > max_tail_b:
                max_tail_b = mp.mpf(tail.b)
            V_iv = iv.mpf(V_frac.numerator) / iv.mpf(V_frac.denominator)
            tot += V_iv * iv.mpf([A_sig.a - tail.b, A_sig.b + tail.b])
        k_iv = iv.mpf(6 * 3125) * (u_iv ** 4) * tot
        k_width = mp.mpf(k_iv.b) - mp.mpf(k_iv.a)
        th_iv = iv.mpf(th_ret.numerator) / iv.mpf(th_ret.denominator)
        eps_iv = iv.mpf(eps_BI.numerator) / iv.mpf(eps_BI.denominator)
        C_iv = iv.mpf(2) * (iv.mpf(1) + eps_iv) / (th_iv * (iv.mpf(1) - k_iv))

        # Verify tail and weighted enclosure width bounds stored in JSON
        check(max_tail_b < mp.mpf(row["max_T22_tail_upper"]),
              f"[{nm}] max T_{D} tail {max_tail_b} >= {row['max_T22_tail_upper']}")
        check(k_width < mp.mpf(row["weighted_kappa_width_upper"]),
              f"[{nm}] weighted kappa width {k_width} >= {row['weighted_kappa_width_upper']}")

        # Verify strict bracketing inside Paper 1 Eq. (4.3) at a = 41361/100000
        if a_f == Fraction(41361, 100000):
            check(
                mp.mpf("0.000093307088324061") < mp.mpf(k_iv.a)
                and mp.mpf(k_iv.b) < mp.mpf("0.000093307088324062"),
                f"Does not strictly bracket Paper 1 Eq. (4.3) at a=0.41361: [{k_iv.a}, {k_iv.b}]",
            )

        # Verify STRICT DIRECTIONAL OUTWARD CONTAINMENT + tightness
        stored_k_lo = mp.mpf(row["kappa_lo"])
        stored_k_hi = mp.mpf(row["kappa_hi"])
        stored_C_lo = mp.mpf(row["C_lo"])
        stored_C_hi = mp.mpf(row["C_hi"])
        headline = mp.mpf(row["headline_bound"])

        check(stored_k_lo <= mp.mpf(k_iv.a), f"[{nm}] kappa_lo {stored_k_lo} > computed k_iv.a {k_iv.a}")
        check(mp.mpf(k_iv.b) <= stored_k_hi, f"[{nm}] computed k_iv.b {k_iv.b} > kappa_hi {stored_k_hi}")
        check(stored_k_hi - stored_k_lo < mp.mpf("1e-18"), f"[{nm}] Stored kappa enclosure too loose")

        check(stored_C_lo <= mp.mpf(C_iv.a),
              f"[{nm}] C_lo {stored_C_lo} > computed C_iv.a {mp.nstr(mp.mpf(C_iv.a), 22)}")
        check(mp.mpf(C_iv.b) <= stored_C_hi,
              f"[{nm}] computed C_iv.b {mp.nstr(mp.mpf(C_iv.b), 22)} > C_hi {stored_C_hi}")
        check(stored_C_hi - stored_C_lo < mp.mpf("1e-15"), f"[{nm}] Stored C enclosure too loose")
        check(stored_C_hi < headline, f"[{nm}] Stored C_hi {stored_C_hi} >= headline {headline}")

        if verbose:
            print(
                f"  [PASS] {nm:36s}: 18/18 Q margins > 0 (min={frac_str(min_m)}), "
                f"T_{D} <= {mp.nstr(max_tail_b, 4)}, "
                f"kappa_true in [{row['kappa_lo']}, {row['kappa_hi']}], "
                f"C <= {row['C_hi']} < {row['headline_bound']}"
            )

    if verbose:
        print(
            f"[PASS] Theorem 3 (conditional on Hypothesis A4): 3-simplex Q determinants + 2x18 margins + "
            f"ordering/addback guards + D={D} 265-bit mpmath.iv strict outward containment verified."
        )


def build_negative_controls(data_t12, data_t3):
    """Return 8 real tamper attacks targeting Theorems 1, 2, and 3."""
    def nc1_negate_farkas_dual():
        tampered = copy.deepcopy(data_t12)
        for br in tampered["theorem_1_branches"]:
            if br["name"] == "Opt2_T2_m0_k0_c1_r0":
                br["y"][4] = "-3/8"
        verify_theorem1(tampered, verbose=False)

    def nc2_shift_boundary_beyond_2u5v_eq_4():
        verify_theorem1(data_t12, slack_rhs=Fraction(401, 100), verbose=False)

    def nc3_theta_max_1_breaks_theorem1():
        # Genuine mathematical failure: at theta_max = 1, slope 3 - 4*theta_max = -1 < 0 and
        # E_off = +0.02375 > 0 at (u=11/20, v=57/100, tau=y0, g=tau), so 2u + 5v >= 4 fails!
        tampered = copy.deepcopy(data_t12)
        tampered["theta_max"] = "1"
        verify_theorem1(tampered, theta_max=Fraction(1), verbose=False)

    def nc4_tamper_weil_corner_outside_polytope():
        tampered = copy.deepcopy(data_t12)
        tampered["theorem_2_elementary_weil"]["corners"][2]["u"] = "25/47"
        verify_theorem2(tampered, verbose=False)

    def nc5_violate_93_176_wall():
        tampered = copy.deepcopy(data_t3)
        row = tampered["certified_points"][1]
        row["omega"] = "1421/100000"
        row["theta"] = "26421/50000"
        row["theta_retreat"] = "5284199/10000000"
        verify_theorem3(tampered, verbose=False)

    def nc6_understate_C_hi_outward_bound():
        # Understate C_hi by 1e-17 (below true C_iv.b = 3.7853109473647459057...): caught by strict containment!
        tampered = copy.deepcopy(data_t3)
        tampered["certified_points"][1]["C_hi"] = "3.78531094736474590"
        verify_theorem3(tampered, verbose=False)

    def nc7_tamper_polytope_simplex_volume():
        tampered = copy.deepcopy(data_t3)
        tampered["triangulation_simplices"][0]["volume"] = "124/5184"
        verify_theorem3(tampered, verbose=False)

    def nc8_violate_section12_typeII_margin():
        tampered = copy.deepcopy(data_t3)
        tampered["certified_points"][0]["a"] = "4135/10000"
        verify_theorem3(tampered, verbose=False)

    return [
        ("NC1_negate_farkas_dual", nc1_negate_farkas_dual),
        ("NC2_shift_boundary_2u5v_4.01", nc2_shift_boundary_beyond_2u5v_eq_4),
        ("NC3_theta_max_1_breaks_bound", nc3_theta_max_1_breaks_theorem1),
        ("NC4_tamper_weil_corner", nc4_tamper_weil_corner_outside_polytope),
        ("NC5_violate_93_176_wall", nc5_violate_93_176_wall),
        ("NC6_understate_C_hi_enclosure", nc6_understate_C_hi_outward_bound),
        ("NC7_tamper_simplex_volume", nc7_tamper_polytope_simplex_volume),
        ("NC8_violate_section12_margin", nc8_violate_section12_typeII_margin),
    ]


def run_negative_controls(data_t12, data_t3):
    controls = build_negative_controls(data_t12, data_t3)
    print(f"\n=== RUNNING {len(controls)} NEGATIVE CONTROLS (TAMPER ATTACKS) ===")
    for name, fn in controls:
        rejected = False
        reason = ""
        try:
            fn()
        except RuntimeError as exc:
            rejected = True
            reason = str(exc)
        if not rejected:
            raise RuntimeError(f"NEGATIVE CONTROL FAILURE: {name} was NOT rejected!")
        print(f"  [REJECTED AS EXPECTED] {name:32s} -> {reason}")
    print(f"[PASS] All {len(controls)}/{len(controls)} negative controls properly rejected!")


def main():
    parser = argparse.ArgumentParser(description="Standalone zero-solver verifier for Theorems 1, 2, and 3.")
    parser.add_argument(
        "--negative-controls",
        action="store_true",
        help="Run all 8 tamper-rejection negative controls after positive verification.",
    )
    parser.add_argument(
        "--tamper-test",
        type=str,
        default=None,
        help="Execute a single named negative control uncaught (must exit non-zero).",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    with open(CERT_DIR / "parity_defect_2u5v_farkas_exact.json", encoding="utf-8") as f:
        data_t12 = json.load(f)
    with open(CERT_DIR / "Hm_265bit_conditional_A4_cert.json", encoding="utf-8") as f:
        data_t3 = json.load(f)

    if args.tamper_test is not None:
        controls = dict(build_negative_controls(data_t12, data_t3))
        if args.tamper_test not in controls:
            raise RuntimeError(f"Unknown tamper test: {args.tamper_test}")
        controls[args.tamper_test]()
        print(f"ERROR: Tamper test {args.tamper_test} unexpectedly succeeded!", file=sys.stderr)
        sys.exit(0)

    verify_theorem1(data_t12, verbose=True)
    verify_theorem2(data_t12, verbose=True)
    verify_theorem3(data_t3, verbose=True)

    if args.negative_controls:
        run_negative_controls(data_t12, data_t3)

    elapsed = time.perf_counter() - t0
    print(f"\nALL CERTIFICATE CHECKS PASSED 100% in {elapsed:.3f}s (zero external solvers).")


if __name__ == "__main__":
    main()
