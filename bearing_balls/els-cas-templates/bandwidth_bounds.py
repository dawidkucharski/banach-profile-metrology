"""Phase B: finite-bandwidth observability weights and corrected bounds.

Computes w_l^{(K,M)} = 2 sum_{k=K+1}^{min(M,l)} (l-k)!/(l+k)! [P_l^k(0)]^2
for lower/upper circular-order cut-offs (K, M) and degree windows, and
derives exactly which inequalities hold for which quantity:

  Q := E_R[ 2 sum_{k>K} |c_k|^2 ] = sum_{l>K} w_l^{(K,inf)} E_l   (ideal)

  1. Unconditional (ideal chain, no truncation):
       sqrt(Q) <= S_{>=9} <= sqrt(Q / w_min)      w_min = w_10 = 0.352394
     with S_{>=9}^2 = sum_{l>=9} E_l. The lower bound uses w_l <= 1.
  2. Upper bound on the degree window S_{9..D} follows from S_{9..D} <= S_{>=9}.
  3. A finite LOWER bound on S_{9..D} holds only under a degree
     truncation E_l = 0 for l > D (band-limitedness):
       sqrt(Q / w_max(D)) <= S_{9..D} <= sqrt(Q / w_min(D))
     with w_min/w_max over l in [9, D].
  4. Statistical envelope: with Q in a (non-validated, illustrative)
     Student-t interval [Q_L, Q_U], S_{>=9} in
     [sqrt(max(Q_L,0)), sqrt(Q_U/w_min)] under the same model conditions.

Outputs: bandwidth_bounds.json / .txt
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy import special

OUT = Path(__file__).resolve().parent

K_LO = 8                       # orders 1..8 removed
L_MAX = 200
K_MAX = 160


def kernel(l: int, k: int) -> float:
    if k > l:
        return 0.0
    if (l - k) % 2:
        return 0.0                                   # P_l^k(0) = 0
    from scipy.special import gammaln
    log_p = (k * math.log(2.0) - 0.5 * math.log(math.pi)
             + gammaln((l + k + 1) / 2.0) - gammaln((l - k) / 2.0 + 1.0))
    log_k = gammaln(l - k + 1) - gammaln(l + k + 1) + 2.0 * log_p
    return math.exp(log_k)


def w_lm(l: int, kmin: int, kmax: int) -> float:
    return 2.0 * sum(kernel(l, k) for k in range(kmin, min(l, kmax) + 1))


def main() -> None:
    # weights for (K=8, M=40), (K=8, M=160), and infinite M
    w40 = {l: w_lm(l, K_LO + 1, 40) for l in range(K_LO + 1, L_MAX + 1)}
    w160 = {l: w_lm(l, K_LO + 1, 160) for l in range(K_LO + 1, L_MAX + 1)}
    winf = {l: w_lm(l, K_LO + 1, l) for l in range(K_LO + 1, L_MAX + 1)}
    windows = {40: w40, 160: w160}

    # unconditional quantities (infinite support l >= 9)
    wmin_inf = min(winf[l] for l in range(9, L_MAX + 1))
    wmin_at = min((l for l in range(9, L_MAX + 1)), key=lambda l: winf[l])
    wmax_inf = max(winf[l] for l in range(9, L_MAX + 1))       # -> 1 for large l

    # per-window min/max over l in [9, D]
    res = {"w_min_inf": wmin_inf, "w_min_at_l": wmin_at, "w_max_inf_200": wmax_inf,
           "weights_M40": {str(l): round(w40[l], 6) for l in range(9, 41)},
           "weights_M160": {str(l): round(w160[l], 6)
                            for l in list(range(9, 41)) + [80, 120, 160, 200]},
           "windows": {}}
    for D, wtab in windows.items():
        lw = np.array([wtab[l] for l in range(9, D + 1)])
        res["windows"][str(D)] = {"w_min": float(lw.min()),
                                  "w_min_l": int(np.argmin(lw)) + 9,
                                  "w_max": float(lw.max()),
                                  "w_max_l": int(np.argmax(lw)) + 9}

    # experimental inputs
    Q = {"ball 1": 1784.0, "ball 2": 738.8}
    SE = {"ball 1": 579.4, "ball 2": 137.5}
    DF = 3.0
    t975 = 3.182446              # t_{0.975}(3)

    lines = ["== FINITE-BANDWIDTH OBSERVABILITY WEIGHTS AND BOUNDS ==",
             f"w_min(inf support) = {wmin_inf:.6f} at l={wmin_at}; "
             f"w_max over l<=200 = {wmax_inf:.6f} (-> 1 as l->inf)"]
    for ball, q in Q.items():
        s_lo_inf = math.sqrt(q)                      # lower bound on S_{>=9}
        s_hi_inf = math.sqrt(q / wmin_inf)           # upper bound on S_{>=9}
        ql = max(q - t975 * SE[ball], 0.0)
        qu = q + t975 * SE[ball]
        env_lo = math.sqrt(ql)
        env_hi = math.sqrt(qu / wmin_inf)
        lines.append(
            f"{ball}: Q={q} nm^2 (SE {SE[ball]}): S_{{>=9}} in "
            f"[{s_lo_inf:.1f}, {s_hi_inf:.1f}] nm (deterministic, ideal); "
            f"illustrative t-envelope [{env_lo:.1f}, {env_hi:.1f}] nm")
        for D, wtab in windows.items():
            wmin = min(wtab[l] for l in range(9, D + 1))
            wmax = max(wtab[l] for l in range(9, D + 1))
            lines.append(
                f"  window 9..{D}: conditional band-limited bounds "
                f"S_{{9..{D}}} in [{math.sqrt(q / wmax):.1f}, "
                f"{math.sqrt(q / wmin):.1f}] nm (E_l=0 for l>{D})")
        res[f"{ball}"] = {
            "Q_nm2": q, "SE_nm2": SE[ball],
            "S_inf_bounds_nm": [round(s_lo_inf, 1), round(s_hi_inf, 1)],
            "S_inf_t_envelope_nm": [round(env_lo, 1), round(env_hi, 1)],
            "window_bounds": {
                str(D): [round(math.sqrt(q / min(wtab[l] for l in range(9, D + 1))), 1),
                         round(math.sqrt(q / max(wtab[l] for l in range(9, D + 1))), 1)]
                for D, wtab in windows.items()}}
    # high-degree leakage sensitivity: PL spectrum E_l = C l^-2 on l<=200,
    # fraction of measured circular energy 9..40 that comes from l>=41
    for slope in (2.0, 3.0, 4.0):
        e = np.array([l ** (-slope) for l in range(9, L_MAX + 1)])
        q40_all = sum(w40[l] * e[l - 9] for l in range(9, L_MAX + 1))
        q40_hi = sum(w40[l] * e[l - 9] for l in range(41, L_MAX + 1))
        lines.append(f"  PL slope {slope}: measured-band (9..40) energy from "
                     f"degrees >=41 = {100 * q40_hi / q40_all:.1f}%")
        res[f"leakage_slope{slope}"] = round(100 * q40_hi / q40_all, 1)

    (OUT / "bandwidth_bounds.json").write_text(json.dumps(res, indent=2))
    (OUT / "bandwidth_bounds.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
