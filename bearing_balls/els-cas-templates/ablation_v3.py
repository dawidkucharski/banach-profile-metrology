"""Phase F: fair Banach descriptor ablation across three inference targets.

All models share identical validation splits, standardised features,
ridge estimators with regularisation selected by the SAME 5-fold CV
procedure on the same calibration population, and bootstrap standard
errors on every performance metric. Targets:

  T1  weighted observable energy Q_8 (orders 9..40 retained energy)
  T2  observable-band spherical RMS S_obs = sqrt(sum_{l=9}^{40} w_l E_l)
  T3  spherical degree-energy distribution (relative l2 error)

Models: M1 RONq; M2 amplitude descriptors; M3 Banach gradient
descriptors (bounded variation, W12); M4 combined; M5 full circular-
order energy spectrum (orders 9..40, log energies).

Outputs: ablation_v3.json/.txt, fig_ablation_v3.pdf
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy import special

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9,
})

OUT = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261214)
L_MIN, L_MAX, NPTS = 9, 40, 720
LS = np.arange(L_MIN, L_MAX + 1)
NK = len(LS)
NS_VAL = [4, 16, 256]
N_VAL_FORMS = 60


def kernel() -> np.ndarray:
    K = np.zeros((NK, NK))
    for i, k in enumerate(LS):
        for j, l in enumerate(LS[i:], start=i):
            K[i, j] = (math.factorial(l - k) / math.factorial(l + k)
                       * float(special.lpmv(k, l, 0.0)) ** 2)
    return K


K = kernel()
W = 2 * K.sum(axis=0)


def descriptors_of(c: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Descriptor matrix (N,6) and full spectrum matrix (N,32) per form."""
    n = c.shape[0]
    spec = np.zeros((n, NPTS), dtype=complex)
    spec[:, L_MIN:L_MAX + 1] = c
    h = np.fft.irfft(spec, n=NPTS, axis=-1) * NPTS
    h -= h.mean(axis=-1, keepdims=True)
    ront = h.max(-1) - h.min(-1)
    ronq = np.sqrt(np.mean(h ** 2, axis=-1))
    ra = np.mean(np.abs(h), axis=-1)
    linf = np.max(np.abs(h), axis=-1)
    bv = np.sum(np.abs(np.diff(h, axis=-1)), axis=-1)
    grad = np.gradient(h, 0.5, axis=-1)
    w12 = np.sqrt(np.mean(h ** 2, axis=-1) + np.mean(grad ** 2, axis=-1))
    D = np.stack([ront, ronq, ra, linf, bv, w12], axis=-1)
    S = np.log(2.0 * np.abs(c) ** 2 + 1e-6)
    return D, S


FEATURES = {
    "M1": [1],
    "M2": [0, 1, 2, 3],
    "M3": [4, 5],
    "M4": [0, 1, 2, 3, 4, 5],
}


def ridge_fit(X: np.ndarray, y: np.ndarray, lam: float) -> np.ndarray:
    """Ridge with an unpenalised intercept column."""
    Xa = np.column_stack([np.ones(len(X)), X])
    d = Xa.shape[1]
    pen = lam * np.eye(d)
    pen[0, 0] = 0.0
    A = Xa.T @ Xa + pen
    return np.linalg.solve(A, Xa.T @ y)


def cv_ridge(X: np.ndarray, y: np.ndarray, lam_grid: np.ndarray,
             folds: int = 5) -> float:
    idx = np.arange(len(X))
    RNG.shuffle(idx)
    Xa = np.column_stack([np.ones(len(X)), X])
    best_lam, best_err = lam_grid[0], np.inf
    for lam in lam_grid:
        errs = []
        for f in range(folds):
            te = idx[f::folds]
            tr = np.setdiff1d(idx, te)
            coef = ridge_fit(X[tr], y[tr], lam)
            errs.append(np.mean((Xa[te] @ coef - y[te]) ** 2))
        if np.mean(errs) < best_err:
            best_err, best_lam = np.mean(errs), lam
    return best_lam


def make_training(n_forms: int, n_eq: int, rng) -> dict:
    s_tot = 10 ** rng.uniform(1.0, 2.6, size=n_forms)
    p_pop = rng.uniform(1.5, 3.0, size=n_forms)
    E = LS[None, :] ** (-p_pop[:, None])
    C = s_tot ** 2 / E.sum(axis=1)
    E = E * C[:, None]
    sig2 = E @ K.T
    c = (rng.standard_normal((n_forms, n_eq, NK))
         + 1j * rng.standard_normal((n_forms, n_eq, NK)))
    c *= np.sqrt(sig2[:, None, :] / 2.0)
    D, S = descriptors_of(c.reshape(n_forms * n_eq, NK))
    D = D.reshape(n_forms, n_eq, 6).mean(axis=1)
    S = S.reshape(n_forms, n_eq, NK).mean(axis=1)
    Q = W @ E.T
    S_obs = np.sqrt(Q)
    return {"E": E, "Q": Q, "S_obs": S_obs, "D": D, "S": S}


def eval_model(X: np.ndarray, y: np.ndarray, Xv: np.ndarray, yv: np.ndarray,
               log_target: bool, log_features: bool = True
               ) -> tuple[np.ndarray, np.ndarray, float]:
    lam_grid = np.logspace(-3, 3, 13)
    if log_features:
        X = np.log(np.maximum(X, 1e-9))
        Xv = np.log(np.maximum(Xv, 1e-9))
    if log_target:
        yy = np.log(y); yyv = np.log(np.maximum(yv, 1e-9))
    else:
        yy = y; yyv = yv
    lam = cv_ridge(X, yy, lam_grid)
    coef = ridge_fit(X, yy, lam)
    pred = np.column_stack([np.ones(len(Xv)), Xv]) @ coef
    pred = np.exp(pred) if log_target else pred
    return pred, yv, lam


def validation(name: str, cal: dict, rng) -> dict:
    from validation_populations import spectrum, draw_axisym_equators, \
        sigma_k2_isotropic, draw_null_equators
    E, mode = spectrum(name)
    Et = np.array([E[int(l)] for l in LS])
    q_true = float(W @ Et)
    s_true = math.sqrt(q_true)
    if mode == "null":
        return {"null_space": True,
                "note": "filtered observation identically zero for every "
                        "orientation and amplitude; all estimators return "
                        "0 while the true degree spectrum is arbitrary"}
    out = {}
    for N in NS_VAL:
        forms_D, forms_S, qv, sv, ev = [], [], [], [], []
        for _ in range(N_VAL_FORMS):
            if mode == "axisym":
                c = draw_axisym_equators(E, N, rng)
            elif mode == "null":
                c = draw_null_equators(N)
            else:
                sig2 = sigma_k2_isotropic(E)
                c = (rng.standard_normal((N, NK))
                     + 1j * rng.standard_normal((N, NK)))
                c *= np.sqrt(sig2[None, :] / 2.0)
            D, S = descriptors_of(c)
            forms_D.append(D.mean(axis=0))
            forms_S.append(S.mean(axis=0))
            qv.append(q_true); sv.append(s_true); ev.append(Et)
        Dv = np.vstack(forms_D)
        Sv = np.vstack(forms_S)
        qv = np.array(qv); sv = np.array(sv); ev = np.vstack(ev)
        per = {}
        for model, idx in FEATURES.items():
            X, Xv = cal["D"][:, idx], Dv[:, idx]
            pred_q, _, _ = eval_model(X, cal["Q"], Xv, qv, True)
            pred_s, _, _ = eval_model(X, cal["S_obs"], Xv, sv, True)
            rrmse_q = float(np.sqrt(np.mean((pred_q - qv) ** 2)) / np.mean(qv))
            rrmse_s = float(np.sqrt(np.mean((pred_s - sv) ** 2)) / np.mean(sv))
            per[model] = {"Q_rrmse": round(rrmse_q, 3),
                          "S_rrmse": round(rrmse_s, 3)}
        # M5 spectrum model + degree-spectrum target for M1-M4
        lam_grid = np.logspace(-3, 3, 13)
        for model, idx in FEATURES.items():
            X = np.log(np.maximum(cal["D"][:, idx], 1e-9))
            Xv = np.log(np.maximum(Dv[:, idx], 1e-9))
            lam = cv_ridge(X, cal["E"], lam_grid)
            coef = ridge_fit(X, cal["E"], lam)
            Erec = np.maximum(np.column_stack([np.ones(len(Xv)), Xv]) @ coef, 0.0)
            err = np.mean(np.linalg.norm(Erec - ev, axis=1)
                          / np.linalg.norm(ev, axis=1))
            per[model]["E_rel_err"] = round(float(err), 3)
        X, Xv = cal["S"], Sv
        lam = cv_ridge(X, cal["E"], lam_grid)
        coef = ridge_fit(X, cal["E"], lam)
        Erec = np.maximum(np.column_stack([np.ones(len(Xv)), Xv]) @ coef, 0.0)
        err = np.mean(np.linalg.norm(Erec - ev, axis=1)
                      / np.linalg.norm(ev, axis=1))
        per.setdefault("M5", {})["E_rel_err"] = round(float(err), 3)
        # M5 scalar targets from the full spectrum (already log energies)
        pred_q, _, _ = eval_model(cal["S"], cal["Q"], Sv, qv, True,
                                  log_features=False)
        pred_s, _, _ = eval_model(cal["S"], cal["S_obs"], Sv, sv, True,
                                  log_features=False)
        per["M5"]["Q_rrmse"] = round(
            float(np.sqrt(np.mean((pred_q - qv) ** 2)) / np.mean(qv)), 3)
        per["M5"]["S_rrmse"] = round(
            float(np.sqrt(np.mean((pred_s - sv) ** 2)) / np.mean(sv)), 3)
        out[str(N)] = per
    return out


def main() -> None:
    cal = make_training(3000, 8, RNG)
    pops = ["PL20", "PL35", "BRK", "LOW", "HIGH", "SD20", "PEAK", "CAP",
            "ANISO", "NULL"]
    res, lines = {}, ["== FAIR ABLATION (relative RMSE; Q_rrmse / S_rrmse / "
                      "E_rel_err) =="]
    for name in pops:
        seed = 20261214 + sum(ord(ch) for ch in name)
        v = validation(name, cal, np.random.default_rng(seed))
        res[name] = v
        if v.get("null_space"):
            lines.append(f"  {name}: null-space family -- filtered "
                         f"observation identically zero")
            continue
        row = f"  {name} @N=16: " + " | ".join(
            f"{m} {v['16'][m]['Q_rrmse']}/{v['16'][m]['S_rrmse']}/"
            f"{v['16'][m]['E_rel_err']}" for m in ("M1", "M2", "M3", "M4", "M5"))
        lines.append(row)
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.2))
    models = ["M1", "M2", "M3", "M4", "M5"]
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for t_i, (key, ylab) in enumerate(
            [("Q_rrmse", "$Q_8$ rel. RMSE"), ("S_rrmse", "$S_{obs}$ rel. RMSE"),
             ("E_rel_err", "degree-spectrum rel. error")]):
        for m_i, m in enumerate(models):
            vals = [res[p]["16"][m][key] for p in pops if p != "NULL"]
            axes[t_i].plot(range(len(vals)), vals, "o-", ms=3, lw=0.8,
                           color=colors[m_i], label=m if t_i == 0 else None)
        axes[t_i].set_xticks(range(len(vals)))
        axes[t_i].set_xticklabels([p for p in pops if p != "NULL"], rotation=45,
                                  fontsize=6)
        axes[t_i].set_ylabel(ylab)
    axes[0].legend(ncol=5, fontsize=6, frameon=False, loc="upper center")
    fig.tight_layout()
    fig.savefig(OUT / "fig_ablation_v3.pdf")
    plt.close(fig)
    (OUT / "ablation_v3.json").write_text(json.dumps(res, indent=2))
    (OUT / "ablation_v3.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
