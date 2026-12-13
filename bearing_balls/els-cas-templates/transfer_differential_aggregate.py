"""Aggregate the differential (paired-injection) transfer operator results.

Reads differential/<session>/kNNN_aAAA.json, computes per-session
summaries (gain, phase, leakage vs order; amplitude sweep) and compares
the differential gain with the old difference-of-squared-RMS estimator.

Outputs: transfer_differential.json / .txt and fig_transfer_differential.pdf
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 9,
    "axes.labelsize": 9, "axes.titlesize": 9,
})

OUT = Path(__file__).resolve().parent


def main() -> None:
    root = OUT / "differential"
    summary, lines = {}, ["== DIFFERENTIAL TRANSFER OPERATOR =="]
    for session in sorted(d.name for d in root.iterdir() if d.is_dir()):
        rows = [json.loads(f.read_text()) for f in
                sorted((root / session).glob("k*_a100.json"))]
        by_order = {r["order"]: r for r in rows}
        ks = sorted(by_order)
        gains = [by_order[k]["gain"] for k in ks]
        phases = [by_order[k]["phase_deg"] for k in ks]
        leaks = [by_order[k]["leakage_rel"] for k in ks]
        pass_band = [g for k, g in zip(ks, gains) if 9 <= k <= 160]
        summary[session] = {
            "pass_min": round(min(pass_band), 3),
            "pass_max": round(max(pass_band), 3),
            "mean_phase_deg": round(float(np.mean(phases)), 1),
            "phase_sd_deg": round(float(np.std(phases)), 1),
            "mean_leakage": round(float(np.mean(leaks)), 3),
            "max_leakage": round(float(np.max(leaks)), 3)}
        lines.append(f"  {session}: pass gain {min(pass_band):.2f}.."
                     f"{max(pass_band):.2f}; phase "
                     f"{np.mean(phases):.1f}+-{np.std(phases):.1f} deg; "
                     f"leakage mean {np.mean(leaks):.3f} "
                     f"max {np.max(leaks):.3f}")
        # amplitude sweep
        for k in (10, 20, 30):
            for f in sorted((root / session).glob(f"k{k:03d}_a*.json")):
                if "_a100" in f.stem:
                    continue
                r = json.loads(f.read_text())
                lines.append(f"    k={r['order']:2d} a={r['amp_nm']:.0f}: "
                             f"gain={r['gain']:.3f} "
                             f"phase={r['phase_deg']:.1f} "
                             f"leak={r['leakage_rel']:.3f}")

    (OUT / "transfer_differential.json").write_text(json.dumps(summary, indent=2))
    (OUT / "transfer_differential.txt").write_text("\n".join(lines) + "\n")

    fig, axes = plt.subplots(3, 1, figsize=(6.8, 5.4), sharex=True)
    for session in summary:
        rows = [json.loads(f.read_text()) for f in
                sorted((root / session).glob("k*_a100.json"))]
        ks = sorted(r["order"] for r in rows)
        g = [next(r["gain"] for r in rows if r["order"] == k) for k in ks]
        ph = [next(r["phase_deg"] for r in rows if r["order"] == k) for k in ks]
        lk = [next(r["leakage_rel"] for r in rows if r["order"] == k) for k in ks]
        axes[0].plot(ks, g, lw=0.7, alpha=0.8, label=session)
        axes[1].plot(ks, ph, lw=0.7, alpha=0.8)
        axes[2].semilogy(ks, [max(x, 1e-4) for x in lk], lw=0.7, alpha=0.8)
    axes[0].axvspan(2, 8, color="#d95319", alpha=0.16)
    axes[0].axhline(1.0, color="k", ls="--", lw=0.7)
    axes[0].set_ylabel("differential gain $G_k$")
    axes[1].set_ylabel("phase (deg)")
    axes[2].set_ylabel("rel. cross-order leakage")
    axes[2].set_xlabel("circular order $k$")
    axes[0].legend(ncol=3, fontsize=7, frameon=False)
    for ax in axes:
        ax.grid(alpha=0.3, lw=0.4)
        ax.set_xlim(2, 160)
    fig.tight_layout()
    fig.savefig(OUT / "fig_transfer_differential.pdf")
    plt.close(fig)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
