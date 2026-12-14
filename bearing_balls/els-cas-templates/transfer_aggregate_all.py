"""Aggregate the eight-session differential transfer results.

Reads differential_all/<session>/*.json and produces:
  - per-session pass-band amplitude-gain summary (orders 9..160),
  - per-session near-zero-response orders (gain < 0.5),
  - amplitude sweep, phase sweep and misregistration experiment tables,
  - input-normalised leakage pass-band maximum,
  - fig_transfer_all.pdf (gain / phase / absolute leakage, 8 sessions).

Outputs: transfer_all_summary.json/.txt, fig_transfer_all.pdf
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.family": "serif", "font.size": 8,
})

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "differential_all"

SESSIONS = ["A2", "A3", "A4", "A5", "B1", "B2", "B3", "B4"]
COLORS = {"A2": "tab:blue", "A3": "tab:orange", "A4": "tab:green",
          "A5": "tab:red", "B1": "tab:purple", "B2": "tab:brown",
          "B3": "tab:pink", "B4": "tab:gray"}


def main() -> None:
    rows = {}
    for s in SESSIONS:
        for f in (OUTDIR / s).glob("*.json"):
            d = json.load(open(f))
            rows.setdefault(s, []).append(d)
    lines = ["== EIGHT-SESSION DIFFERENTIAL TRANSFER =="]
    summary = {}
    fig, axes = plt.subplots(3, 1, figsize=(6.8, 6.0), sharex=True)
    for s in SESSIONS:
        ds = [d for d in rows[s] if d["amp_nm"] == 100 and d["phase_deg"] == 0
              and d["per_rev_phase_deg"] == 0]
        ds.sort(key=lambda d: d["order"])
        orders = np.array([d["order"] for d in ds])
        gains = np.array([d["gain"] for d in ds])
        phases = np.array([d["phase_deg_out"] for d in ds])
        leaks = np.array([d["leakage_abs"] for d in ds])
        pb = (orders >= 9) & (orders <= 160)
        near_zero = [int(o) for o, g in zip(orders, gains)
                     if 9 <= o <= 160 and g < 0.5]
        summary[s] = {
            "n_configs": len(ds),
            "gain_pass_min": round(float(gains[pb].min()), 3),
            "gain_pass_max": round(float(gains[pb].max()), 3),
            "gain_pass_mean": round(float(gains[pb].mean()), 3),
            "gain2_pass_min": round(float((gains[pb] ** 2).min()), 3),
            "near_zero_orders_9_160": near_zero,
            "leak_abs_pass_max": round(float(leaks[pb].max()), 4),
            "leak_abs_rejected_max": round(float(leaks[(orders >= 2) & (orders <= 8)].max()), 4),
            "phase_slope_deg_per_order": round(
                float(np.polyfit(orders[pb], phases[pb], 1)[0]), 4)}
        lines.append(
            f"  {s}: pass gain {summary[s]['gain_pass_min']}.."
            f"{summary[s]['gain_pass_max']} (energy "
            f"{summary[s]['gain2_pass_min']}); near-zero orders "
            f"{near_zero}; max abs leakage pass {summary[s]['leak_abs_pass_max']};"
            f" phase slope {summary[s]['phase_slope_deg_per_order']} deg/order")
        c = COLORS[s]
        axes[0].plot(orders, gains, lw=0.7, color=c, label=s)
        axes[1].plot(orders, phases, lw=0.7, color=c)
        axes[2].plot(orders, leaks, lw=0.7, color=c)
    axes[0].axhline(1.0, color="0.4", lw=0.5, ls=":")
    axes[0].set_ylabel("$G_k$ (RMS-amplitude gain)")
    axes[1].set_ylabel("phase (deg)")
    axes[2].set_ylabel("$L_k$ (input-normalised)")
    axes[2].set_yscale("log")
    axes[2].set_xlabel("circular order $k$")
    for ax in axes:
        ax.axvspan(2, 8, color="0.85", alpha=0.6)
        ax.set_xlim(0, 165)
        ax.grid(alpha=0.3, lw=0.3)
    axes[0].legend(ncol=4, fontsize=6, frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(HERE / "fig_transfer_all.pdf")
    plt.close(fig)

    # per-session panels (supplementary)
    fig, axes = plt.subplots(4, 2, figsize=(6.8, 8.6), sharex=True)
    for s, ax in zip(SESSIONS, axes.ravel()):
        ds = [d for d in rows[s] if d["amp_nm"] == 100 and d["phase_deg"] == 0
              and d["per_rev_phase_deg"] == 0]
        ds.sort(key=lambda d: d["order"])
        orders = np.array([d["order"] for d in ds])
        gains = np.array([d["gain"] for d in ds])
        ax.plot(orders, gains, lw=0.7, color=COLORS[s])
        ax.axhline(1.0, color="0.4", lw=0.5, ls=":")
        ax.axvspan(2, 8, color="0.85", alpha=0.6)
        ax.set_title(s, fontsize=8)
        ax.set_ylim(0, 1.06)
        ax.set_xlim(0, 165)
        ax.grid(alpha=0.3, lw=0.3)
    axes[-1, 0].set_xlabel("circular order $k$")
    axes[-1, 1].set_xlabel("circular order $k$")
    fig.tight_layout()
    fig.savefig(HERE / "fig_transfer_per_session.pdf")
    plt.close(fig)

    # amplitude / phase / misregistration sweeps
    for s in SESSIONS:
        for k in (10, 20, 30):
            amps = {d["amp_nm"]: d["gain"] for d in rows[s]
                    if d["order"] == k and d["phase_deg"] == 0
                    and d["per_rev_phase_deg"] == 0}
            phs = {d["phase_deg"]: d["gain"] for d in rows[s]
                    if d["order"] == k and d["amp_nm"] == 100
                    and d["per_rev_phase_deg"] == 0}
            mis = [d["gain"] for d in rows[s]
                   if d["order"] == k and d["amp_nm"] == 100
                   and d["per_rev_phase_deg"] == 20]
            summary[s].setdefault("sweep_k", {})[k] = {
                "amp": amps, "phase": phs,
                "misreg_gain": round(mis[0], 3) if mis else None}
    amp_k30 = {s: summary[s]["sweep_k"][30]["amp"] for s in SESSIONS}
    lines.append("  amplitude sweep k=30 (20/100/250 nm gains): "
                 + "; ".join(f"{s} {amp_k30[s]}" for s in SESSIONS))
    lines.append("  phase sweep k=30 (0/45/90 deg gains): "
                 + "; ".join(f"{s} {summary[s]['sweep_k'][30]['phase']}"
                             for s in SESSIONS))
    lines.append("  misregistration 20 deg/rev k=30 gains: "
                 + "; ".join(f"{s} {summary[s]['sweep_k'][30]['misreg_gain']}"
                             for s in SESSIONS))
    (HERE / "transfer_all_summary.json").write_text(
        json.dumps(summary, indent=2))
    (HERE / "transfer_all_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
