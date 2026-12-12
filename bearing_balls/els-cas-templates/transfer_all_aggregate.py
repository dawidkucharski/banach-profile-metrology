"""Aggregate campaign-wide transfer operator results (all 8 sessions).

Reads partials_all/<session>/kNNN.json (retrieved from Fujitsu), computes
per-session pass-band gain summaries and the cross-session spread, writes
transfer_all_sessions.json/.txt and a per-session gain figure.

Usage: .venv/bin/python transfer_all_aggregate.py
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
    root = OUT / "partials_all"
    if not root.exists():
        print("no partials_all yet")
        return
    summary, lines = {}, ["== CAMPAIGN-WIDE TRANSFER OPERATOR =="]
    all_gains = {k: [] for k in range(2, 161)}
    for session_dir in sorted(root.iterdir()):
        if not session_dir.is_dir():
            continue
        label = session_dir.name
        rows = [json.loads(f.read_text()) for f in
                sorted(session_dir.glob("k*.json"))]
        by_order = {r["order"]: r["gain_RONq"] for r in rows}
        ks = sorted(by_order)
        g_pass = [by_order[k] for k in ks if 9 <= k <= 160]
        g_hi = [by_order[k] for k in ks if 41 <= k <= 160]
        base = [r["base_RONq"] for r in rows if "base_RONq" in r][0]
        exp = [r["expected_RONq"] for r in rows if "expected_RONq" in r][0]
        summary[label] = {"n_orders": len(ks),
                          "pass_min": round(min(g_pass), 3),
                          "pass_max": round(max(g_pass), 3),
                          "hi_min": round(min(g_hi), 3) if g_hi else None,
                          "hi_max": round(max(g_hi), 3) if g_hi else None,
                          "base_RONq": round(base, 4),
                          "expected_RONq": round(exp, 4)}
        for k, g in by_order.items():
            all_gains[k].append(g)
        lines.append(f"  {label}: n={len(ks)} pass 9-160 "
                     f"{min(g_pass):.2f}..{max(g_pass):.2f} "
                     f"41-160 {min(g_hi):.2f}..{max(g_hi):.2f} "
                     f"| base {base:.2f} vs expected {exp:.2f}")

    (OUT / "transfer_all_sessions.json").write_text(json.dumps(summary, indent=2))
    (OUT / "transfer_all_sessions.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    fig, ax = plt.subplots(figsize=(6.8, 3.0))
    ax.axvspan(2, 8, color="#d95319", alpha=0.16)
    ax.axhline(1.0, color="#666666", ls="--", lw=0.9,
               label="ideal all-pass ($\\Gamma=1$)")
    curves = {}
    for label in summary:
        rows = [json.loads(f.read_text()) for f in
                sorted((root / label).glob("k*.json"))]
        ks = sorted(r["order"] for r in rows)
        gs = [next(r["gain_RONq"] for r in rows if r["order"] == k) for k in ks]
        curves[label] = (ks, gs)
        ax.plot(ks, gs, lw=0.7, alpha=0.75, label=label)
    ax.set_xlabel("circular order $k$")
    ax.set_ylabel("gain $\\Gamma_k$")
    ax.set_xlim(2, 160)
    ax.set_ylim(0, 1.4)
    ax.grid(alpha=0.3, lw=0.4)
    ax.legend(ncol=4, fontsize=7, loc="lower center",
              bbox_to_anchor=(0.5, -0.01), frameon=False)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(OUT / "fig_transfer_all_sessions.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
