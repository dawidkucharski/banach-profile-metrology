"""Aggregate the remote transfer-operator extension with the local results.

Merges orders 2..40 (transfer_function.json) with the Fujitsu partials
(orders 41..160 and linearity configurations) into
transfer_function_extended.json and regenerates fig_transfer_function.pdf.

Usage: .venv/bin/python transfer_extension_aggregate.py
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
    local = json.loads((OUT / "transfer_function.json").read_text())
    base = local["base"]
    orders: dict[int, dict] = {row["order"]: row for row in local["orders"]}

    partials = sorted(OUT.glob("partials/*.json"))
    lin = []
    for f in partials:
        d = json.loads(f.read_text())
        orders.setdefault(d["order"], {})
        orders[d["order"]].update({
            f"gain_a{d['amp_nm']:.0f}_p{d['phase_deg']:.0f}": d["gain_RONq"],
            "wall_s": d.get("wall_s")})
        if d["amp_nm"] in (20.0, 250.0) or d["phase_deg"] == 90.0:
            lin.append(d)
    print(f"merged {len(partials)} remote configurations; "
          f"{len(orders)} orders total")

    def gain_of(row: dict):
        return row.get("gain_a100_p0", row.get("gain_RONq"))

    for row in orders.values():
        row["gain_RONq"] = gain_of(row)

    (OUT / "transfer_function_extended.json").write_text(json.dumps(
        {"base": base, "amplitude_nm": 100.0,
         "orders": [{"order": k, **v} for k, v in sorted(orders.items())],
         "linearity_phase": lin},
        indent=2))

    ks = sorted(orders)
    gains = [orders[k].get("gain_RONq") for k in ks]
    fig, ax = plt.subplots(figsize=(6.8, 3.0))
    ax.axvspan(2, 8, color="#d95319", alpha=0.16)
    ax.axhline(1.0, color="#666666", ls="--", lw=0.9,
               label="ideal all-pass ($\\Gamma=1$)")
    ax.plot(ks, gains, "o-", ms=3, lw=0.8, color="#0072B2",
            label="measured gain $\\Gamma_k$")
    ax.text(5.2, 1.33,
            "harmonic filter\n(orders 1\u20138 removed)", fontsize=8,
            va="top", ha="left", color="#a33")
    ax.set_xlabel("circular order $k$")
    ax.set_ylabel("gain $\\Gamma_k$")
    ax.set_xlim(2, 160)
    ax.set_ylim(0, 1.4)
    ax.grid(alpha=0.3, lw=0.4)
    ax.legend(loc="upper right", frameon=True, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_transfer_function.pdf")
    plt.close(fig)

    g94160 = [g for k, g in zip(ks, gains)
              if g is not None and 9 <= k <= 160]
    if g94160:
        print(f"orders 9..160: gain {min(g94160):.2f}..{max(g94160):.2f} "
              f"(n={len(g94160)})")
    g41160 = [g for k, g in zip(ks, gains) if g is not None and 41 <= k <= 160]
    if g41160:
        print(f"orders 41..160: gain {min(g41160):.2f}..{max(g41160):.2f}")
    if lin:
        print("linearity/phase checks:")
        for d in sorted(lin, key=lambda x: (x["order"], x["amp_nm"], x["phase_deg"])):
            print(f"  k={d['order']:3d} amp={d['amp_nm']:5.0f} "
                  f"phase={d['phase_deg']:3.0f}: gain={d['gain_RONq']:+.3f}")


if __name__ == "__main__":
    main()
