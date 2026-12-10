"""Transfer-function figure for the journal manuscript (Fig. 1)."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9,
                     "legend.fontsize": 8})

d = json.load(open("transfer_function.json"))
ks = [o["order"] for o in d["orders"]]
g = [o["gain_RONq"] for o in d["orders"]]

fig, ax = plt.subplots(figsize=(6.8, 3.0))
ax.axvspan(0.5, 8.5, color="#d95319", alpha=0.16)
ax.annotate("harmonic filter\n(orders 1-8 removed)",
            xy=(4.5, 1.18), ha="center", va="top",
            fontsize=8, color="#8a2d0e",
            arrowprops=dict(arrowstyle="-", color="#8a2d0e", lw=0.8),
            xytext=(4.5, 1.18), textcoords="data")
(line,) = ax.plot(ks, g, "o-", color="#0072B2", ms=4.5, lw=1.4)
ax.axhline(1.0, color="0.45", ls="--", lw=1.0)

handles = [
    line,
    Line2D([0], [0], color="0.45", ls="--", lw=1.0),
    Patch(facecolor="#d95319", alpha=0.16, edgecolor="none"),
]
labels = [
    r"measured gain $\Gamma_k$",
    "ideal all-pass ($\Gamma=1$)",
    "filtered band",
]
ax.legend(handles, labels, loc="center right", frameon=True,
          fancybox=False, edgecolor="0.7")

ax.set_xlabel("injected circular order $k$")
ax.set_ylabel(r"gain $\Gamma_k = 2\,\Delta(\mathrm{RONq}^2)/A^2$")
ax.set_ylim(-0.05, 1.32)
ax.set_xlim(0.5, 41.5)
ax.set_xticks(np.arange(2, 42, 2))
ax.grid(alpha=0.3, lw=0.5)
fig.tight_layout()
fig.savefig("fig_transfer_function.pdf")
print("wrote fig_transfer_function.pdf")
