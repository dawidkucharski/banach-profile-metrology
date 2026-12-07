"""Canonical session labels and ordering for the IMEKO 2027 paper.

The raw `session` strings in balls_summary.csv are ambiguous across balls
(both balls reuse "s3"/"s4", and ball 1's second session is "repeat").
This module is the single authoritative mapping from (ball, session) pairs
to the paper labels A2..A5 (ball 1) and B1..B4 (ball 2). The figure
generator, table generator and consistency checker all use it.
"""

import pandas as pd

# (ball, raw session string) -> paper label
PAPER_LABEL = {
    (1, "repeat"): "A2",
    (1, "s3"): "A3",
    (1, "s4"): "A4",
    (1, "s5"): "A5",
    (2, "s1"): "B1",
    (2, "s2"): "B2",
    (2, "s3"): "B3",
    (2, "s4"): "B4",
}

# Paper label -> x-axis position (both balls aligned on A2/B1, A3/B2, ...)
POSITION = {
    "A2": 0, "B1": 0,
    "A3": 1, "B2": 1,
    "A4": 2, "B3": 2,
    "A5": 3, "B4": 3,
}

X_TICK_LABELS = ["A2/B1", "A3/B2", "A4/B3", "A5/B4"]


def label_sessions(df: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of df with `label` and `pos` columns, sorted by ball and
    position. Raises KeyError if any (ball, session) pair is unknown, so an
    unrecognised session can never be silently mislabelled."""
    out = df.copy()
    out["label"] = [
        PAPER_LABEL[(int(b), s)] for b, s in zip(out["ball"], out["session"])
    ]
    out["pos"] = [POSITION[l] for l in out["label"]]
    return out.sort_values(["ball", "pos"]).reset_index(drop=True)
