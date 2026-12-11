"""Deneyler için ortak yardımcılar: çıktı yolları, stil, Markdown tablo."""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.figure import Figure

from epsilon_flow.viz import STYLE

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
FIGURES = REPORTS / "figures"
DATA = REPORTS / "data"
for _d in (FIGURES, DATA):
    _d.mkdir(parents=True, exist_ok=True)

# Doğrulanmış referans paletin kategorik sırası (sabit; döngüye sokulmaz).
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK_2, GRID = "#191919", "#666666", "#ececec"


def style() -> Any:
    return plt.rc_context(STYLE)


def tidy(ax: Any) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def save(fig: Figure, name: str) -> str:
    """PNG (rapor/README) + PDF (LaTeX makale, vektörel)."""
    path = FIGURES / name
    fig.savefig(path)
    fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)
    return f"figures/{name}"


def dump(name: str, payload: Any) -> str:
    path = DATA / name
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=float))
    return f"data/{name}"


def md_table(headers: Sequence[str], rows: Sequence[Sequence[Any]]) -> str:
    def fmt(v: Any) -> str:
        if isinstance(v, float):
            return f"{v:.4g}"
        return str(v)

    out = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    out += ["| " + " | ".join(fmt(v) for v in r) + " |" for r in rows]
    return "\n".join(out)
