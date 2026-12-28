"""Stile delle figure R2: identico a quello della R1 (W30/.../figure_R1/final/script/fs.py, importato senza modifiche); cambia solo la cartella di uscita."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
R2 = HERE.parents[1]                                     # paper_2026/4_revisione_R2
PROJ = R2.parents[1]                                     # radice del progetto
FS_R1 = PROJ / "W30" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ" / "figure_R1" / "final" / "script"
sys.path.insert(0, str(FS_R1))
from fs import *  # noqa: F401,F403,E402
import fs as _fs  # noqa: E402

OUT = R2 / "figure_R2" / "png"
DATA_R2 = R2 / "figure_R2" / "data"
CALC = R2 / "calcoli"
W30REV = PROJ / "W30" / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"


def save(fig, name):
    out = OUT / name
    fig.savefig(out, bbox_inches="tight", pad_inches=0.03)
    print("salvato", out)
