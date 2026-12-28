"""(1) WP22: il replay ha aggiunto ai file top12 le condizioni scelte dalla vecchia mappa; tiene solo i job generati dai comandi attuali. (2) WP16: confronta le liste di punti scritte a mano con la nuova mappa."""
import json
import sys
from pathlib import Path



W = Path(__file__).resolve().parents[1]
REV = W / "paper_2026" / "2_revisione_R1" / "revisione_CEJ"
sys.path.insert(0, str(REV / "wp22_evaporazione" / "script"))
import run_floor as RF  # noqa: E402
from wp22_lib import key_of  # noqa: E402

for name, jobs in (("floor_top12", RF.jobs_top12()), ("floor_top12b", RF.jobs_top12b())):
    p = REV / "wp22_evaporazione" / "data" / f"{name}.jsonl"
    keys = {key_of(j) for j in jobs}
    rows = [l for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]
    keep = [l for l in rows if json.loads(l)["key"] in keys]
    bak = W / "_old" / "replay_extra" / f"{name}_con_extra.jsonl"
    bak.parent.mkdir(parents=True, exist_ok=True)
    if not bak.exists():
        bak.write_text("\n".join(rows) + "\n", encoding="utf-8")
    p.write_text("\n".join(keep) + "\n", encoding="utf-8")
    print(name, len(rows), "->", len(keep), "| job attesi", len(keys))
if False:
    m = pd.read_csv(REV / "wp12_mappa_vdw" / "data" / "map_vdw_vs_ideal.csv")
    print([c for c in m.columns])
