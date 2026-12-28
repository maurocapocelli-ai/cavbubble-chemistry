"""Esegue a parte i passi rimanenti di una campagna (stesso ambiente dello scheduler). Uso: python extra.py <campagna> <indice di partenza>. Stato in _logs/extra_<campagna>.json"""
import json
import subprocess
import sys
import time

import run_all as R

name, first = sys.argv[1], int(sys.argv[2])
steps = R.TASKS[name][2]
state = {}
for i in range(first, len(steps)):
    s = steps[i]
    k = f"{i:02d} {s['script'] if s['script'] != '-m' else s['args'][0]} {' '.join(s['args'])[:60] if s['script'] != '-m' else ''}".strip()
    py = R.resolve(s)
    cmd = [py, s["script"], *s["args"]] if py == R.BASH else [py, "-u", str(s["cwd"] / s["script"]), *s["args"]]
    env = R.environment()
    env.update(s["env"])
    t0 = time.time()
    with open(R.LOGS / f"{name}__{i:02d}.log", "w", encoding="utf-8", errors="replace") as fh:
        if s["out"]:
            with open(s["cwd"] / s["out"], "w", encoding="utf-8", newline="") as out:
                rc = subprocess.run(cmd, cwd=s["cwd"], env=env, stdout=out, stderr=fh).returncode
        else:
            rc = subprocess.run(cmd, cwd=s["cwd"], env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
    state[k] = dict(rc=rc, minutes=round((time.time() - t0) / 60, 2))
    (R.LOGS / f"extra_{name}.json").write_text(json.dumps(state, indent=1), encoding="utf-8")
    print(k, "rc", rc, state[k]["minutes"], "min", flush=True)
    if rc != 0:
        sys.exit(1)
print("FINE", name)
