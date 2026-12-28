"""WP17: catena dei blocchi (attende la fine del blocco 1; 2 processi alla volta; ripartenza automatica: ogni script salta i run gia' fatti). Uso: python chain.py <pid_blocco1>"""
import os
import subprocess
import sys
import time

PY = sys.executable
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "..", "log")


def alive(pid):
    out = subprocess.run(["tasklist", "/FI", f"PID eq {pid}"], capture_output=True, text=True).stdout
    return str(pid) in out


def run(name, *args):
    t = time.time()
    with open(os.path.join(LOG, f"{name}.log"), "a", encoding="utf-8") as fh:
        subprocess.run([PY, "-u", os.path.join(HERE, f"{args[0]}.py"), *args[1:]], stdout=fh, stderr=subprocess.STDOUT, cwd=HERE)
    print(f"{name} finito in {(time.time() - t) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        while alive(int(sys.argv[1])):
            time.sleep(20)
    steps = sys.argv[2:] or ["h2sel", "b2", "b5", "b3v", "b4", "b3i", "h2extra"]
    for s in steps:
        if s == "b6":
            run("b6_rb_y", "run_b6_rb_y")
        elif s == "b5i":
            run("b5_s10_ideal", "run_b5_s10", "ideal")
        elif s == "h2extra":
            run("b1_h2extra", "run_h2_full", "vdw", "extra")
        elif s == "h2sel":
            run("b1_h2sel", "run_h2_sel")
        elif s == "b2":
            run("b2_fig9", "run_b2_fig9")
        elif s == "b5":
            run("b5_s10", "run_b5_s10", "vdw")
        elif s == "b3v":
            run("b3_rb_vdw", "run_b3_rebound", "vdw")
        elif s == "b4":
            run("b4_y", "run_b4_y")
        elif s == "b3i":
            run("b3_rb_ideal", "run_b3_rebound", "ideal", "300")

