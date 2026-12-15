#!/usr/bin/env python3
"""Supervised runs of chrono_v22_runs (v20, v22sens) and chrono_v21_runs (stack set) jobs, two workers, memory guard
(the smaller of two jobs is paused when together they exceed LIMIT). Writes into frozen/chrono_runs_v22 and skips
runs already there. Usage: PYTHONPATH=. NTNSIM_LIB_CACHE=/tmp/libcache python3 scripts/chrono_run_guarded.py"""
import importlib.util, json, os, signal, sys, time
from multiprocessing import Process
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(REPO); sys.path.insert(0, REPO)


def mod(name):
    sp = importlib.util.spec_from_file_location(name, REPO + "/scripts/%s.py" % name)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


M22, M21 = mod("chrono_v22_runs"), mod("chrono_v21_runs")
LIMIT, RES = 5.0e9, os.path.join(REPO, "out", "guarded_tmp")
P22 = "frozen/chrono_runs_v22/runs_v22.jsonl"
P21 = "frozen/chrono_runs_v22/runs_v21x.jsonl"


def rss(pid):
    try:
        for l in open("/proc/%d/status" % pid):
            if l.startswith("VmRSS:"):
                return int(l.split()[1]) * 1024
    except OSError:
        pass
    return 0


def work(i, j):
    r = M22.run_one(j["spec"]) if j["kind"] == 22 else M21.work(j["spec"])
    tmp = "%s/%d.tmp" % (RES, i); json.dump(r, open(tmp, "w")); os.rename(tmp, "%s/%d.json" % (RES, i))


def tags(p):
    d = set()
    for l in open(p):
        try:
            r = json.loads(l)
            if "error" not in r:
                d.add(r["tag"])
        except Exception:  # noqa: BLE001
            pass
    return d


if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True)
    d22, d21 = tags(P22), tags(P21)
    J = [dict(kind=22, spec=s, cost=(s["scale"] if s["cell"] else s["scale"] / 10)) for s in M22.v20_jobs() + M22.v22sens_jobs()
         if s["tag"] not in d22]
    J += [dict(kind=21, spec=s, cost=s["scale"] * 0.05 * (5 if s["scenario"] == "disaster_urban" else 1) * 20)
          for s in M21.jobs(["scen", "sens", "dls", "retx", "swp", "pol", "phase", "tn"]) if s["tag"] not in d21]
    J.sort(key=lambda j: -j["cost"])
    print("jobs", len(J), sum(j["kind"] == 21 for j in J), flush=True)
    fh = {22: open(P22, "a"), 21: open(P21, "a")}
    t0, nxt, ndone, run = time.time(), 0, 0, {}
    while nxt < len(J) or run:
        for i in list(run):
            f, p = "%s/%d.json" % (RES, i), run[i][0]
            if not p.is_alive():
                p.join()
                if os.path.exists(f):
                    fh[J[i]["kind"]].write(json.dumps(json.load(open(f))) + "\n"); fh[J[i]["kind"]].flush(); os.remove(f)
                    ndone += 1
                    if ndone % 20 == 0:
                        print(ndone, len(J), round(time.time() - t0), "s", flush=True)
                else:
                    print("FAILED", i, p.exitcode, J[i]["spec"]["tag"][:160], flush=True)
                del run[i]
        paused = [i for i in run if run[i][1]]
        if paused and len(run) == 1:
            os.kill(run[paused[0]][0].pid, signal.SIGCONT); run[paused[0]][1] = False; paused = []
        if len(run) == 2 and not paused:
            m = {i: rss(run[i][0].pid) for i in run}
            if sum(m.values()) > LIMIT:
                s_ = min(m, key=m.get); os.kill(run[s_][0].pid, signal.SIGSTOP); run[s_][1] = True
                print("pause", s_, {k: round(v / 1e9, 2) for k, v in m.items()}, flush=True)
        if len(run) < 2 and not paused and nxt < len(J):
            p = Process(target=work, args=(nxt, J[nxt])); p.start(); run[nxt] = [p, False]; nxt += 1
            continue
        time.sleep(0.5)
    print("done", round(time.time() - t0), "s", flush=True)
    print("ALLDONE", flush=True)
