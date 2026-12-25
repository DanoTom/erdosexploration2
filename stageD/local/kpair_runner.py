#!/usr/bin/env python3
"""Reparte la búsqueda exacta de kpair (Cómputo K6) en trabajos independientes, con progreso que se puede retomar.

Las raíces son las tajadas de a_1 (restricción r=0:s:N de kpair). Cada trabajo corre con budget=T: si no termina en T segundos,
kpair se detiene e imprime las cajas que le quedan en la pila (17 cifras, exactas para doubles). Esas cajas pasan a ser trabajos
nuevos (box=...). Lo recorrido y lo que queda parten la caja exactamente, así que no se pierde ni se repite trabajo.
El registro es de solo agregado: cortar con Ctrl+C y volver a correr el mismo comando retoma donde quedó.

Comandos:
  selftest  compara conteos de cajas con valores de referencia (tienen que coincidir exactamente) y mide la velocidad
  run       corre los trabajos en paralelo
  status    resume el registro
  verify    comprueba que el registro cubre todas las tajadas, con 0 cajas sin resolver en cada trabajo
Solo usa la biblioteca estándar de Python 3.
"""
import argparse, collections, concurrent.futures as cf, hashlib, os, re, subprocess, sys, threading, time

DEFAULT_KPAIR = "kpair.exe" if os.name == "nt" else "./kpair"
SEP = " ;; "
LINE = re.compile(r"^K (\d+) id 0/1 slices 1 EPS (\S+) M (\d+): nodes (\d+), closed infeasible (\d+), closed by bound (\d+), unresolved (\d+)")
RANGE = None   # (first, end) of the root slices, from --range

def base_args(k):
    # exact claim: EPS = -1e-10, M = 64, one slice, WMIN = 1e-8, Q = k, radius 0.004, tightening, canonical boxes, gap filling
    a = [str(k), "-1e-10", "64", "1", "0", "1", "1e-8", str(k), "0.004", "1", "1"]
    if k >= 2:
        a.append("fill=1")   # rule (iv): sound given Computation K6 for k - 1 arcs
    return a

def roots(slices):
    lo, hi = RANGE if RANGE else (0, slices)
    return ["r=0:%d:%d" % (s, slices) for s in range(lo, hi)]

def parse_log(path):
    """done: key -> (secs, summary); part: key -> (secs, summary, children); also failures and header lines."""
    done, part, fails, headers = {}, {}, [], []
    if not os.path.exists(path):
        return done, part, fails, headers
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                headers.append(line)
            elif line.startswith("DONE "):
                _, key, secs, out = line.split(" ", 3)
                done[key] = (float(secs), out)
            elif line.startswith("PART ") and line.endswith(SEP + "END"):   # a line cut by a crash has no END: ignored, job reruns
                fields = line[:-len(SEP + "END")].split(SEP)
                _, key, secs, out = fields[0].split(" ", 3)
                part[key] = (float(secs), out, fields[1:])
            elif line.startswith("FAIL "):
                fails.append(line)
    return done, part, fails, headers

def walk(starts, done, part):
    """Pending jobs reachable from the given keys."""
    todo, stack = [], list(reversed(starts))
    while stack:
        key = stack.pop()
        if key in done:
            continue
        if key in part:
            stack.extend(reversed(part[key][2]))
        else:
            todo.append(key)
    return todo

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

class Runner:
    def __init__(self, kpair):
        self.kpair, self.procs, self.lock = kpair, set(), threading.Lock()

    def run(self, args, timeout):
        t0 = time.time()
        p = subprocess.Popen([self.kpair] + args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        with self.lock:
            self.procs.add(p)
        try:
            out, _ = p.communicate(timeout=timeout)
            status = "ok" if p.returncode == 0 else "fail"
        except subprocess.TimeoutExpired:
            p.kill(); out, _ = p.communicate(); status = "timeout"
        finally:
            with self.lock:
                self.procs.discard(p)
        return status, (out or "").strip(), time.time() - t0

    def killall(self):
        with self.lock:
            for p in list(self.procs):
                try:
                    p.kill()
                except OSError:
                    pass

def nodes_of(out):
    m = LINE.match(out)
    return int(m.group(4)) if m else 0

def cmd_selftest(a):
    tests = [  # (arguments, expected nodes); counts from the reference runs of the eighth and ninth parts
        (["2", "-1e-10", "64", "48", "0", "1", "1e-8", "2", "0.004", "1", "1"], 46394),
        (["2", "-1e-10", "64", "48", "0", "1", "1e-8", "2", "0.004", "1", "1", "fill=1"], 32196),
        (["3", "-1e-10", "64", "48", "1", "4", "1e-8", "3", "0.004", "1", "1"], 2188362),
        (base_args(4) + ["r=0:520:1920"], 1922481),
        (base_args(5) + ["r=0:800:1920"], 27457469),
    ]
    r, ok = Runner(a.kpair), True
    for args, want in tests:
        status, out, secs = r.run(args, 3600)
        m = re.search(r"nodes (\d+),.*unresolved (\d+)", out)
        got = int(m.group(1)) if m else None
        good = bool(status == "ok" and got == want and m and m.group(2) == "0")
        ok &= good
        print("%-4s kpair %s: nodes %s (expected %d), %.1f s%s" % ("OK" if good else "FAIL", " ".join(args), got, want, secs,
              ", %.2e boxes per second" % (got / secs) if got and secs > 1 else ""))
    # continuation: stop after 0.5 s, then run the boxes left; the total must be the same as in one run
    status, out, secs = r.run(base_args(4) + ["r=0:520:1920", "budget=0.5"], 3600)
    lines = out.splitlines(); total = nodes_of(lines[0]) if lines else 0
    boxes = [l[4:] for l in lines[1:] if l.startswith("BOX ")]
    for b in boxes:
        st, o, _ = r.run(base_args(4) + ["box=" + b], 3600)
        total += nodes_of(o) if st == "ok" and ", unresolved 0," in o else -10 ** 12
    good = bool(boxes) and total == 1922481
    ok &= good
    print("%-4s continuation: stopped with %d boxes left, explored + continued = %d (expected 1922481)" % ("OK" if good else "FAIL", len(boxes), total))
    print("selftest:", "everything matches" if ok else "SOMETHING DOES NOT MATCH: do not run, send me this output")
    return 0 if ok else 1

def cmd_run(a):
    done, part, fails, _ = parse_log(a.log)
    todo = walk(roots(a.slices), done, part)
    with open(a.log, "a", encoding="utf-8") as log:
        def write(line):
            log.write(line + "\n"); log.flush(); os.fsync(log.fileno())
        write("# start %s k %d slices %d budget %d jobs %d kpair sha256 %s args %s" % (
            time.strftime("%Y-%m-%d %H:%M:%S"), a.k, a.slices, a.budget, a.jobs, sha256(a.kpair), " ".join(base_args(a.k))))
        print("%d jobs pending (%d done, %d continued); %d at a time; Ctrl+C stops, the same command resumes" % (
            len(todo), len(done), len(part), a.jobs))
        runner, queue = Runner(a.kpair), collections.deque(todo)
        running, t0, ndone, nodes, shown = {}, time.time(), 0, 0, -1e9
        try:
            with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
                while queue or running:
                    while queue and len(running) < a.jobs:
                        key = queue.popleft()
                        args = base_args(a.k) + [key, "budget=%d" % a.budget]
                        running[ex.submit(runner.run, args, 2 * a.budget + 300)] = key
                    fin, _ = cf.wait(list(running), return_when=cf.FIRST_COMPLETED)
                    for fu in fin:
                        key = running.pop(fu)
                        status, out, secs = fu.result()
                        lines = out.splitlines()
                        m = LINE.match(lines[0]) if lines else None
                        if status == "ok" and m:
                            boxes = ["box=" + l[4:] for l in lines[1:] if l.startswith("BOX ")]
                            if boxes:
                                write("PART %s %.1f %s%s%s%sEND" % (key, secs, lines[0], SEP, SEP.join(boxes), SEP))
                                queue.extendleft(reversed(boxes))
                            else:
                                write("DONE %s %.1f %s" % (key, secs, lines[0]))
                                ndone += 1
                            nodes += int(m.group(4))
                            if int(m.group(7)) != 0:
                                print("\n!! job %s left %s boxes unresolved: send me the log" % (key, m.group(7)))
                        else:
                            write("FAIL %s %s %s" % (key, status, out.replace("\n", " | ")[:2000]))
                            print("\n!! job %s failed (%s): %s" % (key, status, out[:500]))
                    el = time.time() - t0
                    if el - shown >= 30 or not (queue or running):
                        shown = el
                        sys.stdout.write("\r%d done, %d running, %d queued, %.3e boxes this session, %.2e boxes/s, %.2f h   " % (
                            ndone, len(running), len(queue), nodes, nodes / max(el, 1e-9), el / 3600))
                        sys.stdout.flush()
        except KeyboardInterrupt:
            runner.killall()
            print("\nstopped; run the same command to resume")
            return 1
    print("\nall jobs finished; now run: verify")
    return 0

def summary(a):
    done, part, fails, headers = parse_log(a.log)
    rs = roots(a.slices)
    todo = walk(rs, done, part)
    outs = [o for _, o in done.values()] + [p[1] for p in part.values()]
    nodes = sum(nodes_of(o) for o in outs)
    unres = sum(int(LINE.match(o).group(7)) for o in outs if LINE.match(o))
    cpu = sum(v[0] for v in done.values()) + sum(v[0] for v in part.values())
    full = sum(1 for r in rs if not walk([r], done, part))
    return done, part, fails, headers, rs, todo, outs, nodes, unres, cpu, full

def cmd_status(a):
    done, part, fails, headers, rs, todo, outs, nodes, unres, cpu, full = summary(a)
    print("%d jobs done, %d continued, %d pending, %d failures; %.4e boxes, %d unresolved; %.1f CPU hours; %d of %d slices of a_1 finished" % (
        len(done), len(part), len(todo), len(fails), nodes, unres, cpu / 3600, full, len(rs)))
    for h in headers[-3:]:
        print(h[:170])
    return 0

def cmd_verify(a):
    done, part, fails, headers, rs, todo, outs, nodes, unres, cpu, full = summary(a)
    sigs, bad = set(), 0
    for o in outs:
        m = LINE.match(o)
        if not m or int(m.group(7)) != 0 or int(m.group(1)) != a.k:
            bad += 1; continue
        o = re.sub(r", stopped by budget with \d+ boxes left|, r=[\d:]+", "", o)
        sigs.add(re.sub(r"(nodes|infeasible|bound|\)|gap) \d+", r"\1 N", o))
    print("%d jobs done, %d continued, %d pending, %d failures, %d lines with unresolved boxes or not understood; %.4e boxes, %.1f CPU hours" % (
        len(done), len(part), len(todo), len(fails), bad, nodes, cpu / 3600))
    print("parameter lines seen:", len(sigs))
    for s in sorted(sigs):
        print("  ", s[:220])
    print("kpair binaries:", sorted(set(re.sub(r".*sha256 (\S+).*", r"\1", h) for h in headers if "sha256" in h)))
    ok = not todo and not bad and len(sigs) == 1 and full == len(rs)
    what = "slices %d..%d of %d" % (RANGE[0], RANGE[1] - 1, a.slices) if RANGE else "all %d slices" % a.slices
    print("COMPLETE: every box of the k = %d search is closed (%s)" % (a.k, what) if ok else "NOT COMPLETE")
    return 0 if ok else 1

def main():
    global RANGE
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=["selftest", "run", "status", "verify"])
    p.add_argument("--kpair", default=DEFAULT_KPAIR, help="compiled kpair (default %(default)s)")
    p.add_argument("--k", type=int, default=5, help="number of arcs (default 5)")
    p.add_argument("--slices", type=int, default=1920, help="root slices of a_1 (default 1920)")
    p.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 1), help="jobs at a time (default: threads - 1)")
    p.add_argument("--budget", type=int, default=1800, help="seconds before a job hands its remaining boxes back (default 1800)")
    p.add_argument("--log", default="k5.log", help="append-only log (default k5.log)")
    p.add_argument("--range", type=int, nargs=2, metavar=("FIRST", "END"), help="only root slices FIRST .. END-1 (to test, or to share among machines)")
    a = p.parse_args()
    RANGE = tuple(a.range) if a.range else None
    sys.exit({"selftest": cmd_selftest, "run": cmd_run, "status": cmd_status, "verify": cmd_verify}[a.command](a))

if __name__ == "__main__":
    main()
