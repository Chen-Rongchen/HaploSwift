#!/usr/bin/env python3
"""Sample process-tree RSS and PSS on separate schedules.

The fast pass reads VmRSS and RssAnon from /proc/<pid>/status. The slow pass
reads Pss and Private_Dirty from smaps_rollup. The recorded parent is the
job root, and worker records identify its direct children.
"""
import os, sys, time

def read_status(pid):
    try:
        with open(f"/proc/{pid}/status", "rb") as f:
            d = {}
            for ln in f:
                if ln.startswith((b"VmRSS:", b"VmSize:", b"VmSwap:", b"RssAnon:", b"RssFile:", b"PPid:")):
                    k, v = ln.split(b":", 1)
                    d[k.decode()] = v.split()[0].decode()
            return d
    except Exception:
        return None

def read_smaps(pid):
    try:
        d = {}
        with open(f"/proc/{pid}/smaps_rollup", "rb") as f:
            for ln in f:
                k = ln.split(b":", 1)[0].decode() if b":" in ln else None
                if k in ("Pss", "Private_Clean", "Private_Dirty", "Shared_Clean", "Shared_Dirty", "Anonymous"):
                    d[k] = ln.split(b":", 1)[1].split()[0].decode()
        return d
    except Exception:
        return None

def self_cpu():
    try:
        with open("/proc/self/stat") as f:
            p = f.read().split()
        return int(p[13]) / os.sysconf("SC_CLK_TCK"), int(p[14]) / os.sysconf("SC_CLK_TCK")
    except Exception:
        return (0.0, 0.0)

def descendants(root):
    kids = {}
    for name in os.listdir("/proc"):
        if not name.isdigit():
            continue
        st = read_status(name)
        if not st:
            continue
        pp = st.get("PPid")
        if pp is None:
            continue
        kids.setdefault(int(pp), []).append(int(name))
    out, stack = [], [root]
    while stack:
        cur = stack.pop()
        for c in kids.get(cur, []):
            out.append(c)
            stack.append(c)
    return out

def main():
    job = int(sys.argv[1]); outdir = sys.argv[2]
    fast = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
    slow = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
    os.makedirs(outdir, exist_ok=True)
    ff = open(f"{outdir}/fast_rss.tsv", "w"); ff.write("ts\tpid\tppid\tworker\tvsz_kb\trss_kb\trssanon_kb\n")
    sf = open(f"{outdir}/slow_pss.tsv", "w"); sf.write("ts\tpid\tppid\tworker\tpss_kb\tpriv_clean_kb\tpriv_dirty_kb\tshared_clean_kb\tshared_dirty_kb\tanon_kb\n")
    cf = open(f"{outdir}/sampler_cpu.tsv", "w"); cf.write("ts\tself_utime\tself_stime\trounds\tnpids\tround_sec\n")

    parent = job

    with open(f"{outdir}/parent.txt", "w") as f:
        f.write(f"job={job}\nparent_r={parent}\nfast={fast}\nslow={slow}\n")

    nslow = max(1, int(round(slow / fast)))
    rnd = 0
    cached = []
    while True:
        try:
            os.kill(job, 0)
        except OSError:
            break
        t0 = time.time()
        if rnd % max(1, int(round(1.0 / fast))) == 0:
            cached = descendants(job)
        pids = ([parent] if parent and os.path.isdir(f"/proc/{parent}") else [])
        pids += cached
        if not pids:
            time.sleep(fast); continue

        for pid in pids:
            st = read_status(pid)
            if not st:
                continue
            ppid = st.get("PPid", "NA")
            try:
                ppid_i = int(ppid)
            except (TypeError, ValueError):
                ppid_i = -1
            worker = 1 if (parent and ppid_i == parent) else 0
            ff.write("\t".join([f"{t0:.4f}", str(pid), ppid, str(worker),
                                st.get("VmSize", "0"), st.get("VmRSS", "0"), st.get("RssAnon", "0")]) + "\n")
        ff.flush()

        if rnd % nslow == 0:
            for pid in pids:
                sm = read_smaps(pid)
                if not sm:
                    continue
                st = read_status(pid) or {}
                ppid = st.get("PPid", "NA")
                try:
                    ppid_i = int(ppid)
                except (TypeError, ValueError):
                    ppid_i = -1
                worker = 1 if (parent and ppid_i == parent) else 0
                sf.write("\t".join([f"{t0:.4f}", str(pid), ppid, str(worker),
                                    sm.get("Pss","0"), sm.get("Private_Clean","0"),
                                    sm.get("Private_Dirty","0"), sm.get("Shared_Clean","0"),
                                    sm.get("Shared_Dirty","0"), sm.get("Anonymous","0")]) + "\n")
            sf.flush()

        u, s = self_cpu()
        cf.write(f"{t0:.4f}\t{u:.3f}\t{s:.3f}\t{rnd}\t{len(pids)}\t{time.time()-t0:.4f}\n")
        cf.flush()
        rnd += 1
        dt = fast - (time.time() - t0)
        if dt > 0:
            time.sleep(dt)

    ff.close(); sf.close(); cf.close()

if __name__ == "__main__":
    main()
