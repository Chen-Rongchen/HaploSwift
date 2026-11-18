#!/usr/bin/env python3
"""Process-tree PSS sampler with verified process identity.

Identity is (pid, starttime) from /proc/<pid>/stat, never pid alone, because the
kernel recycles pids. A peak is aggregated only across processes that were alive
in the same sampling instant.

Usage:
    hs_pss_sampler.py --match STR --out FILE [--interval 5] [--stop-file PATH]

Every process whose /proc/<pid>/cmdline contains STR and that is a descendant of
the matched root is sampled, together with its cmdline, ppid and starttime.
"""

import argparse
import os
import time
from pathlib import Path

STARTTIME_FIELD_INDEX = 19  # field 22 counting from 1, after the comm field


def read_stat(pid):
    """/proc/<pid>/stat as dict with ppid and starttime, or None."""
    try:
        raw = Path(f"/proc/{pid}/stat").read_text()
    except OSError:
        return None
    # comm may contain spaces and parentheses: split after the last ')'
    tail = raw[raw.rfind(")") + 2:].split()
    try:
        return {
            "state": tail[0],
            "ppid": int(tail[1]),
            "starttime": int(tail[STARTTIME_FIELD_INDEX]),
        }
    except (IndexError, ValueError):
        return None


def read_cmdline(pid):
    try:
        return Path(f"/proc/{pid}/cmdline").read_bytes().replace(b"\0", b" ").decode(
            "utf-8", "replace"
        ).strip()
    except OSError:
        return ""


def read_rollup(pid):
    """(pss_kb, private_dirty_kb, shared_dirty_kb) or None."""
    try:
        text = Path(f"/proc/{pid}/smaps_rollup").read_text()
    except OSError:
        return None
    out = {}
    for line in text.splitlines():
        key, _, rest = line.partition(":")
        if key in ("Pss", "Private_Dirty", "Shared_Dirty"):
            try:
                out[key] = int(rest.split()[0])
            except (IndexError, ValueError):
                out[key] = 0
    if "Pss" not in out:
        return None
    return out.get("Pss", 0), out.get("Private_Dirty", 0), out.get("Shared_Dirty", 0)


def snapshot(match=None, root_pid=None, root_starttime=None):
    """One sampling instant.

    Returns dict keyed by (pid, starttime) so a recycled pid yields two distinct
    entries that can never be summed together.

    Roots come either from a cmdline substring (``match``) or from an exact
    process instance (``root_pid`` + ``root_starttime``). The latter is required
    on a shared server: a name match would also bind to unrelated R processes.
    """
    procs = {}
    for name in os.listdir("/proc"):
        if not name.isdigit():
            continue
        pid = int(name)
        stat = read_stat(pid)
        if stat is None:
            continue
        live = dict(pid=pid, ppid=stat["ppid"], starttime=stat["starttime"],
                    cmdline=read_cmdline(pid))
        procs[(pid, stat["starttime"])] = live

    # resolve descendants of every root
    children = {}
    for key, info in procs.items():
        children.setdefault(info["ppid"], []).append(key)

    if root_pid is not None:
        key = (root_pid, root_starttime)
        roots = [key] if key in procs else []
    else:
        roots = [k for k, info in procs.items() if match in info["cmdline"]]
    tree = set()
    stack = list(roots)
    while stack:
        key = stack.pop()
        if key in tree:
            continue
        tree.add(key)
        stack.extend(children.get(key[0], []))

    rows = []
    for key in tree:
        mem = read_rollup(key[0])
        if mem is None:
            continue  # exited between stat and rollup
        info = procs[key]
        rows.append(dict(
            pid=info["pid"], starttime=info["starttime"], ppid=info["ppid"],
            pss=mem[0], private_dirty=mem[1], shared_dirty=mem[2],
            is_root=key in roots, cmdline=info["cmdline"][:120],
        ))
    return rows


def aggregate(rows):
    """Same-instant totals. Each process identity counted exactly once."""
    seen = {}
    for r in rows:
        seen[(r["pid"], r["starttime"])] = r  # dedupe defensively
    vals = list(seen.values())
    return dict(
        n_procs=len(vals),
        tree_pss_kb=sum(r["pss"] for r in vals),
        tree_private_dirty_kb=sum(r["private_dirty"] for r in vals),
        tree_shared_dirty_kb=sum(r["shared_dirty"] for r in vals),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--match", default=None, help="substring of the root cmdline")
    ap.add_argument("--root-pid", type=int, default=None,
                    help="exact root pid; requires the process to be alive at start")
    ap.add_argument("--out", required=True)
    ap.add_argument("--interval", type=float, default=5.0)
    ap.add_argument("--stop-file", default=None)
    ap.add_argument("--stop-pid", type=int, default=None,
                    help="stop once this pid no longer exists")
    args = ap.parse_args()

    if args.match is None and args.root_pid is None:
        ap.error("one of --match or --root-pid is required")

    # pin the root identity once, so pid recycling later cannot rebind the tree
    root_starttime = None
    if args.root_pid is not None:
        for _ in range(120):
            stat = read_stat(args.root_pid)
            if stat is not None:
                root_starttime = stat["starttime"]
                break
            time.sleep(0.5)
        if root_starttime is None:
            raise SystemExit(f"root pid {args.root_pid} never appeared")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    header = ("ts\tn_procs\ttree_pss_kb\ttree_private_dirty_kb\ttree_shared_dirty_kb"
              "\tidentity\tsummary\n")
    if not out.exists():
        out.write_text(header)

    start = time.time()
    while True:
        rows = snapshot(match=args.match, root_pid=args.root_pid,
                        root_starttime=root_starttime)
        agg = aggregate(rows)
        if agg["n_procs"]:
            ident = ";".join(f"{r['pid']}:{r['starttime']}" for r in sorted(
                rows, key=lambda x: -x["pss"])[:6])
            summary = "|".join(f"{r['pid']}:{r['pss']}" for r in sorted(
                rows, key=lambda x: -x["pss"])[:3])
            with out.open("a") as fh:
                fh.write(f"{time.time() - start:.1f}\t{agg['n_procs']}\t"
                         f"{agg['tree_pss_kb']}\t{agg['tree_private_dirty_kb']}\t"
                         f"{agg['tree_shared_dirty_kb']}\t{ident}\t{summary}\n")
        if args.stop_file and Path(args.stop_file).exists():
            break
        if args.stop_pid is not None and read_stat(args.stop_pid) is None:
            break
        time.sleep(args.interval)


if __name__ == "__main__":
    main()
