#!/usr/bin/env python3
"""Post-run verification for one G4-A arm.

Checks what the run actually loaded, not what the config asked for:
  1. [p2_pln] backend= line   -> must equal the arm's expected PLN backend
  2. backend= token in the Inference input line -> must equal the arm's expected HMM
  3. [final_clone_filter] loaded sha256 -> must equal the pinned patch hash
  4. arm C only: AGH40 kernel self-check passed
  5. inference actually finished (All done / final bulk clones present)

Exit 0 only if every check passes; the arm is otherwise excluded from comparison.
"""
import pathlib
import re
import sys

EXPECT_FILTER_SHA = "51229cd3bf0be518da12aa286cd3bce08f0ea7f17b5dbb26defc5a793c2f415c"
ARMS = {"A": ("e1", "reference"), "B": ("c1", "reference"), "C": ("c1", "agh40")}


def check(arm, base):
    hmm_exp, pln_exp = ARMS[arm]
    base = pathlib.Path(base)
    # R writes progress and message() output to stderr, so both streams are
    # scanned: run.log for stdout, run.err for the attach/inference transcript.
    parts = []
    for name in ("run.err", "run.log"):
        p = base / "logs" / name
        if p.is_file():
            parts.append(p.read_text(errors="replace"))
    if not parts:
        return False, [f"no run.log/run.err under {base / 'logs'}"], {}
    text = "\n".join(parts)
    errs, info = [], {}

    m = re.search(r"\[p2_pln\] backend=(\S+?)[:\s]", text)
    pln_act = m.group(1) if m else None
    info["pln_actual"] = pln_act
    if pln_act != pln_exp:
        errs.append(f"PLN backend actual={pln_act!r} expected={pln_exp!r}")

    m = re.search(r"Inference input:.*?backend=(\w+)", text)
    hmm_act = m.group(1) if m else None
    info["hmm_actual"] = hmm_act
    if hmm_act is None:
        errs.append("HMM backend line (Inference input ... backend=) not found")
    elif hmm_act != hmm_exp:
        errs.append(f"HMM backend actual={hmm_act!r} expected={hmm_exp!r}")

    m = re.search(r"\[final_clone_filter\] loaded sha256=([0-9a-f]{64})", text)
    flt_act = m.group(1) if m else None
    info["filter_sha"] = flt_act
    if flt_act is None:
        errs.append("final_clone_filter load line not found (patch may not be active)")
    elif flt_act != EXPECT_FILTER_SHA:
        errs.append(f"final_clone_filter sha {flt_act} != {EXPECT_FILTER_SHA}")

    if arm == "C":
        if "[p2_pln] kernel check passed" not in text:
            errs.append("AGH40 kernel self-check line missing")

    if "All done" not in text:
        errs.append("'All done' not found; inference may not have completed")

    finals = list((base / "numbat").glob("bulk_clones_final.tsv.gz"))
    info["bulk_clones_final"] = bool(finals)
    if not finals:
        errs.append("bulk_clones_final.tsv.gz missing")

    prov = base / "arm_provenance.txt"
    if prov.is_file():
        ptxt = prov.read_text()
        info["exit_code"] = re.search(r"exit_code=(\d+)", ptxt).group(1) \
            if re.search(r"exit_code=(\d+)", ptxt) else None
        if info["exit_code"] not in ("0",):
            errs.append(f"runner exit_code={info['exit_code']}")

    return not errs, errs, info


def main():
    if len(sys.argv) not in (3, 4):
        print(__doc__)
        return 2
    arm, base = sys.argv[1], sys.argv[2]
    ok, errs, info = check(arm, base)
    for k, v in info.items():
        print(f"  {k} = {v}")
    if len(sys.argv) == 4:
        pathlib.Path(sys.argv[3]).write_text(
            "\n".join(f"{k}\t{v}" for k, v in info.items())
            + f"\nstatus\t{'PASS' if ok else 'FAIL'}\n"
            + "".join(f"error\t{e}\n" for e in errs)
        )
    if ok:
        print(f"ARM {arm}: PASS")
        return 0
    for e in errs:
        print(f"ARM {arm}: ERROR {e}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
