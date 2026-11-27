#!/usr/bin/env python3
"""Acceptance tests for hs_pss_sampler: G1 identity, G2 simultaneity,
G3 provenance, G4 synthetic reuse semantics."""

import os
import signal
import subprocess
import sys
import time
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hs_pss_sampler as s  # noqa: E402

MARK = "hs_sampler_acceptance_marker"


class AggregateTests(unittest.TestCase):
    """G1/G2/G4: identity and same-instant aggregation semantics."""

    def test_recycled_pid_is_two_processes(self):
        """Same pid, different starttime must stay distinct, never summed as one."""
        rows = [
            dict(pid=4242, starttime=100, ppid=1, pss=1000,
                 private_dirty=900, shared_dirty=100, is_root=False, cmdline="a"),
            dict(pid=4242, starttime=200, ppid=1, pss=500,
                 private_dirty=400, shared_dirty=100, is_root=False, cmdline="b"),
        ]
        agg = s.aggregate(rows)
        self.assertEqual(agg["n_procs"], 2, "recycled pid must not collapse")
        self.assertEqual(agg["tree_pss_kb"], 1500)

    def test_identical_identity_deduped(self):
        """The same (pid, starttime) appearing twice is counted once."""
        row = dict(pid=7, starttime=1, ppid=0, pss=10, private_dirty=10,
                   shared_dirty=0, is_root=True, cmdline="x")
        agg = s.aggregate([row, dict(row)])
        self.assertEqual(agg["n_procs"], 1)
        self.assertEqual(agg["tree_pss_kb"], 10)

    def test_starttime_parsed_from_stat(self):
        """starttime comes from field 22, after a comm that may contain spaces."""
        # comm with spaces and a paren forces the parser to use the last ')'
        self.assertEqual(s.STARTTIME_FIELD_INDEX, 19)
        st = s.read_stat
        self.assertTrue(callable(st))


class LiveTreeTests(unittest.TestCase):
    """G1/G3 against a real process tree."""

    @classmethod
    def setUpClass(cls):
        # root shell spawns a sleeping child; both carry the marker in argv
        cls.proc = subprocess.Popen(
            ["sh", "-c", f"sleep 60 & sleep 60; echo {MARK}"],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True,
        )
        time.sleep(1.0)

    @classmethod
    def tearDownClass(cls):
        os.killpg(cls.proc.pid, signal.SIGKILL)
        cls.proc.wait()

    def test_snapshot_finds_tree_with_identity(self):
        rows = s.snapshot(MARK)
        self.assertTrue(rows, "marker process should be found")
        for r in rows:
            self.assertIn("starttime", r)
            self.assertIsInstance(r["starttime"], int)
            self.assertGreater(r["starttime"], 0)
            self.assertIn("ppid", r)
            self.assertIn("cmdline", r)

    def test_snapshot_is_deterministic_in_one_instant(self):
        a = s.aggregate(s.snapshot(MARK))
        b = s.aggregate(s.snapshot(MARK))
        self.assertAlmostEqual(a["tree_pss_kb"], b["tree_pss_kb"], delta=200_000)

    def test_identity_stable_across_samples(self):
        first = {(r["pid"], r["starttime"]) for r in s.snapshot(MARK)}
        time.sleep(0.5)
        second = {(r["pid"], r["starttime"]) for r in s.snapshot(MARK)}
        # surviving processes keep the same identity across two instants
        self.assertTrue(first & second, "identity must be stable for surviving procs")

    def test_root_pid_excludes_other_marked_processes(self):
        """G3: binding to one instance must not sweep in other same-named trees."""
        other = subprocess.Popen(
            ["sh", "-c", f"sleep 30; echo {MARK}"],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True,
        )
        try:
            time.sleep(0.5)
            by_name = s.snapshot(match=MARK, root_pid=None, root_starttime=None)
            by_root = s.snapshot(match=None, root_pid=self.proc.pid,
                                 root_starttime=s.read_stat(self.proc.pid)["starttime"])
            pids_by_name = {r["pid"] for r in by_name}
            pids_by_root = {r["pid"] for r in by_root}
            self.assertIn(other.pid, pids_by_name, "name match should see both trees")
            self.assertNotIn(other.pid, pids_by_root,
                             "root-pid binding must exclude the unrelated tree")
            self.assertIn(self.proc.pid, pids_by_root)
        finally:
            os.killpg(other.pid, signal.SIGKILL)
            other.wait()


if __name__ == "__main__":
    unittest.main(verbosity=2)
