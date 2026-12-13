from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from contextlib import redirect_stdout, redirect_stderr
import io
from subprocess import CompletedProcess

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import fetch_inputs
import verify_all


class Verification(unittest.TestCase):
    def test_reject_out_of_range(self):
        for n in ["0", "-1", "22"]:
            with patch.object(sys, "argv", ["verify", "--graph", n]), redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as error:
                    verify_all.main()
                self.assertEqual(error.exception.code, 2)

    def test_all_uses_one_solve_per_distinct_graph(self):
        with patch.object(sys, "argv", ["verify", "--all"]), \
                patch.object(verify_all, "check_checksums", return_value=True), \
                patch.object(verify_all, "check_structure", return_value=True) as check, \
                patch.object(verify_all, "certify", return_value=True) as solve, redirect_stdout(io.StringIO()):
            with self.assertRaises(SystemExit) as result:
                verify_all.main()
            self.assertEqual(result.exception.code, 0)
            self.assertEqual(len(check.call_args.args[0]), 21)
            self.assertEqual(len({c.args[1]["point_file"] for c in solve.call_args_list}), 19)
            self.assertEqual(solve.call_count, 19)

    def test_solver_error_overrides_text(self):
        out = "RESULT: CERTIFIED\n4-colourable according to cadical195: False\n4-colourable according to kissat404: False"
        bad = CompletedProcess([], 1, out, "error")
        with patch.object(verify_all.subprocess, "run", return_value=bad), redirect_stdout(io.StringIO()):
            self.assertFalse(verify_all.certify(1, verify_all.manifest()[0]))

    def test_corrupt_seed_is_never_overwritten(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "seed"
            digest = fetch_inputs.sha256(b"valid").hexdigest()
            with self.assertRaises(ValueError):
                fetch_inputs.install(path, b"bad", digest)
            self.assertFalse(path.exists())
            path.write_bytes(b"local data")
            with self.assertRaises(ValueError):
                fetch_inputs.install(path, b"valid", digest)
            self.assertEqual(path.read_bytes(), b"local data")
