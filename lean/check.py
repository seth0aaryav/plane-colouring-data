"""Check the bundled G773 proof, including a negative control, outside the source tree."""
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LRAT = Path("g773/g773_r.lrat")
DIGEST = "2a3247e35fbacf56abfeee12a7007a01fa58da9fa7de340abfb2d7d8cef352ae"


def run():
    with tempfile.TemporaryDirectory(prefix="g773-") as tmp:
        work = Path(tmp)
        shutil.copytree(HERE, work, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns("*.olean*", "*.ilean", "*.gz", "__pycache__", LRAT.name))
        with gzip.open(HERE / (str(LRAT) + ".gz")) as src, (work / LRAT).open("wb") as dest:
            shutil.copyfileobj(src, dest)
        with (work / LRAT).open("rb") as proof:
            if hashlib.file_digest(proof, "sha256").hexdigest() != DIGEST:
                raise SystemExit("Wrong G773 LRAT digest")
        env = dict(os.environ, LEAN_PATH=str(work))

        def lean(*args, **kw):
            args = [str(work / a) if a.endswith(".lean") else a for a in args]
            return subprocess.run(["lean", *args], cwd=work, env=env, **kw)

        lean("--version", check=True)
        for name in ("Colouring", "G773Data"):
            lean("-o", name + ".olean", name + ".lean", check=True)
        lean("TestK5.lean", check=True)
        bad = lean("TestK5bad.lean", stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if bad.returncode != 1 or "LRAT.check k5proof" not in bad.stdout or "is false" not in bad.stdout:
            raise SystemExit("Expected Lean to reject the truncated K5 proof.\n" + bad.stdout)
        print("Truncated K5 proof rejected", flush=True)
        lean("G773.lean", check=True)
        print("G773 proof checked")


if __name__ == "__main__":
    run()
