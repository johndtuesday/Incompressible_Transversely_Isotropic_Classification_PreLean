"""Build in an isolated copy. No tracked typesetting inputs are overwritten."""
import argparse
from pathlib import Path
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
PAPER = "Transverse_Isotropy"
PYTHON = [sys.executable, "-B"]

def copy_project(dest):
    shutil.copytree(ROOT / "paper", dest, dirs_exist_ok=True)
    for name in ("code", "checks", "offline"):
        shutil.copytree(ROOT / "verification" / name, dest / name, dirs_exist_ok=True)

def run(cwd, *args):
    print("+", *args, flush=True)
    subprocess.run(args, cwd=cwd, check=True)

def latex(dest, name, count):
    for n in range(1, count + 1):
        print(f"Pass {n} of {count} for {name}", flush=True)
        logfile = dest / f"pass-{n}.txt"
        with logfile.open("wb") as stream:
            proc = subprocess.run(["pdflatex", "-no-shell-escape", "-interaction=nonstopmode",
                                   "-halt-on-error", "-file-line-error", name + ".tex"],
                                  cwd=dest, stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode:
            print(logfile.read_text(errors="replace")[-2600:], file=sys.stderr)
            proc.check_returncode()

def build_paper():
    dest = BUILD / "paper"
    copy_project(dest)
    latex(dest, PAPER, 3)
    for name in ("bookends", "float_check", "spacing"):
        run(dest, *PYTHON, f"code/{name}.py")
    print(dest / (PAPER + ".pdf"))

def supplement():
    dest = BUILD / "source"
    shutil.copytree(ROOT / "research" / "source", dest, dirs_exist_ok=True)
    latex(dest, "continuation", 1)
    run(dest, *PYTHON, "reader.py", str(BUILD / "One_Similarity.pdf"))

def figures():
    dest = BUILD / "artwork"
    copy_project(dest)
    for name in ("draw maps layouts draw_constant draw_rigid galleries draw_bundles draw_euler "
                 "draw_twist draw_shear draw_three draw_pairs draw_fibers draw_one crosscut").split():
        extra = ["--export","checks/gallery-data"] if name == "galleries" else []
        run(dest, *PYTHON, f"code/{name}.py", *extra)
    print(dest / "figures")

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions.")
    os.environ["MPLBACKEND"] = "Agg"
    options = {"paper":build_paper, "supplement":supplement, "figures":figures}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=options)
    options[parser.parse_args().target]()
