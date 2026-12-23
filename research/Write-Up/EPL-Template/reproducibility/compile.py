#!/usr/bin/env python3
"""Compile this project using its own latexmkrc; no Python packages required."""
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile

PROJECT = Path(__file__).resolve().parent.parent
jobs = sys.argv[1:] or ["main", "supplementary"]
if any(job not in ("main", "supplementary") for job in jobs):
    raise SystemExit("Choose main and/or supplementary.")
launcher = ["perl", "-e",
            'do "./latexmkrc" or die($@ || $!); exec @ARGV or die "exec: $!";']
prefixes = ("TEX", "BIB", "BST", "TFMFONTS", "T1FONTS", "VFFONTS", "PKFONTS")
with tempfile.TemporaryDirectory(prefix="epl-tex-cache-") as cache:
    env = {k: v for k, v in os.environ.items() if not k.startswith(prefixes)}
    for key, directory in (("TEXMFHOME", "empty-home"), ("TEXMFVAR", "var"),
                           ("TEXMFCONFIG", "config")):
        env[key] = str(Path(cache) / directory)
    subprocess.run(["mktexlsr", str(PROJECT / "tex_support")],
                   check=True, capture_output=True)
    for job in jobs:
        def run(command, label):
            result = subprocess.run(launcher + command, cwd=PROJECT, env=env,
                                    text=True, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT)
            (PROJECT / f"{job}.{label}.txt").write_text(result.stdout)
            if result.returncode:
                print(result.stdout[-10000:])
                raise SystemExit(result.returncode)
        latex = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
                 "-file-line-error", "-recorder", f"{job}.tex"]
        run(latex, "pass1")
        run(["bibtex", job], "bibtex")
        for iteration in range(2, 7):
            run(latex, f"pass{iteration}")
            log = (PROJECT / f"{job}.log").read_text(errors="replace")
            if iteration >= 3 and not re.search(
                r"Rerun to get cross-references right|Label\(s\) may have changed|"
                r"Citation .* undefined|rerunfilecheck Warning", log):
                break
        if re.search(r"LaTeX Warning: Reference|Package natbib Warning: Citation|"
                     r"There were undefined (?:references|citations)|"
                     r"Rerun to get cross-references right", log, re.I):
            raise SystemExit(f"Unresolved reference in {job}; inspect the log.")
        match = re.search(rf"Output written on {job}\.pdf \((\d+) pages?", log)
        if not match:
            raise SystemExit(f"Missing PDF completion in {job}.log")
        print(f"{job}.pdf: {match.group(1)} pages", flush=True)
