#!/usr/bin/env python3
"""Typeset the source-audited Stage 01 figure guide with existing figure assets.

Requires Python's standard library and pdfLaTeX (including amsmath, graphicx,
and Latin Modern). It does not rerun or alter the simulation.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def escape(text: str) -> str:
    substitutions = {
        "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$",
        "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    symbols = {
        "±": r"\pm", "·": r"\cdot", "½": r"\frac12", "×": r"\times",
        "Δ": r"\Delta", "Σ": r"\Sigma", "Ω": r"\Omega", "α": r"\alpha",
        "δ": r"\delta", "ε": r"\epsilon", "η": r"\eta", "κ": r"\kappa",
        "λ": r"\lambda", "ν": r"\nu", "ξ": r"\xi", "π": r"\pi", "ρ": r"\rho",
        "τ": r"\tau", "ω": r"\omega", "…": r"\ldots", "′": r"^{\prime}",
        "″": r"^{\prime\prime}", "ℓ": r"\ell", "∇": r"\nabla", "−": "-",
        "√": r"\surd", "∝": r"\propto", "∫": r"\int", "≈": r"\approx",
        "≤": r"\le", "≥": r"\ge", "ü": r"\ddot u",
    }
    supers = dict(zip("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺ᵀ", "0123456789-+T"))
    subs = {"₀": "0", "₂": "2"}
    output = []
    i = 0
    while i < len(text):
        char = text[i]
        if char in supers:
            span = ""
            while i < len(text) and text[i] in supers:
                span += supers[text[i]]; i += 1
            output.append(r"\textsuperscript{" + span + "}")
            continue
        if char in subs:
            output.append(r"\textsubscript{" + subs[char] + "}")
        elif char in symbols:
            output.append(r"\ensuremath{" + symbols[char] + "}")
        else:
            output.append(substitutions.get(char, char))
        i += 1
    return "".join(output)


def inline(text: str) -> str:
    pattern = re.compile(r"(\\\(.*?\\\)|`[^`]+`|\*\*.*?\*\*|\[[^\]]+\]\([^)]+\))")
    parts = pattern.split(text)
    result = []
    for part in parts:
        if part.startswith(r"\(") and part.endswith(r"\)"):
            result.append(part)
        elif part.startswith("`") and part.endswith("`"):
            result.append(r"\texttt{" + escape(part[1:-1]).replace(r"\_", r"\_\allowbreak ") + "}")
        elif part.startswith("**") and part.endswith("**"):
            result.append(r"\textbf{" + inline(part[2:-2]) + "}")
        elif part.startswith("[") and "](" in part:
            label, url = part[1:].split("](", 1)
            result.append(r"\href{\detokenize{" + url[:-1] + "}}{" + inline(label) + "}")
        else:
            result.append(escape(part))
    return "".join(result)


def to_latex(markdown: str, project: Path) -> str:
    lines = markdown.splitlines()
    body = []
    i = 0
    in_list = False

    def close_list():
        nonlocal in_list
        if in_list:
            body.append(r"\end{itemize}")
            in_list = False

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()
        if not stripped:
            close_list()
            body.append("")
            i += 1
            continue
        if stripped.startswith(r"\["):
            close_list()
            block = stripped
            while r"\]" not in block:
                i += 1
                if i >= len(lines):
                    raise ValueError("Unclosed display equation")
                block += "\n" + lines[i]
            equation = block[2:block.rfind(r"\]")].strip()
            if len(equation) > 170 and r"\qquad" in equation:
                equation = equation.replace(r",\qquad", r"\\").replace(r"\qquad", r"\\")
                equation = r"\begin{gathered}" + equation + r"\end{gathered}"
            body.append(r"\[" + equation + r"\]")
            i += 1
            continue
        image_match = re.fullmatch(r"!\[(.*?)\]\((.*?)\)", stripped)
        if image_match:
            close_list()
            image = (project / "docs" / image_match.group(2)).resolve()
            if image.with_suffix(".pdf").exists():
                image = image.with_suffix(".pdf")
            if not image.exists():
                raise FileNotFoundError(image)
            body.append(r"\begin{center}\includegraphics[width=\linewidth,height=.48\textheight,keepaspectratio]{\detokenize{" +
                        str(image) + r"}}\end{center}")
            i += 1
            continue
        if stripped.startswith("#"):
            close_list()
            count = len(stripped) - len(stripped.lstrip("#"))
            text = stripped[count:].strip()
            if count == 1:
                i += 1
                continue
            level = "section" if count == 2 else "subsection"
            body.append("\\" + level + "*{" + inline(text) + "}")
            body.append(r"\addcontentsline{toc}{" + level + "}{" + escape(text) + "}")
            i += 1
            continue
        if stripped.startswith("|"):
            close_list()
            table = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                row = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-+:?", c) for c in row):
                    table.append(row)
                i += 1
            columns = max(len(r) for r in table)
            body.append(r"\begin{center}\small")
            body.append(r"\begin{lrbox}{\guidetable}\begin{tabular}{" + "l" * columns + "}")
            body.append(r"\toprule")
            for r, row in enumerate(table):
                cells = row + [""] * (columns - len(row))
                body.append(" & ".join(inline(c) for c in cells) + r"\\")
                if r == 0:
                    body.append(r"\midrule")
            body.append(r"\bottomrule\end{tabular}\end{lrbox}")
            body.append(r"\ifdim\wd\guidetable>\linewidth\resizebox{\linewidth}{!}{\usebox{\guidetable}}\else\usebox{\guidetable}\fi")
            body.append(r"\end{center}")
            continue
        if stripped.startswith("- "):
            if not in_list:
                body.append(r"\begin{itemize}")
                in_list = True
            body.append(r"\item " + inline(stripped[2:]))
            i += 1
            continue
        close_list()
        body.append(inline(line))
        i += 1
    close_list()
    preamble = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=22mm]{geometry}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb,graphicx}
\newcommand{\href}[2]{#2}
\newcommand{\toprule}{\hline}
\newcommand{\midrule}{\hline}
\newcommand{\bottomrule}{\hline}
\setlength{\parindent}{0pt}
\setlength{\parskip}{.6em}
\setlength{\emergencystretch}{4em}
\newsavebox{\guidetable}
\title{Stage 01: a complete guide to every PNG\\[.5em]\large Physics, numerical procedures, algorithms, and interpretation}
\author{FK spring-chain numerical study}
\date{17 October 2026}
\begin{document}
\maketitle
\noindent This guide covers all eighteen archived PNG files through their nine figure types. Equations, data sources, interpretations and limitations are traced to the original runs.
\setcounter{tocdepth}{1}
{\small\setlength{\parskip}{0pt}\tableofcontents}
\clearpage
"""
    return preamble + "\n".join(body) + "\n" + r"\end{document}" + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--markdown", type=Path)
    parser.add_argument("--output-directory", type=Path)
    args = parser.parse_args()
    project = args.project_root.resolve()
    markdown = args.markdown or project / "docs/STAGE01_FIGURE_GUIDE.md"
    output = (args.output_directory or project / "docs").resolve()
    output.mkdir(parents=True, exist_ok=True)
    source = to_latex(markdown.read_text(), project)
    tex = output / "STAGE01_FIGURE_GUIDE.tex"
    tex.write_text(source)
    if not shutil.which("pdflatex"):
        raise SystemExit("pdfLaTeX is required to build the PDF. The Markdown guide remains readable.")
    work = Path(tempfile.mkdtemp(prefix="fk-guide-latex-"))
    env = os.environ.copy()
    env["TEXMFVAR"] = str(work / "texmf-var")
    env["TEXMFCACHE"] = str(work / "texmf-cache")
    for attempt in range(3):
        log = work / f"pass-{attempt+1}.log"
        with log.open("w") as file:
            subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
                            "-output-directory=" + str(work), str(tex)], cwd=work,
                           env=env, stdout=file, stderr=subprocess.STDOUT, check=True)
    shutil.copy2(work / "STAGE01_FIGURE_GUIDE.pdf", output / "STAGE01_FIGURE_GUIDE.pdf")
    shutil.copy2(work / "STAGE01_FIGURE_GUIDE.log", output / "STAGE01_FIGURE_GUIDE_build.log")
    print(output / "STAGE01_FIGURE_GUIDE.pdf")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
