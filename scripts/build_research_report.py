"""Build the Korean research report (docs/RESEARCH_REPORT_KO.tex) with Tectonic.

Usage:
  python scripts/build_research_report.py              # whole report -> docs/RESEARCH_REPORT_KO.pdf
  python scripts/build_research_report.py --chapter ch05_totality
                                                       # one chapter alone, for checking

A chapter build wraps docs/research_report/<name>.tex with the shared preamble
and writes build/research_report/<name>/<name>.pdf. References to other
chapters are reported as undefined there; that is expected.
The summary lists page count, missing glyphs, undefined references and
overfull boxes wider than 2pt.
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
PARTS = DOCS / "research_report"
MAIN = DOCS / "RESEARCH_REPORT_KO.tex"
BUILD = ROOT / "build" / "research_report"


def compiler() -> str:
    local = ROOT / "build" / "tools" / "tectonic" / "tectonic.exe"
    if local.is_file():
        return str(local)
    found = shutil.which("tectonic")
    if not found:
        raise SystemExit("Tectonic not found")
    return found


def chapter_number(name: str) -> int:
    m = re.match(r"ch(\d+)_", name)
    return int(m.group(1)) if m else 1


def wrapper(name: str) -> str:
    pre = (PARTS / "preamble.tex").as_posix()
    body = (PARTS / f"{name}.tex").as_posix()
    if name.startswith("app"):
        start = "\\appendix\n"
    else:
        start = f"\\setcounter{{chapter}}{{{chapter_number(name) - 1}}}\n"
    return (
        "\\documentclass[11pt,a4paper,openany]{report}\n"
        f"\\input{{{pre}}}\n"
        "\\begin{document}\n"
        f"{start}"
        f"\\input{{{body}}}\n"
        "\\end{document}\n"
    )


def summarize(log: Path) -> dict:
    text = log.read_text(encoding="utf-8", errors="replace")
    pages = re.findall(r"Output written on .*?\((\d+) pages?", text)
    missing = sorted(set(re.findall(r"Missing character: There is no (.+?) in font", text)))
    undefined = sorted(set(re.findall(r"Reference `([^']+)' on page", text)))
    overfull = [float(v) for v in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide", text)]
    wide = [v for v in overfull if v > 2.0]
    return {
        "pages": int(pages[-1]) if pages else None,
        "missing_glyphs": missing,
        "undefined_refs": undefined,
        "overfull_over_2pt": len(wide),
        "worst_overfull_pt": max(wide) if wide else 0.0,
    }


def run(source: Path, outdir: Path) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(
        [compiler(), "--keep-logs", "--outdir", str(outdir), str(source)],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    log = outdir / (source.stem + ".log")
    info = summarize(log) if log.is_file() else {}
    info["returncode"] = proc.returncode
    if proc.returncode != 0:
        tail = (proc.stdout + proc.stderr).splitlines()[-25:]
        info["error_tail"] = tail
    return info


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chapter", help="file stem under docs/research_report, e.g. ch05_totality")
    args = parser.parse_args()

    if args.chapter:
        name = args.chapter.removesuffix(".tex")
        if not (PARTS / f"{name}.tex").is_file():
            raise SystemExit(f"no such chapter: {name}")
        outdir = BUILD / name
        outdir.mkdir(parents=True, exist_ok=True)
        source = outdir / f"{name}.tex"
        source.write_text(wrapper(name), encoding="utf-8")
        info = run(source, outdir)
        info["pdf"] = str(outdir / f"{name}.pdf")
    else:
        outdir = BUILD / "full"
        info = run(MAIN, outdir)
        pdf = outdir / (MAIN.stem + ".pdf")
        if info["returncode"] == 0 and pdf.is_file():
            shutil.copyfile(pdf, DOCS / pdf.name)
            info["pdf"] = str(DOCS / pdf.name)

    for key, value in info.items():
        if key == "error_tail":
            print("error_tail:")
            for line in value:
                print("  " + line)
        else:
            print(f"{key}: {value}")
    return 0 if info["returncode"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
