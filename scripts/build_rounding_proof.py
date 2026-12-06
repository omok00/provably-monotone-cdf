"""Build the mathematical proof with Tectonic and check embedded PDF fonts.

Usage: python scripts/build_rounding_proof.py [--language ko|en] [--tectonic PATH]
The compiler can be placed in build/tools/tectonic/tectonic.exe or on PATH.
The source uses static Windows fonts and needs the Tectonic LaTeX bundle.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path
import xml.etree.ElementTree as ET

import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
SOURCES = {
    "ko": ROOT / "docs" / "NORMAL_CORRECT_ROUNDING.tex",
    "en": ROOT / "docs" / "NORMAL_CORRECT_ROUNDING_EN.tex",
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tectonic", type=Path)
    parser.add_argument("--language", choices=tuple(SOURCES), default="ko")
    args = parser.parse_args()
    source = SOURCES[args.language]
    source_digest = hashlib.sha256(source.read_bytes()).hexdigest()
    output = source.with_suffix(".pdf")
    build = ROOT / "build" / "latex" / (
        "normal-rounding" if args.language == "ko" else "normal-rounding-en"
    )
    local = ROOT / "build" / "tools" / "tectonic" / "tectonic.exe"
    compiler = str(args.tectonic) if args.tectonic else (
        str(local) if local.is_file() else shutil.which("tectonic")
    )
    if not compiler:
        raise SystemExit("Tectonic not found; use --tectonic PATH.")
    build.mkdir(parents=True, exist_ok=True)
    lean_report_path = ROOT / "results/2026-10-15/lean-proof-audit.json"
    if not lean_report_path.is_file():
        raise SystemExit("Run scripts/check_lean_proof.py before building the proof PDF.")
    lean_report = json.loads(lean_report_path.read_text(encoding="utf-8"))
    if not (lean_report.get("project_build_passed")
            and lean_report.get("kernel_axiom_audit_passed")):
        raise SystemExit("The recorded Lean audit did not pass.")
    for relative, digest in lean_report["source_sha256"].items():
        source_path = ROOT / relative
        if hashlib.sha256(source_path.read_bytes()).hexdigest() != digest:
            raise SystemExit("Lean sources changed; rerun scripts/check_lean_proof.py.")
    env = os.environ.copy()
    if os.name == "nt":
        # The standalone Windows compiler does not ship a Fontconfig config.
        # Set it only for this child process; leave the user's environment alone.
        config = ET.Element("fontconfig")
        ET.SubElement(config, "dir").text = "C:/Windows/Fonts"
        ET.SubElement(config, "cachedir").text = (build / "font-cache").as_posix()
        config_path = build / "fonts.conf"
        ET.ElementTree(config).write(config_path, encoding="utf-8",
                                     xml_declaration=True)
        env["FONTCONFIG_FILE"] = str(config_path)
    command = [compiler, "--keep-logs", "--keep-intermediates", "--outdir",
               str(build), str(source)]
    result = subprocess.run(command, cwd=ROOT, env=env, capture_output=True,
                            text=True, encoding="utf-8", errors="replace")
    (build / "compiler-output.txt").write_text(
        result.stdout + result.stderr, encoding="utf-8"
    )
    print(result.stdout + result.stderr, end="", flush=True)
    if result.returncode:
        raise SystemExit(result.returncode)
    if hashlib.sha256(source.read_bytes()).hexdigest() != source_digest:
        raise SystemExit("LaTeX source changed during compilation; rerun the build.")
    log = source.with_suffix(".log").name
    log_text = (build / log).read_text(encoding="utf-8", errors="replace")
    forbidden = ("Missing character:", "Undefined control sequence",
                 "There were undefined references", "multiply defined",
                 "Overfull \\hbox", "Overfull \\vbox")
    warnings = [line.strip() for line in log_text.splitlines()
                if any(word in line for word in forbidden)]
    if warnings:
        raise SystemExit("Proof PDF validation failed:\n" + "\n".join(warnings))
    pdf = build / output.name
    with fitz.open(pdf) as doc:
        fonts = {}
        for page in doc:
            for font in page.get_fonts(full=True):
                xref = font[0]
                name, ext, kind, data = doc.extract_font(xref)
                fonts[xref] = {"name": name, "extension": ext,
                               "type": kind, "embedded_bytes": len(data)}
        if not fonts or any(not item["embedded_bytes"] for item in fonts.values()):
            raise SystemExit("A PDF font was not embedded.")
        text = "\n".join(page.get_text() for page in doc)
        # Compare a Korean phrase as well as theorem numbering, without
        # relying on every math symbol having a plain-text equivalent.
        # PDF readers reconstruct CJK spaces differently; rendering is checked
        # separately. Compare the actual Korean characters and theorem digits.
        compact_text = "".join(text.split())
        if args.language == "ko":
            expected = ("\uc62c\ubc14\ub978\ubc18\uc62c\ub9bc", "\uc815\ub9ac2.")
        else:
            compact_text = compact_text.lower()
            expected = ("background", "partialcorrectness", "theorem", "lean")
        if any(phrase not in compact_text for phrase in expected):
            raise SystemExit("Expected proof text was not extractable.")
        if "\ufffd" in text:
            raise SystemExit("Replacement character found in PDF text.")
        (build / "extracted-text.txt").write_text(text, encoding="utf-8")
        page_count = doc.page_count
        preview_indices = sorted({0, page_count // 2, page_count - 1})
        for index in preview_indices:
            doc[index].get_pixmap(matrix=fitz.Matrix(1.5, 1.5)).save(
                build / f"page-{index + 1:02d}.png"
            )
    shutil.copy2(pdf, output)
    report = {
        "source": str(source.relative_to(ROOT)),
        "pdf": str(output.relative_to(ROOT)),
        "language": args.language,
        "source_sha256": source_digest,
        "pages": page_count,
        "pdf_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "fonts": list(fonts.values()),
        "all_fonts_embedded": True,
        "missing_glyph_warnings": False,
        "undefined_references": False,
        "overfull_boxes": False,
        "proof_assistant_verified": False,
        "lean_verification_scope": "Selected mathematical components; not the whole document or C++ program.",
        "lean_selected_theorem_count": lean_report["theorem_count"],
        "lean_audit_passed": True,
        "lean_audit_sha256": hashlib.sha256(lean_report_path.read_bytes()).hexdigest(),
    }
    (build / "validation.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Validated {page_count} pages, {len(fonts)} embedded fonts.")
    print(f"PDF: {output}")


if __name__ == "__main__":
    main()
