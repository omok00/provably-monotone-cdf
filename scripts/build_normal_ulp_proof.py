"""Build the normal_core tight ULP proof and check embedded fonts."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "docs/NORMAL_ULP_BOUND.tex"
BUILD = ROOT / "build/latex/normal-ulp-bound"
CERTIFICATE = ROOT / "results/2026-10-16/normal-ulp-certificate.json"


def main():
    certificate = json.loads(CERTIFICATE.read_text(encoding="utf-8"))
    assert certificate["directed_constant_checks_passed"]
    assert certificate["analytic_upper_bound"] == certificate["witness_distance"] == 1716
    for name, digest in certificate["source_sha256"].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != digest:
            raise RuntimeError("Certificate is stale; rerun scripts/certify_normal_ulp.py")
    compiler = ROOT / "build/tools/tectonic/tectonic.exe"
    if not compiler.exists():
        compiler = shutil.which("tectonic")
    if not compiler:
        raise RuntimeError("Tectonic not found")
    BUILD.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    if os.name == "nt":
        cfg = ET.Element("fontconfig")
        ET.SubElement(cfg, "dir").text = "C:/Windows/Fonts"
        ET.SubElement(cfg, "cachedir").text = (BUILD/"font-cache").as_posix()
        path = BUILD / "fonts.conf"
        ET.ElementTree(cfg).write(path, encoding="utf-8", xml_declaration=True)
        env["FONTCONFIG_FILE"] = str(path)
    source_digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    completed = subprocess.run([str(compiler), "--keep-logs", "--outdir", str(BUILD), str(SOURCE)],
                               cwd=ROOT, env=env, capture_output=True, text=True,
                               encoding="utf-8", errors="replace")
    output = completed.stdout + completed.stderr
    (BUILD/"compiler-output.txt").write_text(output, encoding="utf-8")
    if completed.returncode:
        print(output)
        raise SystemExit(completed.returncode)
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != source_digest:
        raise RuntimeError("LaTeX source changed during compilation")
    log = (BUILD/SOURCE.with_suffix(".log").name).read_text(encoding="utf-8", errors="replace")
    bad = [line for line in log.splitlines() if any(s in line for s in
           ["Missing character:", "Undefined control sequence", "undefined references",
            "multiply defined", "Overfull \\hbox", "Overfull \\vbox"])]
    if bad:
        raise RuntimeError("PDF validation failed:\n" + "\n".join(bad))
    pdf = BUILD / SOURCE.with_suffix(".pdf").name
    with fitz.open(pdf) as doc:
        fonts = {}
        for page in doc:
            for f in page.get_fonts(full=True):
                name, ext, kind, data = doc.extract_font(f[0])
                fonts[f[0]] = {"name": name, "extension": ext, "type": kind, "embedded_bytes": len(data)}
        assert fonts and all(f["embedded_bytes"] for f in fonts.values())
        extracted = "\n".join(page.get_text() for page in doc)
        assert "1716" in extracted and "\ufffd" not in extracted
        (BUILD/"extracted-text.txt").write_text(extracted, encoding="utf-8")
        for i in sorted({0, len(doc)//2, len(doc)-1}):
            doc[i].get_pixmap(matrix=fitz.Matrix(1.5, 1.5)).save(BUILD/f"page-{i+1:02d}.png")
        pages = len(doc)
    target = SOURCE.with_suffix(".pdf")
    shutil.copy2(pdf, target)
    report = {"source": SOURCE.relative_to(ROOT).as_posix(), "source_sha256": source_digest,
              "pdf": target.relative_to(ROOT).as_posix(),
              "pdf_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
              "certificate_sha256": hashlib.sha256(CERTIFICATE.read_bytes()).hexdigest(),
              "pages": pages, "all_fonts_embedded": True, "fonts": list(fonts.values()),
              "missing_glyphs": False, "overfull_boxes": False,
              "lean_verified": False,
              "scope": "Mathematical proof with directed MPFR constant certification and a tightness witness; external contracts assumed."}
    (BUILD/"validation.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Validated {pages} pages and {len(fonts)} embedded fonts: {target}")


if __name__ == "__main__":
    main()
