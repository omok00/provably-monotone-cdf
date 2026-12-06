"""Build docs/NORMAL_CR64_BOOK_KO.tex, the self-contained guide to the normal_cdf_cr64 proof.

The book interleaves background chapters (docs/cr64_book/b*.tex) with the proof
chapters of docs/NORMAL_CR64_PROOF_KO.tex.  The proof text is not copied by hand:
this script regenerates docs/cr64_book/gen/ from the proof sources on every build,
so the book always carries the reviewed proof verbatim.  While generating it inserts
commentary ("annotation") files at fixed hook points:

  intro-<chapter label>   right after the \\chapter line
  sec-<key>               right after a \\section line
  stmt-<label>            right after \\end{lemma} (theorem, definition, ...)
  proof-<label>           right after the \\end{proof} of that statement
  outro-<chapter label>   at the end of the chapter

A hook is filled when docs/cr64_book/annot/<hook>.tex exists (':' in labels becomes
'-').  Annotation files must not contain numbered theorem-like environments, so the
numbers inside each proof chapter stay those of the proof document.

Usage:
  python scripts/build_cr64_book.py                 # whole book -> docs/NORMAL_CR64_BOOK_KO.pdf
  python scripts/build_cr64_book.py --gen-only      # regenerate docs/cr64_book/gen/ and the hook list
  python scripts/build_cr64_book.py --parts b09_ball,ch-ballsound
                                                    # build only these chapter files (for checking)
  python scripts/build_cr64_book.py --draft         # the book as it stands, while it is being written

A partial build writes build/cr64_book/parts/<name>/<name>.pdf.  References to chapters
outside the selection are reported as undefined there; that is expected.

A draft build also writes docs/NORMAL_CR64_BOOK_KO.pdf, but marks what is not written
yet: a stub chapter (first line "% STUB") becomes its title and an "empty" box, an
unfilled chapter-intro, statement or proof hook becomes a grey "[해설 비어 있음: hook]"
line, and a status chapter after the table of contents lists every chapter's state.
TeX errors do not stop a draft build.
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
BOOKDIR = DOCS / "cr64_book"
GEN = BOOKDIR / "gen"
ANNOT = BOOKDIR / "annot"
MAIN = DOCS / "NORMAL_CR64_BOOK_KO.tex"
PROOF = DOCS / "NORMAL_CR64_PROOF_KO.tex"
BUILD = ROOT / "build" / "cr64_book"

THEOREM_ENVS = ("theorem", "lemma", "proposition", "corollary", "definition", "example", "remark")


def compiler() -> str:
    local = ROOT / "build" / "tools" / "tectonic" / "tectonic.exe"
    if local.is_file():
        return str(local)
    found = shutil.which("tectonic")
    if not found:
        raise SystemExit("Tectonic not found")
    return found


def key_of(label: str) -> str:
    return label.replace(":", "-")


# ----------------------------------------------------------------------------
# Generation
# ----------------------------------------------------------------------------

def proof_parts() -> tuple[str, str]:
    """Return (macro block of the proof preamble, document body with inputs expanded)."""
    text = PROOF.read_text(encoding="utf-8")
    pre_start = text.index("\\input{research_report/preamble.tex}")
    pre_start = text.index("\n", pre_start) + 1
    pre_end = text.index("\\title{")
    macros = text[pre_start:pre_end]
    body_start = text.index("\\tableofcontents")
    body_start = text.index("\n", body_start) + 1
    body_end = text.rindex("\\end{document}")
    body = text[body_start:body_end]

    def expand(m: re.Match) -> str:
        return (DOCS / m.group(1)).read_text(encoding="utf-8")

    body = re.sub(r"^\\input\{(cr64_proof/[^}]+)\}[ \t]*$", expand, body, flags=re.M)
    return macros, body


def split_chapters(body: str) -> list[tuple[str, bool, str]]:
    """Split the body into (chapter label, is_appendix, text) triples."""
    lines = body.split("\n")
    chapters: list[tuple[str, bool, list[str]]] = []
    appendix = False
    current: list[str] | None = None
    for line in lines:
        if line.strip() == "\\appendix":
            appendix = True
            continue
        if line.startswith("\\chapter"):
            m = re.search(r"\\label\{([^}]+)\}", line)
            if not m:
                raise SystemExit(f"chapter without label: {line}")
            current = []
            chapters.append((m.group(1), appendix, current))
        if current is None:
            continue  # material before the first chapter (comments only)
        current.append(line)
    out = []
    for label, app, chunk in chapters:
        # drop trailing separator comments that belong to the next chapter
        while chunk and (chunk[-1].strip() == "" or chunk[-1].lstrip().startswith("%")):
            chunk.pop()
        out.append((label, app, "\n".join(chunk) + "\n"))
    return out


DRAFT_MARKED_KINDS = ("chapter-intro", "after-proof")  # plus every "after-<statement env>"


def marked_in_draft(kind: str) -> bool:
    """Hooks that a draft build marks as empty when no annotation file exists."""
    return kind in DRAFT_MARKED_KINDS or (kind.startswith("after-") and kind[6:] in THEOREM_ENVS)


def insert_hooks(label: str, text: str, draft: bool = False) -> tuple[str, list[dict]]:
    """Insert annotation hooks; return the new text and the list of hooks.

    In a draft build an unfilled intro/statement/proof hook prints a one-line
    "해설 비어 있음" marker instead of nothing."""
    chkey = key_of(label)
    hooks: list[dict] = []
    out: list[str] = []
    env = None          # current theorem-like environment name
    env_label = None    # its label
    env_title = ""
    last_label = None   # most recent labeled statement
    last_title = ""
    proof_target = None
    in_proof = False
    section_no = 0
    list_depth = 0      # nesting of itemize/enumerate/description
    block_no = {"list": 0, "code": 0, "table": 0}

    def hook(name: str, kind: str, about: str) -> None:
        hooks.append({"hook": name, "kind": kind, "about": about, "chapter": label})
        path = ANNOT / f"{name}.tex"
        if path.is_file():
            out.append(f"\\input{{cr64_book/annot/{name}.tex}}")
        elif draft and marked_in_draft(kind):
            out.append(f"\\EmptyAnnot{{{name}}}")

    lines = text.split("\n")
    for i, line in enumerate(lines):
        out.append(line)
        stripped = line.strip()
        if i == 0:
            hook(f"intro-{chkey}", "chapter-intro", line)
            continue
        m = re.match(r"\\section\*?\{(.*)\}(\\label\{([^}]+)\})?", stripped)
        if m:
            section_no += 1
            name = f"sec-{key_of(m.group(3))}" if m.group(3) else f"sec-{chkey}-{section_no}"
            hook(name, "section-intro", stripped)
            continue
        m = re.match(r"\\begin\{(" + "|".join(THEOREM_ENVS) + r")\}(\[(.*?)\])?", stripped)
        if m:
            env = m.group(1)
            env_title = m.group(3) or ""
            env_label = None
        if env:
            lm = re.search(r"\\label\{([^}]+)\}", line)
            if lm and env_label is None:
                env_label = lm.group(1)
            if f"\\end{{{env}}}" in line:
                if env_label:
                    hook(f"stmt-{key_of(env_label)}", f"after-{env}",
                         f"{env} [{env_title}] {env_label}")
                    last_label, last_title = env_label, env_title
                env = None
                env_label = None
                continue
        m = re.match(r"\\begin\{proof\}(\[(.*)\])?", stripped)
        if m:
            target = None
            if m.group(2):
                rm = re.search(r"\\ref\{([^}]+)\}", m.group(2))
                target = rm.group(1) if rm else None
            proof_target = target or last_label
            in_proof = True
        if "\\end{proof}" in line:
            in_proof = False
            if proof_target:
                hook(f"proof-{key_of(proof_target)}", "after-proof", f"proof of {proof_target}")
            proof_target = None
            continue
        # top-level lists, code listings and tables outside statements and proofs
        opened = len(re.findall(r"\\begin\{(?:itemize|enumerate|description)\}", line))
        closed = len(re.findall(r"\\end\{(?:itemize|enumerate|description)\}", line))
        list_depth += opened - closed
        if env is None and not in_proof:
            if closed and list_depth == 0:
                block_no["list"] += 1
                hook(f"list-{chkey}-{block_no['list']}", "after-list", f"list ending at: {stripped[:80]}")
            elif "\\end{lstlisting}" in line:
                block_no["code"] += 1
                hook(f"code-{chkey}-{block_no['code']}", "after-code", "code listing")
            elif "\\end{table}" in line:
                block_no["table"] += 1
                hook(f"table-{chkey}-{block_no['table']}", "after-table", "table")
    hook(f"outro-{chkey}", "chapter-outro", label)
    return "\n".join(out) + "\n", hooks


def generate(gen: Path = GEN, draft: bool = False) -> list[dict]:
    """Write the proof chapters with hooks into `gen` (docs/cr64_book/gen by default)."""
    gen.mkdir(parents=True, exist_ok=True)
    ANNOT.mkdir(parents=True, exist_ok=True)
    macros, body = proof_parts()
    header = "% GENERATED by scripts/build_cr64_book.py from docs/NORMAL_CR64_PROOF_KO.tex. Do not edit.\n"
    (gen / "proof_macros.tex").write_text(header + macros, encoding="utf-8")
    all_hooks: list[dict] = []
    order = []
    for label, app, text in split_chapters(body):
        new, hooks = insert_hooks(label, text, draft=draft)
        name = key_of(label)
        (gen / f"{name}.tex").write_text(header + new, encoding="utf-8")
        all_hooks.extend(hooks)
        order.append((name, app))
    if gen != GEN:
        return all_hooks
    # hook list for writers
    lines = ["# hook\tkind\tchapter\tabout"]
    for h in all_hooks:
        about = h["about"].replace("\t", " ")
        if len(about) > 110:
            about = about[:107] + "..."
        lines.append(f"{h['hook']}\t{h['kind']}\t{h['chapter']}\t{about}")
    (GEN / "hooks.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (GEN / "order.txt").write_text("\n".join(f"{n}\t{'appendix' if a else 'main'}" for n, a in order) + "\n",
                                   encoding="utf-8")
    known = {h["hook"] for h in all_hooks}
    orphans = sorted(p.stem for p in ANNOT.glob("*.tex") if p.stem not in known)
    if orphans:
        print("annotation files matching no hook:", ", ".join(orphans))
    return all_hooks


# ----------------------------------------------------------------------------
# Numbering table (book number <-> proof document number)
# ----------------------------------------------------------------------------

def proof_numbers() -> dict[str, tuple[str, str, str]]:
    """Static numbering of labeled statements in NORMAL_CR64_PROOF_KO: label -> (number, env, title)."""
    _, body = proof_parts()
    result: dict[str, tuple[str, str, str]] = {}
    chapter_no = 0
    appendix_no = 0
    in_appendix = False
    counter = 0
    env = None
    env_title = ""
    env_number = ""
    for line in body.split("\n"):
        s = line.strip()
        if s == "\\appendix":
            in_appendix = True
            continue
        if line.startswith("\\chapter"):
            if in_appendix:
                appendix_no += 1
                chap = chr(ord("A") + appendix_no - 1)
            else:
                chapter_no += 1
                chap = str(chapter_no)
            counter = 0
            current_chap = chap
            continue
        m = re.match(r"\\begin\{(" + "|".join(THEOREM_ENVS) + r")\}(\[(.*?)\])?", s)
        if m:
            counter += 1
            env = m.group(1)
            env_title = m.group(3) or ""
            env_number = f"{current_chap}.{counter}"
        if env:
            lm = re.search(r"\\label\{([^}]+)\}", line)
            if lm and lm.group(1) not in result:
                result[lm.group(1)] = (env_number, env, env_title)
            if f"\\end{{{env}}}" in line:
                env = None
    return result


def book_numbers(aux: Path) -> dict[str, str]:
    text = aux.read_text(encoding="utf-8", errors="replace")
    out = {}
    for m in re.finditer(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", text):
        out[m.group(1)] = m.group(2)
    return out


def write_numbering(aux: Path) -> bool:
    proof = proof_numbers()
    book = book_numbers(aux) if aux.is_file() else {}
    rows = []
    for label, (num, env, title) in proof.items():
        bnum = book.get(label, "?")
        name = env.capitalize()
        # the optional title is TeX source that already compiles in the proof document
        rows.append(f"{name} & {bnum} & {num} & {title}\\\\")
    body = (
        "% GENERATED by scripts/build_cr64_book.py. Do not edit.\n"
        "\\chapter{번호 대응표}\\label{app:numbering}\n"
        "이 책의 증명 장은 \\repo{docs/NORMAL_CR64_PROOF_KO.pdf}의 본문을 그대로 싣는다. 장 번호만 다르고 "
        "장 안의 번호는 같다. 아래 표는 증명 문서의 모든 numbered statement에 대해 두 문서의 번호를 나란히 적는다.\n\n"
        "\\begin{center}\\small\n"
        "\\begin{longtable}{l l l L{0.50\\linewidth}}\\toprule\n"
        "종류 & 이 책 & 증명 문서 & 이름\\\\\\midrule\\endhead\n"
        + "\n".join(rows) +
        "\n\\bottomrule\n\\end{longtable}\n\\end{center}\n"
    )
    path = GEN / "numbering.tex"
    old = path.read_text(encoding="utf-8") if path.is_file() else ""
    path.write_text(body, encoding="utf-8")
    return old != body


# ----------------------------------------------------------------------------
# Building
# ----------------------------------------------------------------------------

def summarize(log: Path) -> dict:
    text = log.read_text(encoding="utf-8", errors="replace")
    pages = re.findall(r"Output written on .*?\((\d+) pages?", text)
    missing = sorted(set(re.findall(r"Missing character: There is no (.+?) in font", text)))
    undefined = sorted(set(re.findall(r"Reference `([^']+)' on page", text)))
    overfull = [float(v) for v in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide", text)]
    wide = [v for v in overfull if v > 1.0]
    undefined_cs = len(re.findall(r"Undefined control sequence", text))
    return {
        "pages": int(pages[-1]) if pages else None,
        "missing_glyphs": missing,
        "undefined_refs": undefined,
        "overfull_over_1pt": len(wide),
        "worst_overfull_pt": max(wide) if wide else 0.0,
        "undefined_control_sequences": undefined_cs,
        "underfull_hbox": len(re.findall(r"Underfull \\hbox", text)),
    }


def run(source: Path, outdir: Path, keep: bool = False, extra: list[str] | None = None) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    cmd = [compiler(), "--keep-logs", "--outdir", str(outdir), str(source)]
    if keep:
        cmd.insert(1, "--keep-intermediates")
    cmd[1:1] = extra or []
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    log = outdir / (source.stem + ".log")
    info = summarize(log) if log.is_file() else {}
    info["returncode"] = proc.returncode
    if proc.returncode != 0:
        info["error_tail"] = (proc.stdout + proc.stderr).splitlines()[-30:]
    return info


def part_wrapper(parts: list[str], gen: Path) -> str:
    rel = gen.relative_to(DOCS).as_posix()
    inputs = []
    for p in parts:
        p = p.removesuffix(".tex")
        if (BOOKDIR / f"{p}.tex").is_file():
            inputs.append(f"\\input{{cr64_book/{p}.tex}}")
        elif (gen / f"{p}.tex").is_file():
            inputs.append(f"\\input{{{rel}/{p}.tex}}")
        else:
            raise SystemExit(f"no such part: {p} (looked in docs/cr64_book/ and the generated proof chapters)")
    return (
        "\\documentclass[11pt,a4paper,openany]{report}\n"
        "\\def\\EnglishTerms{}\n"
        "\\input{research_report/preamble.tex}\n"
        f"\\input{{{rel}/proof_macros.tex}}\n"
        "\\input{cr64_book/preamble_book.tex}\n"
        "\\begin{document}\n"
        + "\n".join(inputs) + "\n"
        "\\end{document}\n"
    )


# ----------------------------------------------------------------------------
# Draft build: the book as it stands, with empty parts marked as empty
# ----------------------------------------------------------------------------

def is_stub(path: Path) -> bool:
    if not path.is_file():
        return True
    text = path.read_text(encoding="utf-8", errors="replace")
    return "% STUB" in text[:200] or (len(text.encode("utf-8")) < 400 and "작성 중" in text)


def first_chapter_line(text: str) -> str | None:
    for line in text.split("\n"):
        if line.startswith("\\chapter"):
            # Repair a stub whose title was cut at its colon into the label:
            # \chapter{A}\label{ B:b:ch:x}  ->  \chapter{A: B}\label{b:ch:x}
            return re.sub(r"^\\chapter\{([^{}]*)\}\\label\{([^{}]*?):(b:[^{}]+)\}",
                          r"\\chapter{\1:\2}\\label{\3}", line)
    return None


def chapter_title(line: str) -> str:
    """The argument of \\chapter{...} (brace-balanced)."""
    start = line.index("{") + 1
    depth, i = 1, start
    while depth and i < len(line):
        depth += {"{": 1, "}": -1}.get(line[i], 0)
        i += 1
    return line[start:i - 1]


DRAFT_MACROS = r"""% GENERATED by scripts/build_cr64_book.py --draft. Do not edit.
\newcommand{\EmptyAnnot}[1]{\par\smallskip\noindent{\small\color{gray}[해설 비어 있음: \texttt{\detokenize{#1}}]}\par\smallskip}
\newcommand{\EmptyChapter}{\begin{annot}[비어 있음]이 장은 아직 비어 있다. 집필 중이며, 다음 초안 빌드에 들어간다.\end{annot}}
"""


def draft_build() -> int:
    import datetime

    hooks = generate(draft=True)
    main = MAIN.read_text(encoding="utf-8")
    by_chapter: dict[str, list[dict]] = {}
    for h in hooks:
        by_chapter.setdefault(key_of(h["chapter"]), []).append(h)

    rows = []
    replaced = main
    n_bg = n_bg_done = 0
    for m in re.finditer(r"^\\(part)\{(.*)\}[ \t]*$|^\\input\{(cr64_book/[^}]+)\.tex\}[ \t]*$", main, flags=re.M):
        if m.group(1):
            rows.append(f"\\multicolumn{{4}}{{l}}{{\\textbf{{{m.group(2)}}}}}\\\\")
            continue
        rel = m.group(3)
        name = rel.split("/")[-1]
        path = DOCS / f"{rel}.tex"
        if rel.startswith("cr64_book/gen/"):
            if name in ("proof_macros", "numbering"):
                if name == "numbering":
                    rows.append("\\ref{app:numbering} & 번호 대응표 & 자동 생성 & \\\\")
                continue
            text = path.read_text(encoding="utf-8") if path.is_file() else ""
            line = first_chapter_line(text)
            label = re.search(r"\\label\{([^}]+)\}", line).group(1) if line else name
            hs = [h for h in by_chapter.get(name, []) if marked_in_draft(h["kind"])]
            filled = sum(1 for h in hs if (ANNOT / f"{h['hook']}.tex").is_file())
            other = sum(1 for h in by_chapter.get(name, [])
                        if not marked_in_draft(h["kind"]) and (ANNOT / f"{h['hook']}.tex").is_file())
            note = f"해설 {filled}/{len(hs)}" + (f" (+{other})" if other else "")
            rows.append(f"\\ref{{{label}}} & {chapter_title(line) if line else name} & 증명 본문 & {note}\\\\")
            continue
        if name in ("preamble_book",):
            continue
        if name == "abstract":
            status = "비어 있음" if is_stub(path) else "작성됨"
            rows.append(f" & 초록 & {status} & \\\\")
            if is_stub(path):
                stub = GEN / "stub_abstract.tex"
                stub.write_text("\\begin{abstract}\n\\EmptyChapter\n\\end{abstract}\n", encoding="utf-8")
                replaced = replaced.replace(f"\\input{{{rel}.tex}}", "\\input{cr64_book/gen/stub_abstract.tex}")
            continue
        text = path.read_text(encoding="utf-8") if path.is_file() else ""
        line = first_chapter_line(text) or f"\\chapter{{{name}}}"
        label_m = re.search(r"\\label\{([^}]+)\}", line)
        ref = f"\\ref{{{label_m.group(1)}}}" if label_m else ""
        is_bg = name.startswith("b")
        if is_stub(path):
            status = "비어 있음"
            stub = GEN / f"stub_{name}.tex"
            stub.write_text(line + "\n\\EmptyChapter\n", encoding="utf-8")
            replaced = replaced.replace(f"\\input{{{rel}.tex}}", f"\\input{{cr64_book/gen/stub_{name}.tex}}")
        else:
            status = f"작성됨({text.count(chr(10))}줄)"
            n_bg_done += is_bg
        n_bg += is_bg
        rows.append(f"{ref} & {chapter_title(line)} & {status} & \\\\")

    filled_all = sum(1 for h in hooks if marked_in_draft(h["kind"]) and (ANNOT / f"{h['hook']}.tex").is_file())
    total_all = sum(1 for h in hooks if marked_in_draft(h["kind"]))
    sols = sorted(p.stem for p in BOOKDIR.glob("sol_*.tex"))
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    status = (
        "% GENERATED by scripts/build_cr64_book.py --draft. Do not edit.\n"
        "\\chapter*{집필 현황(초안)}\\addcontentsline{toc}{chapter}{집필 현황(초안)}\n"
        f"이 PDF는 집필 중인 초안이다({now} 기준). 아직 쓰지 않은 장은 ``비어 있음'' 상자로, "
        "아직 쓰지 않은 해설은 회색의 ``[해설 비어 있음: \\ldots{}]'' 줄로 표시했다. "
        "증명 본문(``증명 본문''으로 표시한 장)은 이미 완성된 \\repo{docs/NORMAL_CR64_PROOF_KO.pdf}의 본문 그대로이다.\n\n"
        f"Background 장 {n_bg_done}/{n_bg}개 작성, 증명 장의 해설 {filled_all}/{total_all}곳 작성"
        f"(장 도입, statement, 증명 뒤의 자리 기준), exercise 해답 파일 {len(sols)}개.\n\n"
        "\\begin{center}\\small\n"
        "\\begin{longtable}{l L{0.52\\linewidth} l l}\\toprule\n"
        "장 & 제목 & 상태 & 해설\\\\\\midrule\\endhead\n"
        + "\n".join(rows) +
        "\n\\bottomrule\n\\end{longtable}\n\\end{center}\n"
    )
    (GEN / "draft_status.tex").write_text(status, encoding="utf-8")
    (GEN / "draft_macros.tex").write_text(DRAFT_MACROS, encoding="utf-8")

    replaced = replaced.replace("\\input{cr64_book/preamble_book.tex}",
                                "\\input{cr64_book/preamble_book.tex}\n\\input{cr64_book/gen/draft_macros.tex}", 1)
    replaced = replaced.replace("\\tableofcontents",
                                "\\tableofcontents\n\\input{cr64_book/gen/draft_status.tex}", 1)
    replaced = replaced.replace("\\date{", "\\date{초안, " + now + "\\\\ ", 1)
    source = DOCS / "_book_draft.tex"
    source.write_text(replaced, encoding="utf-8")
    outdir = BUILD / "draft"
    aux = outdir / (source.stem + ".aux")
    write_numbering(aux)
    try:
        info = run(source, outdir, keep=True, extra=["-Z", "continue-on-errors"])
        if write_numbering(aux):
            print("numbering table changed; building again")
            info = run(source, outdir, keep=True, extra=["-Z", "continue-on-errors"])
    finally:
        source.unlink(missing_ok=True)
    pdf = outdir / (source.stem + ".pdf")
    if pdf.is_file():
        target = DOCS / (MAIN.stem + ".pdf")
        try:
            shutil.copyfile(pdf, target)
        except PermissionError:
            target = DOCS / (MAIN.stem + "_draft.pdf")
            shutil.copyfile(pdf, target)
        info["pdf"] = str(target)
    info["background_written"] = f"{n_bg_done}/{n_bg}"
    info["annotations_written"] = f"{filled_all}/{total_all}"
    report(info)
    return 0 if pdf.is_file() else 1


def report(info: dict) -> None:
    for key, value in info.items():
        if key == "error_tail":
            print("error_tail:")
            for line in value:
                print("  " + line)
        else:
            print(f"{key}: {value}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gen-only", action="store_true")
    parser.add_argument("--parts", help="comma-separated chapter files, e.g. b09_ball,ch-ballsound")
    parser.add_argument("--draft", action="store_true",
                        help="build the book as it stands: empty chapters and annotations are marked, "
                             "errors do not stop the build")
    args = parser.parse_args()

    if args.draft:
        return draft_build()

    if args.parts:
        # A partial build generates its own copy of the proof chapters, so several
        # partial builds can run at the same time without touching docs/cr64_book/gen/.
        parts = [p.strip() for p in args.parts.split(",") if p.strip()]
        name = "_".join(p.replace("-", "") for p in parts)[:60]
        gen = BOOKDIR / "gen_parts" / name
        hooks = generate(gen)
        filled = sum(1 for h in hooks if (ANNOT / (h['hook'] + '.tex')).is_file())
        print(f"{len(hooks)} hooks, {filled} filled")
        outdir = BUILD / "parts" / name
        source = DOCS / f"_bookpart_{name}.tex"
        source.write_text(part_wrapper(parts, gen), encoding="utf-8")
        try:
            info = run(source, outdir)
        finally:
            source.unlink(missing_ok=True)
            shutil.rmtree(gen, ignore_errors=True)
        info["pdf"] = str(outdir / f"{source.stem}.pdf")
        report(info)
        return 0 if info["returncode"] == 0 else 1

    hooks = generate()
    print(f"generated {len(list(GEN.glob('*.tex')))} files, {len(hooks)} hooks "
          f"({sum(1 for h in hooks if (ANNOT / (h['hook'] + '.tex')).is_file())} filled)")
    if args.gen_only:
        return 0

    outdir = BUILD / "full"
    write_numbering(outdir / (MAIN.stem + ".aux"))  # from the previous build's aux, if any
    info = run(MAIN, outdir, keep=True)
    if info["returncode"] == 0 and write_numbering(outdir / (MAIN.stem + ".aux")):
        print("numbering table changed; building again")
        info = run(MAIN, outdir, keep=True)
    pdf = outdir / (MAIN.stem + ".pdf")
    if info["returncode"] == 0 and pdf.is_file():
        shutil.copyfile(pdf, DOCS / pdf.name)
        info["pdf"] = str(DOCS / pdf.name)
    report(info)
    return 0 if info["returncode"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
