"""Typeset the closing proof only after complete numerical certification.

The template test stays in build/ and explicitly makes no totality claim.
"""
from pathlib import Path
import hashlib,json,os,shutil,subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz

ROOT=Path(__file__).resolve().parents[1]

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def escaped(value):
    chars={'\\':r'\textbackslash{}','_':r'\_','%':r'\%','&':r'\&',
           '#':r'\#','{':r'\{','}':r'\}','$':r'\$','~':r'\textasciitilde{}','^':r'\textasciicircum{}'}
    return ''.join(chars.get(c,c) for c in str(value))

def fingerprint(value):
    assert len(value)==64 and all(c in '0123456789abcdef' for c in value)
    return r'\texttt{'+r'\allowbreak{}'.join(value[i:i+8] for i in range(0,64,8))+'}'

def render_completion(coverage,status,folder,*,production):
    if production:
        assert coverage['domain_coverage_complete']
        assert coverage['complete_jobs']==coverage['required_jobs']==120
        assert coverage['certifying_source_builds_only']
        assert status['all_input_successful_totality_proved_under_contracts']
        assert not status['cpp_end_to_end_formally_verified']
    folder.mkdir(parents=True,exist_ok=True)
    count=coverage['complete_jobs'];point_count=status['hard_point_count']
    notice=(r'\textbf{Complete certificate under the explicit contracts below.}' if production else
            r'{\color{red}\textbf{TEMPLATE TEST ONLY. The coverage is incomplete; no all-input guarantee is asserted.}}')
    title='Correctly Rounded Binary64 Standard Normal CDF'
    text=r'''\documentclass[11pt,a4paper]{article}
\usepackage[margin=24mm]{geometry}
\usepackage{fontspec,amsmath,amssymb,amsthm,booktabs,xurl,xcolor}
\setmainfont{Times New Roman}
\setmonofont{Consolas}[Scale=MatchLowercase]
\usepackage[unicode,colorlinks=true,urlcolor=blue!45!black]{hyperref}
\newtheorem{theorem}{Theorem}
\newcommand{\RN}{\operatorname{RN}_{64}}
\newcommand{\erfc}{\operatorname{erfc}}
\setlength{\parskip}{4pt}
\setlength{\emergencystretch}{2em}
\title{Correctly Rounded Binary64 Standard Normal CDF\\\large Closing certificate and scope of verification}
\author{Yudam Lee}
\date{Certificate associated with the 2026-11-03 campaign}
\begin{document}\maketitle
''' + notice + r'''

\section*{Function, rounding, and execution contracts}
Let $F(x)=\Phi(x)$ be the exact standard normal CDF and let
$\phi(x)=e^{-x^2/2}/\sqrt{2\pi}$.
$\RN$ denotes binary64 rounding to nearest, with ties to even and gradual
underflow. The claim concerns every non-NaN binary64 input, including both
zeros and infinities. NaNs return a quiet NaN; preservation of NaN payloads,
other rounding modes, and exception flags is outside this claim.

The caller must establish the documented floating-point environment with
\texttt{check\_fp\_environment()} and keep it unchanged. MPFR's exponent range
must include $[-4096,4096]$ and remain unchanged during an evaluation.
The proof uses MPFR's specified directed-rounding contracts, exact integer
arithmetic, and the reviewed correspondence between the pinned search source
and the SLZ/Hensel mathematical algorithm. These are explicit external
contracts, not newly proved properties of MPFR, GMP, the C++ compiler, or
machine code. External resource failures are excluded from numerical totality.

\section*{The finite certificate}
The active domain is
\[
 A=\{x\in\mathbb F_{64}:-40<x<9,\ |x|>2^{-55}\}.
\]
The partition checker accounts for all $2^{64}$ input bit patterns when $A$,
the shortcuts, infinities, and NaNs are combined. Let $D$ be the two directly
certified tails $x\ge7.5$ and $x\le-38.25$.
The tail table has 4,498 constant intervals and 8,996 retained endpoint witnesses.
Each witness is checked by exact rational rounding-cell inequalities and a
separate 512-bit enclosure calculation. Monotonicity of $F$ and $\RN$ extends
equal endpoint outputs to every interior input.

For $0<F<1$, define
\[
 g(F)=\max\{2^{-1074},2^{\lfloor\log_2 F\rfloor-52}\},\qquad
 \rho(x)=\min_{b\in\mathcal M}|F(x)-b|,
\]
where $\mathcal M$ contains the exact midpoints of adjacent binary64 values
in $[0,1]$, including the midpoint between zero and the least subnormal.
The finite hard set is $H_{180}=\{x\in A:\rho(x)\le2^{-180}g(F(x))\}$.

The accepted source builds search $H_{180}$ using directed Taylor error bounds,
exactly verified integer-combination rows, the full coefficient norm test,
and Hensel lifting with an invertible Jacobian. An exact interval-tree audit
checks all accepted leaves, commands, process outcomes, and log hashes.
Skipped or timed-out cells provide no coverage evidence.
Under the source-model contract stated above, this establishes
$H_{180}\setminus D\subseteq\operatorname{keys}(C)$.
Every stored $C[x]$ is independently certified by a real enclosure whose two
endpoints lie in the same exact binary64 rounding cell. If any such value
remains unresolved, this completion certificate must not be issued.

\begin{center}\begin{tabular}{lr}\toprule
Certificate item & Observed value\\\midrule
Completed source-pinned input regions & '''+f'{count}/120'+r'''\\
Covered active binary64 inputs & '''+f"{coverage['unique_certified_or_searched_inputs']:,}"+r'''\\
Required active binary64 inputs & '''+f"{coverage['required_active_inputs']:,}"+r'''\\
Individually certified hard-list entries & '''+str(point_count)+r'''\\
Runtime interval precision & 256 bits\\
Offline search precision & 384 bits\\
Lean auxiliary theorems & '''+str(status['lean_auxiliary_theorems'])+r'''\\\bottomrule
\end{tabular}\end{center}

\section*{Uniform width and successful numerical termination}
At precision $p\ge128$, use directed enclosures for $1/\sqrt2$, the product
$-x/\sqrt2$, $\erfc$, and division by two. They produce $L\le F(x)\le U$.
Put $\epsilon=2^{1-p}$. On $A$, the transformed exact normal arguments satisfy
$|y_i-x|\le120\epsilon$ and lie in $[-41,41]$. Mills' inequalities give
$0<\phi(t)/F(t)<42$ on that interval. Thus
\[
 (1-\epsilon)e^{-5040\epsilon}F(x)\le L\le F(x)\le U
 \le(1+\epsilon)e^{5040\epsilon}F(x).
\]
Using $e^{-a}\ge1-a$ and $e^a\le1+2a$ for $0\le a\le1/2$ gives
\[
 U-L\le(15122\epsilon+5040\epsilon^2)F(x)
       <2^{14}\epsilon F(x).
\]
Since $F/g(F)<2^{53}$, including subnormal outputs,
\[
 \frac{U-L}{g(F(x))}<2^{68-p}=2^{-188}\quad(p=256).
\]
The detailed range, Taylor, modular lifting, and width arguments are in the
frozen theory document identified below; they are not inferred from sampling.

\begin{theorem}
When the complete finite certificate and the stated execution and library
contracts hold, the generated \texttt{normal\_cdf\_rn} returns
$\RN(\Phi(x))$ after finitely many operations for every non-NaN binary64 input.
Its returned values are monotone nondecreasing in the input.
\end{theorem}
\begin{proof}
The implementation first handles the certified tail table. Analytic shortcuts
return zero for $x\le-40$, one for $x\ge9$, and $1/2$ for $|x|\le2^{-55}$;
the density bound and Mills' inequalities put the exact values strictly
inside those rounding cells. These steps also handle infinities and zeros.

On an entry of $C$, the individually certified value is returned.
Otherwise an active input outside $D$ is not in $H_{180}$ by completeness.
Hence $\rho(x)>2^{-180}g(F(x))>U-L$.
The interval $[L,U]$ contains no rounding midpoint, so
$\RN(L)=\RN(U)=\RN(F(x))$.
The final path uses one fixed 256-bit interval calculation; its endpoint
test therefore cannot exhaust a precision budget under these hypotheses.
The lookup tables are finite, so the algorithm does not require an unbounded
Ziv loop or an unproved irrationality assertion about normal probabilities.
Finally, both $F$ and nearest rounding are monotone nondecreasing, proving
the ordering property for all non-NaN inputs.
\end{proof}

\section*{Reproducible bindings and verification limits}
The coverage snapshot is a union of accepted proof-producing leaves and
direct constant-interval witnesses. It is not the count of randomly tested
inputs. Lean checks the listed auxiliary mathematical theorems, including
integer row evaluation, coefficient norm bounds, divisibility, bounded
modular projections, interval splitting, and monotone rounding. It does not
verify the complete C++ search, the MPFR implementation, or the compiler.
The numerical success claim is conditional on the explicitly listed contracts.
'''
    econ=status.get('economization_search_proofs',[])
    if econ:
        text+=r'''The accepted economized cells additionally use the frozen
\texttt{NORMAL\_ECONOMIZED\_SEARCH.pdf}: its error budget includes the
twelfth-order Taylor remainder, both discarded Chebyshev terms and exact
coefficient-conversion errors. Three additional Lean lemmas check the
Chebyshev and conversion bounds. These source-model obligations supplement
the original search proof; they do not change the runtime width theorem.
'''
    text+=r'\begin{description}'+'\n'
    hashes=[('Coverage snapshot',status['coverage_sha256']),
        ('Individual point certificates',status['point_certificates_sha256']),
        ('Generated runtime header',status['header_sha256']),
        ('Frozen detailed theory PDF',status['theory_pdf_sha256']),
        ('Frozen detailed theory source',status['theory_source_sha256'])]
    for entry in econ:hashes.append(('Frozen economized-search theory PDF',entry['pdf_sha256']))
    for label,value in hashes:text+=r'\item['+escaped(label)+'] '+fingerprint(value)+'\n'
    text+=r'\end{description}'+'\n'+r'\end{document}'+'\n'
    source=folder/'NORMAL_TOTALITY_COMPLETE.tex';source.write_text(text,encoding='utf-8')
    compiler=ROOT/'build/tools/tectonic/tectonic.exe';assert compiler.is_file()
    env=os.environ.copy()
    if os.name=='nt':
        config=ET.Element('fontconfig');ET.SubElement(config,'dir').text='C:/Windows/Fonts'
        ET.SubElement(config,'cachedir').text=(folder/'font-cache').as_posix()
        ET.ElementTree(config).write(folder/'fonts.conf',encoding='utf-8',xml_declaration=True)
        env['FONTCONFIG_FILE']=str(folder/'fonts.conf')
    r=subprocess.run([str(compiler),'--keep-logs','--outdir',str(folder),str(source)],
        cwd=ROOT,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    (folder/'compiler-output.txt').write_text(r.stdout+r.stderr,encoding='utf-8')
    if r.returncode:raise RuntimeError(r.stdout+r.stderr)
    log=source.with_suffix('.log').read_text(encoding='utf-8',errors='replace')
    forbidden=['Missing character:','Undefined control sequence','undefined references',
               'Overfull \\hbox','Overfull \\vbox']
    assert not any(term in log for term in forbidden),log
    pdf=source.with_suffix('.pdf')
    with fitz.open(pdf) as doc:
        fonts={}
        for page in doc:
            for f in page.get_fonts(full=True):
                name,ext,kind,data=doc.extract_font(f[0]);fonts[f[0]]={'name':name,'bytes':len(data)}
        assert fonts and all(f['bytes'] for f in fonts.values())
        extracted='\n'.join(page.get_text() for page in doc)
        assert '\ufffd' not in extracted and title in extracted
        if not production:assert 'TEMPLATE TEST ONLY' in extracted
        for i,page in enumerate(doc):page.get_pixmap().save(folder/f'page-{i+1:02d}.png')
        pages=len(doc)
    return {'source':source.relative_to(ROOT).as_posix(),'pdf':pdf.relative_to(ROOT).as_posix(),
        'source_sha256':sha(source),'pdf_sha256':sha(pdf),'pages':pages,'fonts':list(fonts.values()),
        'all_fonts_embedded':True,'missing_glyphs':False,'overfull_boxes':False,
        'all_input_successful_totality_claimed_under_contracts':production}
