"""Bind the deployed economized search model, validation, Lean facts and fonts."""
from pathlib import Path
import json,os,re,shutil,subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    report=ROOT/'results/2026-11-11/economized-cached-search-validation.json'
    validation=json.loads(report.read_text())
    assert len(validation['checks'])==14 and len(validation['additional_safety_checks'])==21
    assert validation['independent_residual_regressions']['point_checks']==459
    assert sum(row['cases'] for row in validation['cached_recurrence_equivalence'])==324
    lean=ROOT/'results/2026-11-11/economization-lean.json';ld=json.loads(lean.read_text())
    assert ld['kernel_check_passed'] and ld['theorem_count']==3 and ld['no_admitted_proofs']
    for data in (validation,ld):
        for name,h in data['source_sha256'].items():assert search.sha(ROOT/name)==h,name
    digest,manifest=search.verify_build(ROOT/'build/bacsel-economized-cached-d9')
    assert validation['build_manifest_sha256']==digest
    prev,cur=[1],[0,1];chebyshev={1:cur}
    for n in range(2,12):
        nxt=[0]*(n+1)
        for j,c in enumerate(cur):nxt[j+1]+=2*c
        for j,c in enumerate(prev):nxt[j]-=c
        prev,cur=cur,nxt;chebyshev[n]=cur
    header=(ROOT/'research/bacsel_normal/normal_economized.hpp').read_text()
    for n in (10,11):
        values=[int(v) for v in re.search(r'chebyshev'+str(n)+r'\[12\]=\{([^}]*)\}',header)[1].split(',')]
        assert values==chebyshev[n]+[0]*(11-n)
    source=ROOT/'docs/NORMAL_ECONOMIZED_SEARCH.tex'
    build=ROOT/'build/latex/normal-economized-search';build.mkdir(parents=True,exist_ok=True)
    config=ET.Element('fontconfig');ET.SubElement(config,'dir').text='C:/Windows/Fonts'
    ET.SubElement(config,'cachedir').text=(build/'font-cache').as_posix()
    ET.ElementTree(config).write(build/'fonts.conf',encoding='utf-8',xml_declaration=True)
    env=os.environ.copy();env['FONTCONFIG_FILE']=str(build/'fonts.conf')
    run=subprocess.run([str(ROOT/'build/tools/tectonic/tectonic.exe'),'--keep-logs','--outdir',str(build),str(source)],
        cwd=ROOT,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    (build/'compiler-output.txt').write_text(run.stdout+run.stderr,encoding='utf-8')
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    log=(build/'NORMAL_ECONOMIZED_SEARCH.log').read_text(encoding='utf-8',errors='replace')
    bad=[line for line in log.splitlines() if any(s in line for s in
        ['Missing character:','Undefined control sequence','Overfull \\hbox','Overfull \\vbox','undefined references'])]
    assert not bad,'\n'.join(bad)
    doc=fitz.open(build/'NORMAL_ECONOMIZED_SEARCH.pdf');fonts={}
    for i,page in enumerate(doc):
        for f in page.get_fonts(full=True):fonts[f[0]]={'name':f[3],'embedded_bytes':len(doc.extract_font(f[0])[3])}
        page.get_pixmap(matrix=fitz.Matrix(1.1,1.1)).save(str(build/f'page-{i+1}.png'))
    assert all(row['embedded_bytes'] for row in fonts.values())
    assert '\ufffd' not in ''.join(page.get_text() for page in doc)
    pdf=source.with_suffix('.pdf');shutil.copy2(build/pdf.name,pdf)
    sources=[source,pdf,Path(__file__).resolve()]
    result={'pages':len(doc),'all_fonts_embedded':True,'fonts':list(fonts.values()),
        'source_sha256':{p.relative_to(ROOT).as_posix():search.sha(p) for p in sources},
        'evidence_sha256':{p.relative_to(ROOT).as_posix():search.sha(p) for p in [report,lean]},
        'native_build_manifest_sha256':digest,'chebyshev_constants_exactly_verified':True,
        'uniform_error_model_checked_under_contracts':True,'cpp_end_to_end_formally_verified':False,
        'global_totality_proved':False}
    search.atomic_json(ROOT/'results/2026-11-11/economized-search-proof-validation.json',result)
    print('Bound the native model, constants, numerical/Lean evidence and',len(doc),'pages with',len(fonts),'embedded fonts.')

if __name__=='__main__':main()
