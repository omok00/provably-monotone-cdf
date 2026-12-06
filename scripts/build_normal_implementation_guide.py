"""Typeset a detailed, source-bound explanation without mutating live evidence."""
from pathlib import Path
from fractions import Fraction
from datetime import datetime,timezone
import json,os,re,shutil,subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz
import normal_chunk_search as search
from normal_economization_evidence import validate
from audit_normal_combined import CERTIFYING_VALIDATIONS
ROOT=search.ROOT

def main():
    folder=ROOT/'results/2026-11-11'
    coverage_path=folder/'normal-certifying-economized.json'
    coverage=json.loads(coverage_path.read_text())
    assert coverage['certifying_source_builds_only']
    assert coverage['complete_jobs']==118 and coverage['required_jobs']==120
    digest,manifest=search.verify_build(ROOT/'build/bacsel-economized-cached-d9')
    extra=validate(digest,ROOT/CERTIFYING_VALIDATIONS[digest])
    assert manifest['economized_degree9'] and manifest['cached_taylor_prefixes']
    numerical_path=ROOT/CERTIFYING_VALIDATIONS[digest]
    numerical=json.loads(numerical_path.read_text())
    assert numerical['independent_residual_regressions']['point_checks']==459
    new=[c for c in coverage['chunk_campaigns']
         if c['configuration']['build_manifest_sha256']==digest]
    assert len(new)==3 and sum(c['completed_chunk_leaves'] for c in new)==133
    # Independent exact recurrence and all ten documented coefficient changes.
    prev,cur=[1],[0,1];polys={1:cur}
    for n in range(2,12):
        nxt=[0]*(n+1)
        for j,c in enumerate(cur):nxt[j+1]+=2*c
        for j,c in enumerate(prev):nxt[j]-=c
        prev,cur=cur,nxt;polys[n]=cur
    actual={}
    raw=(ROOT/'research/bacsel_normal/normal_economized.hpp').read_text()
    for n in (10,11):
        src=[int(v) for v in re.search(r'chebyshev'+str(n)+r'\[12\]=\{([^}]*)\}',raw)[1].split(',')]
        assert src==polys[n]+[0]*(11-n)
        actual[n]=[str(-Fraction(c,2**(n-1))) for c in src]
    assert actual[10]==['1/512','0','-25/256','0','25/32','0','-35/16','0','5/2','0','-1','0']
    assert actual[11]==['0','11/1024','0','-55/256','0','77/64','0','-11/4','0','11/4','0','-1']
    assert (4+1)*(9*4+2)//2==95 and (4+1)*(4+2)//2==15

    build=ROOT/'build/latex/normal-implementation-proof-ko'
    build.mkdir(parents=True,exist_ok=True)
    source=ROOT/'docs/NORMAL_IMPLEMENTATION_PROOF_KO.tex'
    reviewed={
      'src/normal_checked.cpp':['bool interval_once(','NormalRoundResult normal_round_checked('],
      'src/normal_checked.hpp':['struct NormalRoundOptions'],
      'research/bacsel_normal/normal_economized.hpp':['inline unsigned long approximation_degree','inline void taylor('],
      'research/bacsel_normal/normal_cached_taylor.hpp':['inline void taylor_original('],
      'research/bacsel_normal/normal.h':['inline void derivative_bound(','inline void add_error(','inline void integer_coefficient('],
      'build/bacsel-economized-cached-d9/taylor.c':['  d = normal_search::approximation_degree(d);'],
      'build/bacsel-economized-cached-d9/bacsel.c':['if (near == 1) mpfr_sub (P[0]','normal_search::add_error(eps','mpfr_ui_div(Mprime, 1, Mprime','mpfr_set_ui_2exp(y2, 1, 64-'],
      'build/bacsel-economized-cached-d9/slz.c':['int dd = (d+3)/2;','Norm1 (ztmp, B_lll[i-1]','res = hensel ('],
      'build/bacsel-economized-cached-d9/hensel.c':['roots_mod_p ('],
      'research/bacsel_normal/selected_lll_lazy_window.cpp':['const int keep='],
      'formal/Economization.lean':['theorem chebyshev_abs_le_one','theorem economized_point_error','theorem polynomial_conversion_error'],
      'scripts/check_economized_search.py':['def main():'],
      'research/bacsel_normal/test_economized_enclosure.cpp':['#define NORMAL_SURVIVAL','void oracle(','bnddiff(eps.v'],
      'research/bacsel_normal/test_cached_coefficients.cpp':['int main('],
      'scripts/audit_normal_combined.py':['def main():'],
      'scripts/normal_economization_evidence.py':['def validate('],
      'scripts/finalize_normal_totality.py':['def finalize('],
    }
    index=[];pins={}
    for name,markers in reviewed.items():
        path=ROOT/name;lines=path.read_text(encoding='utf-8').splitlines()
        hits=[]
        for marker in markers:
            found=[i+1 for i,line in enumerate(lines) if marker in line]
            assert found,(name,marker)
            hits.append({'marker':marker,'line':found[0]})
        index.append({'path':name,'locations':hits});pins[name]=search.sha(path)
    macros={
      'GuideComplete':str(coverage['complete_jobs']),
      'GuideRequired':str(coverage['required_jobs']),
      'GuideActiveInputs':f"{coverage['required_active_inputs']:,}",
      'GuideCoveredInputs':f"{coverage['unique_certified_or_searched_inputs']:,}",
      'GuideCoveragePercent':f"{100*coverage['unique_certified_or_searched_inputs']/coverage['required_active_inputs']:.4f}",
      'GuideNewLeaves':str(sum(c['completed_chunk_leaves'] for c in new)),
    }
    bindings='\n'.join('\\newcommand{\\'+k+'}{'+v+'}' for k,v in macros.items())+'\n'
    entries=[]
    for row in index:
        locations=', '.join(str(h['line']) for h in row['locations'])
        entries.append(r'\item '+r'\src{'+row['path']+'}{'+locations+'}')
    bindings+=r'\newcommand{\GuideCodeIndex}{\begin{itemize}[leftmargin=*]'+'\n'+'\n'.join(entries)+'\n'+r'\end{itemize}}'+'\n'
    binding=build/'NORMAL_IMPLEMENTATION_PROOF_BINDINGS.tex';binding.write_text(bindings,encoding='utf-8')
    for name in ['normal_economized.hpp','normal_cached_taylor.hpp']:
        p=ROOT/'research/bacsel_normal'/name
        assert search.sha(p)==search.sha(ROOT/'build/bacsel-economized-cached-d9'/name)
        shutil.copy2(p,build/name)

    config=ET.Element('fontconfig');ET.SubElement(config,'dir').text='C:/Windows/Fonts'
    ET.SubElement(config,'cachedir').text=(build/'font-cache').as_posix()
    ET.ElementTree(config).write(build/'fonts.conf',encoding='utf-8',xml_declaration=True)
    env=os.environ.copy();env['FONTCONFIG_FILE']=str(build/'fonts.conf')
    local_source=build/source.name;shutil.copy2(source,local_source)
    run=subprocess.run([str(ROOT/'build/tools/tectonic/tectonic.exe'),'--keep-logs','--outdir',str(build),str(local_source)],
        cwd=build,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    (build/'compiler-output.txt').write_text(run.stdout+run.stderr,encoding='utf-8')
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    log=(build/'NORMAL_IMPLEMENTATION_PROOF_KO.log').read_text(encoding='utf-8',errors='replace')
    errors=[line for line in log.splitlines() if any(t in line for t in
        ['Missing character:','Undefined control sequence','Overfull \\hbox','Overfull \\vbox','undefined references'])]
    assert not errors,'\n'.join(errors)
    path=build/'NORMAL_IMPLEMENTATION_PROOF_KO.pdf'
    with fitz.open(path) as doc:
        fonts={}
        for i,page in enumerate(doc):
            for f in page.get_fonts(full=True):fonts[f[0]]={'name':f[3],'embedded_bytes':len(doc.extract_font(f[0])[3])}
            page.get_pixmap(matrix=fitz.Matrix(1.1,1.1)).save(str(build/f'page-{i+1:02d}.png'))
        assert fonts and all(f['embedded_bytes']>0 for f in fonts.values())
        extracted='\n'.join(page.get_text() for page in doc)
        assert '\ufffd' not in extracted
        compact=re.sub(r'\s+','',extracted)
        for needed in ['99.6627','531,315,289,230,525,374','53비트','Hensel','512','1024','4096']:
            assert needed in compact,needed
        pages=len(doc)
    target=source.with_suffix('.pdf');shutil.copy2(path,target)
    for name,h in pins.items():assert search.sha(ROOT/name)==h,'Source changed during rendering: '+name
    evidence=[coverage_path,numerical_path,folder/'economization-lean.json',
       folder/'economized-search-proof-validation.json',folder/'economized-timing-summary.json',
       folder/'research-update-economized.json']
    for p in [source,target,binding,Path(__file__).resolve()]:pins[p.relative_to(ROOT).as_posix()]=search.sha(p)
    report={'client_date':'2026-11-11','built_utc':datetime.now(timezone.utc).isoformat(),
      'pages':pages,'all_fonts_embedded':True,'missing_glyphs':False,'overfull_boxes':False,
      'fonts':list(fonts.values()),'source_sha256':pins,
      'evidence_sha256':{p.relative_to(ROOT).as_posix():search.sha(p) for p in evidence},
      'native_build_manifest_sha256':digest,'verified_economization_evidence':extra,
      'code_index':index,'coefficient_changes_exactly_checked':actual,
      'source_header_listing_copies_identical':True,
      'clarifies_midpoint_shift_and_directed_choice_of_C':True,
      'new_numerical_implementation_or_theorem_claimed':False,
      'new_lean_proofs_added':0,'cpp_end_to_end_formally_verified':False,
      'all_input_successful_totality_proved':False,'visual_page_review_completed':False}
    search.atomic_json(folder/'normal-implementation-proof-guide.json',report)
    print('Built detailed Korean proof guide:',pages,'pages;',len(fonts),'embedded fonts.')
    print('Renderings for review:',build)

if __name__=='__main__':main()
