"""Publish the search-refinement proof only with checked evidence and fonts."""
from pathlib import Path
import json,os,shutil,subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    evidence=['results/2026-11-10/lazy-row-lean.json',
              'results/2026-11-10/lazy-search-validation.json',
              'results/2026-11-10/completed-point-return/validation.json']
    records=[]
    for name in evidence:
        data=json.loads((ROOT/name).read_text());records.append(data)
        for file,h in data['source_sha256'].items():assert search.sha(ROOT/file)==h,file
    assert records[0]['kernel_check_passed'] and records[0]['theorem_count']==7
    assert len(records[1]['checks'])==14 and len(records[1]['additional_safety_checks'])==21
    digest,_=search.verify_build(ROOT/'build/bacsel-selected-raw-0_999-safe-project1-lazy-window-complete')
    assert digest==records[1]['build_manifest_sha256']
    assert records[2]['original_false_failure_reproduced'] and records[2]['fixed_builds_match_direct_2048_inputs']
    source=ROOT/'docs/NORMAL_SEARCH_REFINEMENTS.tex'
    build=ROOT/'build/latex/normal-search-refinements';build.mkdir(parents=True,exist_ok=True)
    config=ET.Element('fontconfig');ET.SubElement(config,'dir').text='C:/Windows/Fonts'
    ET.SubElement(config,'cachedir').text=(build/'font-cache').as_posix()
    ET.ElementTree(config).write(build/'fonts.conf',encoding='utf-8',xml_declaration=True)
    env=os.environ.copy();env['FONTCONFIG_FILE']=str(build/'fonts.conf')
    compiler=ROOT/'build/tools/tectonic/tectonic.exe'
    run=subprocess.run([str(compiler),'--keep-logs','--outdir',str(build),str(source)],cwd=ROOT,
                       env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    (build/'compiler-output.txt').write_text(run.stdout+run.stderr,encoding='utf-8')
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    log=(build/'NORMAL_SEARCH_REFINEMENTS.log').read_text(encoding='utf-8',errors='replace')
    bad=[line for line in log.splitlines() if any(s in line for s in
         ['Missing character:','Undefined control sequence','Overfull \\hbox','Overfull \\vbox','undefined references'])]
    assert not bad,'\n'.join(bad)
    pdf=fitz.open(build/'NORMAL_SEARCH_REFINEMENTS.pdf');fonts={}
    for i,page in enumerate(pdf):
        for font in page.get_fonts(full=True):
            fonts[font[0]]={'name':font[3],'embedded_bytes':len(pdf.extract_font(font[0])[3])}
        page.get_pixmap(matrix=fitz.Matrix(1.15,1.15)).save(str(build/f'page-{i+1}.png'))
    assert all(v['embedded_bytes'] for v in fonts.values())
    assert '\ufffd' not in ''.join(page.get_text() for page in pdf)
    target=source.with_suffix('.pdf');shutil.copy2(build/target.name,target)
    result={'pages':len(pdf),'all_fonts_embedded':True,'fonts':list(fonts.values()),
            'source_sha256':search.sha(source),'pdf_sha256':search.sha(target),
            'evidence_sha256':{name:search.sha(ROOT/name) for name in evidence},
            'cpp_source_refinement_verified':False,'all_input_successful_totality_proved':False}
    search.atomic_json(ROOT/'results/2026-11-10/search-refinement-proof-validation.json',result)
    print('Validated',len(pdf),'pages and',len(fonts),'embedded fonts; global search remains incomplete.')

if __name__=='__main__':main()
