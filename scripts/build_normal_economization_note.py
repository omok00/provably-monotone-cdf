"""Typeset the economization pilot note and require embedded, renderable fonts."""
from pathlib import Path
import json,os,shutil,subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    report=ROOT/'results/2026-11-10/hard-region-research/economization.json'
    data=json.loads(report.read_text())
    for name,h in data['source_sha256'].items():assert search.sha(ROOT/name)==h,name
    assert all(r['error_bound_reduction_same_cell']>500 and r['larger_cell_bound_over_old_bound']<.53 for r in data['rows'])
    source=ROOT/'docs/NORMAL_ECONOMIZATION.tex';folder=ROOT/'build/latex/normal-economization'
    folder.mkdir(parents=True,exist_ok=True)
    config=ET.Element('fontconfig');ET.SubElement(config,'dir').text='C:/Windows/Fonts'
    ET.SubElement(config,'cachedir').text=(folder/'font-cache').as_posix()
    ET.ElementTree(config).write(folder/'fonts.conf',encoding='utf-8',xml_declaration=True)
    env=os.environ.copy();env['FONTCONFIG_FILE']=str(folder/'fonts.conf')
    run=subprocess.run([str(ROOT/'build/tools/tectonic/tectonic.exe'),'--keep-logs','--outdir',str(folder),str(source)],
        cwd=ROOT,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    (folder/'compiler-output.txt').write_text(run.stdout+run.stderr,encoding='utf-8')
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    log=(folder/'NORMAL_ECONOMIZATION.log').read_text(encoding='utf-8',errors='replace')
    bad=[line for line in log.splitlines() if any(s in line for s in
        ['Missing character:','Undefined control sequence','Overfull \\hbox','Overfull \\vbox','undefined references'])]
    assert not bad,'\n'.join(bad)
    pdf=fitz.open(folder/'NORMAL_ECONOMIZATION.pdf');fonts={}
    for i,page in enumerate(pdf):
        for f in page.get_fonts(full=True):fonts[f[0]]={'name':f[3],'embedded_bytes':len(pdf.extract_font(f[0])[3])}
        page.get_pixmap(matrix=fitz.Matrix(1.1,1.1)).save(str(folder/f'page-{i+1}.png'))
    assert all(f['embedded_bytes'] for f in fonts.values())
    assert '\ufffd' not in ''.join(page.get_text() for page in pdf)
    out=source.with_suffix('.pdf');shutil.copy2(folder/out.name,out)
    search.atomic_json(ROOT/'results/2026-11-10/hard-region-research/proof-validation.json',
        {'pages':len(pdf),'all_fonts_embedded':True,'fonts':list(fonts.values()),
         'source_sha256':search.sha(source),'pdf_sha256':search.sha(out),'pilot_sha256':search.sha(report),
         'slz_speedup_measured':False,'global_totality_proved':False})
    print('Validated',len(pdf),'pages and',len(fonts),'embedded fonts; SLZ speedup remains untested.')

if __name__=='__main__':main()
