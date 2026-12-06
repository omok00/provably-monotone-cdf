"""Typeset the central fast-path proof and require embedded fonts."""
from pathlib import Path
import hashlib,json,os,shutil,subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz
ROOT=Path(__file__).resolve().parents[1]

def main():
    source=ROOT/'docs/NORMAL_CENTRAL_FAST.tex';build=ROOT/'build/latex/normal-central-fast'
    build.mkdir(parents=True,exist_ok=True)
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    report=ROOT/'results/2026-11-09/normal-central-fast.json';data=json.loads(report.read_text())
    for p,h in data['source_sha256'].items():assert sha(ROOT/p)==h,p
    constants=ROOT/'results/2026-11-09/normal-central-constants.json';cert=json.loads(constants.read_text())
    assert cert['header_sha256']==sha(ROOT/'src/normal_central_constants.hpp')
    standalone_path=ROOT/'results/2026-11-09/normal-central-standalone.json'
    standalone=json.loads(standalone_path.read_text())
    assert not standalone['links_mpfr_or_gmp'] and not standalone['links_core_math']
    for name,h in standalone['source_sha256'].items():assert sha(ROOT/name)==h,name
    env=os.environ.copy();fontconfig=ET.Element('fontconfig')
    ET.SubElement(fontconfig,'dir').text='C:/Windows/Fonts'
    ET.SubElement(fontconfig,'cachedir').text=(build/'font-cache').as_posix()
    ET.ElementTree(fontconfig).write(build/'fonts.conf',encoding='utf-8',xml_declaration=True)
    env['FONTCONFIG_FILE']=str(build/'fonts.conf')
    compiler=ROOT/'build/tools/tectonic/tectonic.exe'
    run=subprocess.run([str(compiler),'--keep-logs','--outdir',str(build),str(source)],cwd=ROOT,
        env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    (build/'compiler-output.txt').write_text(run.stdout+run.stderr,encoding='utf-8')
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    log=(build/'NORMAL_CENTRAL_FAST.log').read_text(encoding='utf-8',errors='replace')
    bad=[line for line in log.splitlines() if any(x in line for x in
        ['Missing character:','Undefined control sequence','Overfull \\hbox','Overfull \\vbox','undefined references'])]
    if bad:raise RuntimeError('\n'.join(bad))
    path=build/'NORMAL_CENTRAL_FAST.pdf';pdf=fitz.open(path);fonts={}
    for i,page in enumerate(pdf):
        for f in page.get_fonts(full=True):
            fonts[f[0]]={'name':f[3],'embedded_bytes':len(pdf.extract_font(f[0])[3])}
        page.get_pixmap(matrix=fitz.Matrix(1.1,1.1)).save(str(build/f'page-{i+1}.png'))
    assert all(f['embedded_bytes'] for f in fonts.values())
    assert '\ufffd' not in '\n'.join(page.get_text() for page in pdf)
    target=source.with_suffix('.pdf');shutil.copy2(path,target)
    out={'pages':len(pdf),'all_fonts_embedded':True,'fonts':list(fonts.values()),
         'source_sha256':sha(source),'pdf_sha256':sha(target),'constants_certificate_sha256':sha(constants),
         'numerical_regression_sha256':sha(report),'lean_verified':False,'global_totality_proved':False}
    out['standalone_validation_sha256']=sha(standalone_path)
    (ROOT/'results/2026-11-09/normal-central-proof-validation.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print('Validated',len(pdf),'pages and',len(fonts),'embedded fonts; all-input totality remains incomplete.')

if __name__=='__main__':main()
