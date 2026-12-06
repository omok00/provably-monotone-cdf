"""Build the independent-series proof with checked, embedded PDF fonts."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET
import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'docs/NORMAL_SERIES_CERTIFICATE.tex'
BUILD = ROOT/'build/latex/normal-series'
REPORT = ROOT/'results/2026-11-02/normal-series.json'


def main():
    data=json.loads(REPORT.read_text(encoding='utf-8'))
    for name,digest in data['source_sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest, name
    assert data['input_checks']==259 and not data['all_input_successful_totality_proved']
    BUILD.mkdir(parents=True,exist_ok=True)
    compiler=ROOT/'build/tools/tectonic/tectonic.exe'
    if not compiler.exists():
        compiler=shutil.which('tectonic')
    if not compiler:
        raise RuntimeError('Tectonic not found')
    env=os.environ.copy()
    if os.name=='nt':
        config=ET.Element('fontconfig')
        ET.SubElement(config,'dir').text='C:/Windows/Fonts'
        ET.SubElement(config,'cachedir').text=(BUILD/'font-cache').as_posix()
        ET.ElementTree(config).write(BUILD/'fonts.conf',encoding='utf-8',xml_declaration=True)
        env['FONTCONFIG_FILE']=str(BUILD/'fonts.conf')
    source_hash=hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    done=subprocess.run([str(compiler),'--keep-logs','--outdir',str(BUILD),str(SOURCE)],cwd=ROOT,
                        env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
    output=done.stdout+done.stderr
    (BUILD/'compiler-output.txt').write_text(output,encoding='utf-8')
    if done.returncode:
        print(output)
        raise SystemExit(done.returncode)
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==source_hash
    log=(BUILD/SOURCE.with_suffix('.log').name).read_text(encoding='utf-8',errors='replace')
    forbidden=['Missing character:','Undefined control sequence','undefined references',
               'multiply defined','Overfull \\hbox','Overfull \\vbox']
    bad=[line for line in log.splitlines() if any(s in line for s in forbidden)]
    if bad:
        raise RuntimeError('\n'.join(bad))
    pdf=BUILD/SOURCE.with_suffix('.pdf').name
    with fitz.open(pdf) as doc:
        fonts={}
        for page in doc:
            for font in page.get_fonts(full=True):
                name,ext,kind,payload=doc.extract_font(font[0])
                fonts[font[0]]={'name':name,'extension':ext,'type':kind,'embedded_bytes':len(payload)}
        assert fonts and all(f['embedded_bytes'] for f in fonts.values())
        text='\n'.join(page.get_text() for page in doc)
        assert '\ufffd' not in text and '2048' in text
        (BUILD/'extracted-text.txt').write_text(text,encoding='utf-8')
        for index in sorted({0,len(doc)//2,len(doc)-1}):
            doc[index].get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(BUILD/f'page-{index+1:02d}.png')
        pages=len(doc)
    target=SOURCE.with_suffix('.pdf')
    shutil.copy2(pdf,target)
    validation={'source_sha256':source_hash,'pdf_sha256':hashlib.sha256(target.read_bytes()).hexdigest(),
                'report_sha256':hashlib.sha256(REPORT.read_bytes()).hexdigest(),
                'pages':pages,'fonts':list(fonts.values()),'all_fonts_embedded':True,
                'missing_glyphs':False,'overfull_boxes':False,'lean_verified':False,
                'all_binary64_inputs_successful_totality_proved':False}
    (BUILD/'validation.json').write_text(json.dumps(validation,indent=2)+'\n',encoding='utf-8')
    (REPORT.parent/'normal-series-proof-validation.json').write_text(
        json.dumps(validation,indent=2)+'\n',encoding='utf-8')
    print(f'Validated {pages} pages and {len(fonts)} embedded fonts: {target}')


if __name__=='__main__':
    main()
