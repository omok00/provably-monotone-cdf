"""Regress the proved width bound against independent, centered-erf enclosures."""
from pathlib import Path
import hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    exe=ROOT/'build/test-normal-width.exe'
    cmd=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off',
         'research/bacsel_normal/test_width.cpp','-lmpfr','-lgmp','-o',str(exe)]
    subprocess.run(cmd,cwd=ROOT,check=True)
    out=subprocess.check_output([str(exe)],cwd=ROOT,text=True)
    print(out.strip())
    data={'output':out.strip(),'command':cmd,'source_sha256':{p:sha(ROOT/p) for p in
          ['scripts/check_normal_width.py','research/bacsel_normal/test_width.cpp','research/bacsel_normal/normal.h']},
          'executable_sha256':sha(exe),'all_input_successful_totality_proved':False}
    (ROOT/'results/2026-11-02/normal-width-regression.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
