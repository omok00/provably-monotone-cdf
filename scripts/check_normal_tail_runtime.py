"""Check generated lookup boundaries, infinities, NaNs and misses."""
from pathlib import Path
import hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    exe=ROOT/'build/test-normal-tail-runtime.exe'
    cmd=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off',
         'research/bacsel_normal/test_tail_runtime.cpp','-lmpfr','-lgmp','-o',str(exe)]
    subprocess.run(cmd,cwd=ROOT,check=True)
    out=subprocess.check_output([str(exe)],cwd=ROOT,text=True)
    paths=['src/normal_tail_table.hpp','research/bacsel_normal/test_tail_runtime.cpp',
           'research/bacsel_normal/normal.h','scripts/check_normal_tail_runtime.py']
    data={'output':out.strip(),'command':cmd,'executable_sha256':sha(exe),
          'source_sha256':{p:sha(ROOT/p) for p in paths},'all_input_successful_totality_proved':False,
          'tail_domains':{'right':'x>=7.5, including positive infinity','left':'x<=-38.25, including negative infinity'},
          'NaN_policy':'not accepted by the range lookup'}
    (ROOT/'results/2026-11-02/normal-tail-runtime.json').write_text(json.dumps(data,indent=2)+'\n');print(out.strip())
if __name__=='__main__':main()
