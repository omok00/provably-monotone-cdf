"""Check the public checked-CDF wrapper without overwriting baseline builds."""
from pathlib import Path
import hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    vendor=['gcc','-O2','-fno-fast-math','-ffp-contract=off','-msse4.1','-mavx','-mfma',
            '-c','vendor/core-math/erfc.c','-o','build/core-erfc-for-tails.o']
    cmd=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off',
         'research/bacsel_normal/test_checked_tails.cpp','src/table.cpp','src/sqrt2_rounding.cpp',
         'src/normal_checked.cpp','build/core-erfc-for-tails.o','-lmpfr','-lgmp','-o','build/test-checked-tails.exe']
    for command in (vendor,cmd):subprocess.run(command,cwd=ROOT,check=True)
    out=subprocess.check_output([str(ROOT/'build/test-checked-tails.exe')],cwd=ROOT,text=True)
    paths=['src/normal_checked_with_tails.hpp','src/normal_tail_table.hpp','src/normal_checked.hpp',
           'src/normal_checked.cpp','src/sqrt2_rounding.cpp','src/table.cpp','vendor/core-math/erfc.c',
           'research/bacsel_normal/test_checked_tails.cpp','scripts/check_normal_tail_integration.py']
    data={'output':out.strip(),'commands':[vendor,cmd],'source_sha256':{p:sha(ROOT/p) for p in paths},
          'all_input_successful_totality_proved':False}
    (ROOT/'results/2026-11-02/normal-tail-integration.json').write_text(json.dumps(data,indent=2)+'\n');print(out.strip())
if __name__=='__main__':main()
