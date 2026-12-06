"""Individual normal-CDF hard-point certificates; never a coverage claim."""
from pathlib import Path
import hashlib,json,struct,subprocess
from certify_normal_tails import exact_hex,rounded_cell_contains
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def build_tool():
    exe=ROOT/'build/normal-point-certificate.exe'
    cmd=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off',
         'research/bacsel_normal/point_certificate.cpp','-lmpfr','-lgmp','-o',str(exe)]
    subprocess.run(cmd,cwd=ROOT,check=True);return exe,cmd
def certify(inputs,output):
    exe,cmd=build_tool()
    raw=sorted({struct.pack('>d',float.fromhex(x)).hex() for x in inputs})
    done=subprocess.run([str(exe)],input='\n'.join(raw)+'\n',capture_output=True,text=True,cwd=ROOT,check=True)
    points=[json.loads(line) for line in done.stdout.splitlines() if line.strip()]
    assert sorted(p['input_bits'] for p in points)==raw
    lines=[]
    for p in points:
        assert rounded_cell_contains(exact_hex(p['lo']),exact_hex(p['hi']),int(p['rounded_bits'],16))
        lines.append(f'{p["input_bits"]} {p["precision"]} {p["lo"]} {p["hi"]}\n')
    verify=subprocess.run([str(exe),'verify'],input=''.join(lines),capture_output=True,text=True,cwd=ROOT,check=True)
    assert verify.stdout.strip()==f'verified_points={len(points)}'
    result={'points':points,'all_individual_values_certified':True,'independent_enclosures_checked':True,
      'global_coverage_claim':False,'commands':[cmd],
      'source_sha256':{n:sha(ROOT/n) for n in ['scripts/certify_normal_points.py',
         'research/bacsel_normal/point_certificate.cpp','research/bacsel_normal/normal.h']}}
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(result,indent=2)+'\n');return result
def main():
    # Regression witnesses, including the known input-conversion counterexample.
    cases=['0x1.910f7e7f3b0c7p-51','-0x1.2c01def3bdd2fp+5','0x1p+0','-0x1p+0']
    path=ROOT/'results/2026-11-03/normal-point-regression.json';data=certify(cases,path)
    by_input={p['input_bits']:p for p in data['points']}
    for x,expected in [(cases[0],'0x1.0000000000003p-1'),(cases[1],'0x1.fffffedd41f8ep-1022')]:
        raw=struct.pack('>d',float.fromhex(x)).hex();want=struct.pack('>d',float.fromhex(expected)).hex()
        assert by_input[raw]['rounded_bits']==want
    print('Certified four points; both stored hard witnesses match expected bits.')
if __name__=='__main__':main()
