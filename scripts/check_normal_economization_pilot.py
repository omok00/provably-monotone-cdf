"""Test certified degree-nine economization bounds in currently hard regions."""
from pathlib import Path
import json,os,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    folder=ROOT/'build/normal-economization-pilot';folder.mkdir(exist_ok=True)
    exe=folder/'economization-pilot.exe'
    source=ROOT/'research/bacsel_normal/economization_pilot.cpp'
    cmd=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off',
         str(source),'-lmpfr','-lgmp','-o',str(exe)]
    subprocess.run(cmd,cwd=ROOT,check=True)
    env=os.environ.copy();env['PATH']='C:/msys64/mingw64/bin'+os.pathsep+env['PATH']
    run=subprocess.run([str(exe)],cwd=ROOT,env=env,capture_output=True,text=True,check=True)
    data=json.loads(run.stdout);assert len(data['rows'])==5
    assert all(r['error_bound_reduction_same_cell']>500 and r['larger_cell_bound_over_old_bound']<1 for r in data['rows'])
    data['source_sha256']={p.relative_to(ROOT).as_posix():search.sha(p) for p in
                         [source,Path(__file__).resolve(),ROOT/'research/bacsel_normal/normal.h']}
    data['build_command']=cmd;data['executable_sha256']=search.sha(exe)
    out=ROOT/'results/2026-11-10/hard-region-research/economization.json'
    search.atomic_json(out,data)
    for row in data['rows']:
        print(row['absolute_x'],'certified error bound improvement',row['error_bound_reduction_same_cell'],
              'larger radius',row['new_radius_inputs']/row['old_radius_inputs'],flush=True)
    print('Bounds only: no speedup or complete search certificate is asserted.')

if __name__=='__main__':main()
