"""Reject corrupted LLL witnesses and compare optimized searches to enumeration."""
from pathlib import Path
import argparse,hashlib,json,os,re,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--build-dir',default='build/bacsel-selected-raw-0_999-safe')
    ap.add_argument('--report',default='results/2026-11-03/selected-search-validation.json')
    args=ap.parse_args();build=ROOT/args.build_dir;env=os.environ.copy()
    manifest=json.loads((build/'build-manifest.json').read_text())
    flags=['-DRAW_LLL'] if manifest.get('raw_lll') else []
    if manifest.get('projection_factor'):flags.append('-DPROJECT_FACTOR='+str(manifest['projection_factor']))
    if manifest.get('proof_counter_width_bits')==64:flags.append('-fwrapv')
    env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH'];env['OPENBLAS_NUM_THREADS']='1'
    cmd=['g++','-std=c++17','-O2',*flags,'-I.','-I../bacsel-deps/mingw64/include',
         '../../research/bacsel_normal/test_selected_lll.cpp','flint_wrapper.cpp',
         '-L../bacsel-deps/mingw64/lib','-lflint','-lmpfr','-lgmp','-o','test-selected-row.exe']
    subprocess.run(cmd,cwd=build,check=True)
    good=subprocess.run([str(build/'test-selected-row.exe')],cwd=build,env=env,capture_output=True,text=True)
    bad=subprocess.run([str(build/'test-selected-row.exe'),'corrupt'],cwd=build,env=env,capture_output=True,text=True)
    assert good.returncode==0 and bad.returncode!=0
    assert 'failed exact integer-combination check' in bad.stderr
    checks=[{'test':'valid_row_witness','passed':True},{'test':'corrupted_row_rejected','passed':True}]
    def run(mode,n,nn,m,e,a,b,d,alpha):
        exe=build/('bacsel-'+mode+'.exe')
        args=[str(exe),'-rnd_mode','nearest','-prec','384','-n',str(n),'-nn',str(nn),'-m',str(m),
              '-e_in',str(e),'-t0',str(a),'-t1',str(b),'-t','3','-d',str(d),'-alpha',str(alpha),'-nthreads','1','-v']
        done=subprocess.run(args,cwd=build,env=env,capture_output=True,text=True,timeout=30)
        assert done.returncode==0 and re.search(r'^Done\s*$',done.stderr,re.M)
        return sorted(set(float.fromhex(x).hex() for x in re.findall(r'^\*\*\* x=([^,]+),',done.stdout,re.M)))
    center=int('1910f7e7f3b0c7',16);sub=int(37.5193793471445*2**47)
    cases=[('toy',12,12,6,0,2048,4096),('hard',53,53,56,-50,center-512,center+512),
           ('subnormal',53,53,6,6,sub-128,sub+128)]
    for mode in ('normal','survival'):
        for name,n,nn,m,e,a,b in cases:
            direct=run(mode,n,nn,m,e,a,b,0,1)
            for d,alpha in ((3,2),(9,4)):
                optimized=run(mode,n,nn,m,e,a,b,d,alpha);assert optimized==direct
                checks.append({'mode':mode,'case':name,'degree':d,'alpha':alpha,'inputs':b-a,
                               'candidates':len(direct),'matches_direct_enumeration':True})
            print(mode,name,'matches exhaustive enumeration:',len(direct),'candidates',flush=True)
    paths=['scripts/check_selected_search.py','research/bacsel_normal/selected_lll.cpp',
           'research/bacsel_normal/test_selected_lll.cpp','research/bacsel_normal/normal.h']
    result={'checks':checks,'build_manifest_sha256':sha(build/'build-manifest.json'),
            'source_sha256':{n:sha(ROOT/n) for n in paths},'all_input_successful_totality_proved':False}
    dest=ROOT/args.report;dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(result,indent=2)+'\n')
    print('Passed',len(checks),'checks; corrupt used rows are rejected before any candidate exclusion.')
if __name__=='__main__':main()
