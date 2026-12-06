"""Check adapter enclosures and compare lattice searches with exhaustive ones."""
from pathlib import Path
import hashlib,json,os,re,subprocess,time
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    build=ROOT/'build/bacsel-normal';reports=ROOT/'results/2026-11-02/bacsel-validation'
    reports.mkdir(parents=True,exist_ok=True);env=os.environ.copy()
    env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH'];env['OPENBLAS_NUM_THREADS']='1'
    checks=[]
    for mode,flags in [('normal',[]),('survival',['-DNORMAL_SURVIVAL'])]:
        exe=build/('test-adapter-'+mode+'.exe')
        cmd=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off',*flags,
             'research/bacsel_normal/test_adapter.cpp','-lmpfr','-lgmp','-o',str(exe)]
        subprocess.run(cmd,cwd=ROOT,check=True)
        out=subprocess.check_output([str(exe)],env=env,cwd=ROOT,text=True)
        print(mode,out.strip(),flush=True);checks.append({'mode':mode,'interval_checks':out.strip()})
    def run(mode,n,nn,m,e,a,b,d,special=False):
        suffix='-d3' if special else '';exe=build/('bacsel-'+mode+suffix+'.exe')
        cmd=[str(exe),'-rnd_mode','nearest','-prec','256','-n',str(n),'-nn',str(nn),'-m',str(m),'-e_in',str(e),
             '-t0',str(a),'-t1',str(b),'-t','3','-d',str(d),'-alpha','2','-nthreads','1','-v']
        r=subprocess.run(cmd,cwd=build,env=env,capture_output=True,text=True,timeout=45)
        assert r.returncode==0 and re.search(r'^Done\s*$',r.stderr,re.M),r.stderr
        return sorted(set(float.fromhex(x).hex() for x in re.findall(r'\*\*\* x=([^,]+),',r.stdout)))
    families=[('toy',12,12,6,0,2048,4096),
              ('tiny-hard',53,53,56,-50,int('1910f7e7f3b0c7',16)-512,int('1910f7e7f3b0c7',16)+512)]
    # A fixed-subnormal output grid, on both sides of the smallest normal CDF.
    center=37.5193793471445;e=6;a=int(center*2**(53-e))
    families.append(('subnormal',53,53,6,e,a-128,a+128))
    for mode in ('normal','survival'):
        for label,n,nn,m,e,a,b in families:
            brute=run(mode,n,nn,m,e,a,b,0)
            for d,special in [(1,False),(2,False),(3,False),(3,True)]:
                got=run(mode,n,nn,m,e,a,b,d,special)
                assert got==brute,(mode,label,d,special,len(got),len(brute),set(brute)-set(got))
                checks.append({'mode':mode,'family':label,'degree':d,'D3A2':special,
                               'complete_input_count':b-a,'matches_exhaustive':True,'hard_inputs':len(got)})
            print(mode,label,'complete agreement, hard inputs',len(brute),flush=True)
    data={'checks':checks,'all_binary64_totality_proved':False,
          'source_sha256':{name:sha(ROOT/name) for name in ['scripts/check_bacsel_normal.py',
            'research/bacsel_normal/normal.h','research/bacsel_normal/flint_wrapper.cpp','research/bacsel_normal/test_adapter.cpp']},
          'base_build_manifest_sha256':sha(build/'build-manifest.json'),
          'd3_build_manifest_sha256':sha(build/'d3-build-manifest.json')}
    (reports/'adapter-checks.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Adapter tests passed; a complete covering campaign and search correctness audit are still required.')
if __name__=='__main__':main()
