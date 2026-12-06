"""Validate the lazy full-row protocol and compare searches with enumeration."""
from pathlib import Path
import argparse,json,os,re,subprocess,time
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--build-dir',default='build/bacsel-selected-raw-0_999-safe-project1-lazy-window-complete')
    args=ap.parse_args();build=ROOT/args.build_dir
    digest,manifest=search.verify_build(build)
    assert manifest['lazy_full_rows'] and manifest['proof_counter_width_bits']==64
    env=os.environ.copy()
    env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH']
    env['OPENBLAS_NUM_THREADS']='1'
    command=['g++','-std=c++17','-O2','-DRAW_LLL','-DPROJECT_FACTOR=1','-fwrapv',
             '-I.','-I../bacsel-deps/mingw64/include',
             '../../research/bacsel_normal/test_lazy_lll.cpp','flint_wrapper.cpp',
             '-L../bacsel-deps/mingw64/lib','-lflint','-lmpfr','-lgmp','-o','test-lazy-row.exe']
    subprocess.run(command,cwd=build,check=True)
    checks=[];extra=[]
    for mode,accept in [('good',True),('corrupt',False),('unprepared',False),
                        ('dimension',False),('index',False),('cache-corrupt',False),
                        ('epoch',False),('unprojected',True)]:
        done=subprocess.run([str(build/'test-lazy-row.exe'),mode],cwd=build,env=env,
                            capture_output=True,text=True,timeout=15)
        assert (done.returncode==0)==accept,(mode,done.stdout,done.stderr)
        if not accept:assert 'failed exact integer-combination check' in done.stderr
        item={'test':mode,'passed':True,'exit_code':done.returncode}
        (checks if mode in ('good','corrupt') else extra).append(item)
    def run(mode,n,nn,m,e,a,b,d,alpha,threads=1):
        argv=[str(build/('bacsel-'+mode+'.exe')),'-rnd_mode','nearest','-prec','384',
              '-n',str(n),'-nn',str(nn),'-m',str(m),'-e_in',str(e),'-t0',str(a),'-t1',str(b),
              '-t','3','-d',str(d),'-alpha',str(alpha),'-nthreads',str(threads),'-v']
        done=subprocess.run(argv,cwd=build,env=env,capture_output=True,text=True,timeout=30)
        if done.returncode!=0 or not re.search(r'^Done\s*$',done.stderr,re.M):
            folder=ROOT/'results/2026-11-10/lazy-search-failures';folder.mkdir(exist_ok=True)
            stem=str(time.time_ns());out=folder/(stem+'.out');err=folder/(stem+'.err')
            out.write_text(done.stdout);err.write_text(done.stderr)
            search.atomic_json(folder/(stem+'.json'),{'command':argv,'exit_code':done.returncode,
                'stdout':out.name,'stderr':err.name,'stdout_sha256':search.sha(out),
                'stderr_sha256':search.sha(err),'build_manifest_sha256':digest})
            raise RuntimeError(f'Native validation failed with {done.returncode}: {err}')
        return sorted(set(float.fromhex(x).hex() for x in re.findall(r'^\*\*\* x=([^,]+),',done.stdout,re.M)))
    center=int('1910f7e7f3b0c7',16);sub=int(37.5193793471445*2**47)
    cases=[('toy',12,12,6,0,2048,4096),('hard',53,53,56,-50,center-512,center+512),
           ('subnormal',53,53,6,6,sub-128,sub+128)]
    for mode in ('normal','survival'):
        for name,n,nn,m,e,a,b in cases:
            direct=run(mode,n,nn,m,e,a,b,0,1)
            for d,alpha in ((3,2),(9,4)):
                assert run(mode,n,nn,m,e,a,b,d,alpha)==direct
                checks.append({'mode':mode,'case':name,'degree':d,'alpha':alpha,'inputs':b-a,
                               'candidates':len(direct),'matches_direct_enumeration':True})
            for threads in (2,4):
                assert run(mode,n,nn,m,e,a,b,9,4,threads)==direct
                extra.append({'test':'thread_local_lazy_rows','mode':mode,'case':name,
                              'threads':threads,'matches_direct_enumeration':True})
            print(mode,name,'matches exhaustive enumeration with 1, 2, and 4 threads:',len(direct),'candidates',flush=True)
    # A final directly checked point must be reported as completed, even if
    # the last polynomial attempt failed. This was an upstream false failure.
    for threads in (1,2,4):
        assert run('survival',12,12,6,0,3426,3427,9,4,threads)==run('survival',12,12,6,0,3426,3427,0,1)
        extra.append({'test':'completed_final_point','threads':threads,'matches_direct_enumeration':True})
    assert len(checks)==14 and len(extra)==21
    sources=['scripts/check_lazy_selected_search.py','scripts/build_bacsel_search_complete.py',
             'research/bacsel_normal/selected_lll_lazy_window.cpp','research/bacsel_normal/test_lazy_lll.cpp',
             'research/bacsel_normal/normal.h']
    result={'checks':checks,'additional_safety_checks':extra,'build_manifest_sha256':digest,
            'source_sha256':{name:search.sha(ROOT/name) for name in sources},
            'all_input_successful_totality_proved':False,
            'source_refinement_formally_verified':False}
    out=ROOT/'results/2026-11-10/lazy-search-validation.json'
    search.atomic_json(out,result)
    print('Passed 14 base checks and 21 lazy-row/thread/final-point safety checks.')

if __name__=='__main__':main()
