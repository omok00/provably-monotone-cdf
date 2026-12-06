"""Validate native economization with enumeration and independent residuals."""
from pathlib import Path
import argparse,json,os,re,subprocess,time
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--build-dir',default='build/bacsel-economized-d9')
    ap.add_argument('--report',default='results/2026-11-11/economized-search-validation.json')
    args=ap.parse_args();build=ROOT/args.build_dir;digest,manifest=search.verify_build(build)
    assert manifest['proof_counter_width_bits']==64
    folder=ROOT/'results/2026-11-11'/('validation-'+build.name);folder.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy();env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH'];env['OPENBLAS_NUM_THREADS']='1'
    cmd=['g++','-std=c++17','-O2','-DRAW_LLL','-DPROJECT_FACTOR=1','-fwrapv','-I.','-I../bacsel-deps/mingw64/include',
         '../../research/bacsel_normal/test_lazy_lll.cpp','flint_wrapper.cpp','-L../bacsel-deps/mingw64/lib',
         '-lflint','-lmpfr','-lgmp','-o','test-economized-row.exe']
    subprocess.run(cmd,cwd=build,check=True)
    checks=[];extra=[]
    for mode,accept in [('good',True),('corrupt',False),('unprepared',False),('dimension',False),
                        ('index',False),('cache-corrupt',False),('epoch',False),('unprojected',True)]:
        done=subprocess.run([str(build/'test-economized-row.exe'),mode],cwd=build,env=env,capture_output=True,text=True,timeout=15)
        assert (done.returncode==0)==accept,(mode,done.stdout,done.stderr)
        if not accept:assert 'failed exact integer-combination check' in done.stderr
        (checks if mode in ('good','corrupt') else extra).append({'test':mode,'passed':True})
    serial=0
    def run(mode,n,nn,m,e,a,b,d,alpha,threads=1):
        nonlocal serial
        serial+=1
        argv=[str(build/('bacsel-'+mode+'.exe')),'-rnd_mode','nearest','-prec','384','-n',str(n),'-nn',str(nn),
              '-m',str(m),'-e_in',str(e),'-t0',str(a),'-t1',str(b),'-t','3','-d',str(d),'-alpha',str(alpha),'-nthreads',str(threads),'-v']
        done=subprocess.run(argv,cwd=build,env=env,capture_output=True,text=True,timeout=30)
        out=folder/(str(serial)+'.out');err=folder/(str(serial)+'.err');out.write_text(done.stdout);err.write_text(done.stderr)
        search.atomic_json(folder/(str(serial)+'.json'),{'command':argv,'exit_code':done.returncode,
            'stdout_sha256':search.sha(out),'stderr_sha256':search.sha(err),'build_manifest_sha256':digest})
        assert done.returncode==0 and re.search(r'^Done\s*$',done.stderr,re.M),(argv,done.stderr)
        return sorted(set(float.fromhex(x).hex() for x in re.findall(r'^\*\*\* x=([^,]+),',done.stdout,re.M)))
    center=int('1910f7e7f3b0c7',16);sub=int(37.5193793471445*2**47)
    cases=[('toy',12,12,6,0,2048,4096),('hard',53,53,56,-50,center-512,center+512),('subnormal',53,53,6,6,sub-128,sub+128)]
    for mode in ('normal','survival'):
        for name,n,nn,m,e,a,b in cases:
            direct=run(mode,n,nn,m,e,a,b,0,1)
            for d,alpha in ((3,2),(9,4)):
                assert run(mode,n,nn,m,e,a,b,d,alpha)==direct
                checks.append({'mode':mode,'case':name,'degree':d,'alpha':alpha,'inputs':b-a,'candidates':len(direct),'matches_direct_enumeration':True})
            for threads in (2,4):
                assert run(mode,n,nn,m,e,a,b,9,4,threads)==direct
                extra.append({'test':'thread_local_coefficients','mode':mode,'case':name,'threads':threads,'matches_direct_enumeration':True})
            print(mode,name,'matches enumeration with 1, 2, and 4 threads:',len(direct),'candidates',flush=True)
    for threads in (1,2,4):
        assert run('survival',12,12,6,0,3426,3427,9,4,threads)==run('survival',12,12,6,0,3426,3427,0,1)
        extra.append({'test':'completed_final_point','threads':threads,'matches_direct_enumeration':True})
    assert len(checks)==14 and len(extra)==21
    tool=build/'test-economized-enclosure.exe'
    cmd=['g++','-std=c++17','-O2','-I.','-DEXPECT_REMAINDER_ORDER='+str(manifest['analytic_taylor_degree_for_slz9']),
         '../../research/bacsel_normal/test_economized_enclosure.cpp',
         'taylor.o','-lmpfr','-lgmp','-o',str(tool)]
    subprocess.run(cmd,cwd=build,check=True)
    done=subprocess.run([str(tool)],cwd=build,env=env,capture_output=True,text=True)
    (folder/'enclosure.out').write_text(done.stdout);(folder/'enclosure.err').write_text(done.stderr)
    assert done.returncode==0,(done.returncode,done.stderr)
    enclosure=json.loads(done.stdout);assert enclosure['cells']==27 and enclosure['point_checks']==459
    assert enclosure['max_residual_upper_over_host_bound']<=1
    equivalence=[]
    if manifest.get('cached_taylor_prefixes'):
        for mode in ('normal','survival'):
            tool=build/('test-cached-coefficients-'+mode+'.exe')
            command=['g++','-std=c++17','-O2','-I.',*(['-DNORMAL_SURVIVAL'] if mode=='survival' else []),
                     '../../research/bacsel_normal/test_cached_coefficients.cpp','-lmpfr','-lgmp','-o',str(tool)]
            subprocess.run(command,cwd=build,check=True)
            trial=subprocess.run([str(tool)],cwd=build,env=env,capture_output=True,text=True,check=True)
            comparison=json.loads(trial.stdout);assert comparison['cases']==162
            equivalence.append({'mode':mode,**comparison})
    sources=['scripts/check_economized_search.py','research/bacsel_normal/test_economized_enclosure.cpp',
             'research/bacsel_normal/test_lazy_lll.cpp','research/bacsel_normal/normal.h']
    sources+=list(manifest['patch_source_sha256'])
    if equivalence:sources+=['research/bacsel_normal/test_cached_coefficients.cpp']
    result={'checks':checks,'additional_safety_checks':extra,'independent_residual_regressions':enclosure,
            'cached_recurrence_equivalence':equivalence,
            'build_manifest_sha256':digest,'source_sha256':{name:search.sha(ROOT/name) for name in sources},
            'all_input_successful_totality_proved':False,'cpp_source_refinement_formally_verified':False}
    search.atomic_json(ROOT/args.report,result)
    print('Passed 35 native checks and',enclosure['point_checks'],'independent residual-enclosure checks.')

if __name__=='__main__':main()
