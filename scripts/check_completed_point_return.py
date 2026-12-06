"""Reproduce the old false failure and verify both completed-point fixes."""
from pathlib import Path
import json,os,re,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    folder=ROOT/'results/2026-11-10/completed-point-return';folder.mkdir(exist_ok=True)
    env=os.environ.copy();env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH']
    env['OPENBLAS_NUM_THREADS']='1'
    builds=['bacsel-selected-raw-0_999-safe-project1',
            'bacsel-selected-raw-0_999-safe-project1-complete',
            'bacsel-selected-raw-0_999-safe-project1-lazy-window-complete']
    records=[];reference=None
    for name,d,threads in [(builds[1],0,1),*[(name,9,4) for name in builds]]:
        build=ROOT/'build'/name;digest,_=search.verify_build(build)
        argv=[str(build/'bacsel-survival.exe'),'-rnd_mode','nearest','-prec','384',
              '-n','12','-nn','12','-m','6','-e_in','0','-t0','2048','-t1','4096',
              '-t','3','-d',str(d),'-alpha','4','-nthreads',str(threads),'-v']
        r=subprocess.run(argv,cwd=build,env=env,capture_output=True,text=True,timeout=30)
        stem=name+'-d'+str(d);out=folder/(stem+'.out');err=folder/(stem+'.err')
        out.write_text(r.stdout);err.write_text(r.stderr)
        candidates=search.candidate_values(out)
        if d==0:
            assert r.returncode==0;reference=candidates;assert len(reference)==58
        elif name==builds[0]:
            assert r.returncode==1 and 'Program failed, change -d and/or -t: [3426,3427]' in r.stderr
        else:
            assert r.returncode==0 and re.search(r'^Done\s*$',r.stderr,re.M)
            assert candidates==reference
        records.append({'build':name,'build_manifest_sha256':digest,'command':argv,
            'exit_code':r.returncode,'candidate_count':len(candidates),'stdout':out.name,'stderr':err.name,
            'stdout_sha256':search.sha(out),'stderr_sha256':search.sha(err)})
    result={'original_false_failure_reproduced':True,'fixed_builds_match_direct_2048_inputs':True,
            'candidate_count':58,'trials':records,'adds_global_coverage':False,
            'source_sha256':{'scripts/check_completed_point_return.py':search.sha(Path(__file__)),
                             'scripts/build_bacsel_search_complete.py':search.sha(ROOT/'scripts/build_bacsel_search_complete.py')},
            'all_input_successful_totality_proved':False}
    search.atomic_json(folder/'validation.json',result)
    print('Original exit 1 reproduced; both fixed builds return Done and match all 58 directly enumerated candidates.')

if __name__=='__main__':main()
