"""Resumable, explicit full-domain inventory for normal-CDF hard-case searches.

A completed job is a finite BaCSeL search, not automatically a machine-checked
proof of that tool. The registry never declares global totality from a subset.
"""
from pathlib import Path
import argparse,hashlib,json,math,os,re,struct,subprocess,time
ROOT=Path(__file__).resolve().parents[1]

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def dump(path,obj):path.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')
def bits(x):return struct.unpack('<Q',struct.pack('<d',x))[0]
def grid_integer(x,e):
    a,b=x.as_integer_ratio();scale=53-e
    if scale>=0:a<<=scale
    else:b<<=-scale
    q,r=divmod(a,b);assert r==0;return q

def inventory():
    jobs=[]
    for sign,last in [('positive',4),('negative',6)]:
        for e in range(-54,last+1):
            if sign=='positive':
                lower=max(math.ldexp(1.,e-1),2.**-55);upper=min(math.ldexp(1.,e),9.)
                a=grid_integer(lower,e)+(lower==2.**-55);b=grid_integer(upper,e)
            else:
                # Search u=-x>0 using Q(u)=Phi(-u), avoiding a noncanonical
                # negative significand -2^53 at a binade endpoint.
                lower=max(math.ldexp(1.,e-1),2.**-55);upper=min(math.ldexp(1.,e),40.)
                a=grid_integer(lower,e)+(lower==2.**-55);b=grid_integer(upper,e)
            assert a<b
            jobs.append({'id':f'{sign}-e{e:+d}','sign':sign,'e_in':e,'t0':a,'t1':b,
                         'input_count':b-a,'state':'pending'})
    expected=(bits(40.)-bits(2.**-55)-1)+(bits(9.)-bits(2.**-55)-1)
    assert sum(j['input_count'] for j in jobs)==expected
    return jobs,expected

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--min-e-in',type=int,default=-54)
    parser.add_argument('--max-e-in',type=int,default=-25)
    parser.add_argument('--timeout',type=float,default=45)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--degree',type=int)
    parser.add_argument('--m',type=int,default=60)
    args=parser.parse_args()
    build=ROOT/'build/bacsel-normal';manifest_path=build/'build-manifest.json'
    manifest=json.loads(manifest_path.read_text());fingerprint=sha(manifest_path)
    for name,h in manifest['patch_source_sha256'].items():assert sha(ROOT/name)==h,name
    for name,h in manifest['built_source_sha256'].items():assert sha(build/name)==h,name
    reports=ROOT/'results/2026-11-02/normal-domain-search'/fingerprint[:12]
    reports.mkdir(parents=True,exist_ok=True);state_path=reports/'coverage.json'
    jobs,required=inventory()
    if state_path.exists():
        old=json.loads(state_path.read_text());assert old['build_manifest_sha256']==fingerprint
        assert old['hardness_threshold_bits']==args.m
        by_id={j['id']:j for j in old['jobs']}
        for j in jobs:
            prior=by_id[j['id']]
            for key in ('t0','t1','input_count','e_in'):assert prior[key]==j[key]
            if prior['state']=='search_completed':
                assert sha(reports/prior['stdout'])==prior['stdout_sha256']
                assert sha(reports/prior['stderr'])==prior['stderr_sha256']
                j.update(prior)
    def save():
        completed=[j for j in jobs if j['state']=='search_completed']
        data={'date':'2026-11-02','build_manifest_sha256':fingerprint,'hardness_threshold_bits':args.m,
            'required_active_inputs':required,'completed_search_inputs':sum(j['input_count'] for j in completed),
            'completed_jobs':len(completed),'required_jobs':len(jobs),
            'search_coverage_complete':len(completed)==len(jobs),
            'all_input_successful_totality_proved':False,
            'reason_totality_not_asserted':'All covering jobs, candidate value certificates, a runtime error theorem, and an audit of search completeness are required.',
            'analytic_shortcuts':{'left':'x<=-40 -> +0','right':'x>=9 -> 1','center':'abs(x)<=2^-55 -> 0.5'},
            'NaN_policy':'quiet NaN, excluded from real CDF accuracy statements','jobs':jobs}
        dump(state_path,data)
        return data
    save();env=os.environ.copy();env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH']
    env['OPENBLAS_NUM_THREADS']='1'
    for j in jobs:
        if not args.min_e_in<=j['e_in']<=args.max_e_in or j['state']=='search_completed':continue
        e=j['e_in'];d=args.degree or (1 if e<=-25 else 2 if e<=-5 else 3)
        # The first-order Taylor remainder for tiny inputs permits very wide
        # cells; adapt the initial size to the input binade.
        initial_t=min(48,max(12,17-e)) if d==1 else min(47,(106-3*e)//4) if d==2 else 33
        executable='bacsel-normal.exe' if j['sign']=='positive' else 'bacsel-survival.exe'
        cmd=[str(build/executable),'-rnd_mode','nearest','-prec','256','-n','53','-nn','53',
             '-m',str(args.m),'-t',str(initial_t),'-t0',str(j['t0']),'-t1',str(j['t1']),
             '-d',str(d),'-alpha','2','-e_in',str(e),'-nthreads',str(args.threads),'-v']
        stdout=reports/(j['id']+'.out');stderr=reports/(j['id']+'.err');started=time.monotonic()
        print('START',j['id'],'inputs',j['input_count'],'degree',d,'t',initial_t,flush=True)
        with stdout.open('w') as out,stderr.open('w') as err:
            p=subprocess.Popen(cmd,cwd=build,env=env,stdout=out,stderr=err)
            try:code=p.wait(timeout=args.timeout)
            except subprocess.TimeoutExpired:p.terminate();p.wait();code=None
        j.update(command=cmd,elapsed_seconds=time.monotonic()-started,exit_code=code,
                 stdout=stdout.name,stderr=stderr.name,stdout_sha256=sha(stdout),stderr_sha256=sha(stderr))
        text=stderr.read_text(encoding='utf-8',errors='replace')
        complete=code==0 and re.search(r'^Done\s*$',text,re.M) is not None
        j['state']='search_completed' if complete else 'incomplete'
        j['candidate_count']=len(re.findall(r'^\*\*\* x=',stdout.read_text(),re.M))
        state=save();print('END',j['id'],j['state'],'seconds',round(j['elapsed_seconds'],3),
             'completed jobs',state['completed_jobs'],'/',state['required_jobs'],flush=True)
        if not complete:
            print('Incomplete range retained; no global totality claim.',flush=True)
            break
    final=save();dump(reports.parent/'latest.json',{'coverage_file':state_path.relative_to(ROOT).as_posix(),
             'build_manifest':manifest_path.relative_to(ROOT).as_posix(),'build_manifest_sha256':fingerprint})
    print('Completed search inputs:',final['completed_search_inputs'],'/',required,flush=True)
    print('Coverage:',state_path,flush=True)

if __name__=='__main__':main()
