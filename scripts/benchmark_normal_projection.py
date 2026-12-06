"""Compare isolated search builds; these timing trials add no coverage evidence."""
from pathlib import Path
import argparse,json,os,re,subprocess,time
from normal_chunk_search import sha,verify_build,atomic_json,ROOT

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--timeout',type=float,default=15)
    ap.add_argument('--threads',type=int,default=2)
    ap.add_argument('--precision',type=int,default=384)
    ap.add_argument('--hardness',type=int,default=180)
    ap.add_argument('--builds',nargs='+',default=[
        'build/bacsel-selected-raw-0_999-safe',
        'build/bacsel-selected-raw-0_999-safe-project2'])
    ap.add_argument('--report-dir',default='results/2026-11-03/projection-pilots')
    ap.add_argument('--preset',choices=['comparison','parameters','high','shifts','precision-tuned'],default='comparison')
    args=ap.parse_args();folder=ROOT/args.report_dir;folder.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy();env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH']
    env['OPENBLAS_NUM_THREADS']='1';records=[]
    cases=[('tiny','normal',-9,3,2,42,45),('central','normal',0,9,4,33,38),
           ('left4','survival',3,9,4,27,34),('left32','survival',6,9,4,21,28)]
    if args.preset=='parameters':
        cases=[]
        for mode,e,span,options in [
            ('normal',-5,48,[(3,2,38),(5,2,42),(7,2,43),(9,2,44),(9,4,44)]),
            ('normal',0,43,[(3,2,30),(5,2,35),(7,2,36),(9,2,37),(9,4,37),(15,2,40),(15,4,40)]),
            ('survival',6,34,[(5,2,20),(7,2,23),(9,2,25),(9,4,25),(11,2,28),
                              (15,2,30),(15,4,30),(15,6,30)])]:
            cases.extend((f'{mode}-e{e}-d{d}-a{a}-t{t}',mode,e,d,a,t,span) for d,a,t in options)
    if args.preset=='high':
        cases=[]
        for mode,e,span,options in [
            ('normal',0,43,[(9,4,33),(15,4,40),(15,6,40),(23,6,43),(31,6,45)]),
            ('survival',6,34,[(9,4,25),(15,4,31),(15,6,31),(23,6,36),(31,6,39)])]:
            cases.extend((f'{mode}-e{e}-d{d}-a{a}-t{t}',mode,e,d,a,t,span) for d,a,t in options)
    if args.preset=='shifts':
        cases=[('positive2','normal',2,9,4,33,42),('positive4','normal',3,9,4,29,40),
               ('left16','survival',5,9,4,27,37),('left32-t25','survival',6,9,4,25,35),
               ('left32-t29','survival',6,9,4,29,35)]
    if args.preset=='precision-tuned':
        cases=[(f'left32-d{d}-a{a}-t{t}','survival',6,d,a,t,span) for d,a,t,span in
               [(15,4,27,36),(23,4,30,38),(23,6,30,38),(31,4,32,38),(31,6,32,38),
                (47,4,34,38),(47,6,34,38),(63,4,36,38),(63,6,36,38)]]
    completed={}
    for name,mode,e,d,alpha,t,span in cases:
        for relative in args.builds:
            build=ROOT/relative;digest,manifest=verify_build(build)
            assert d<16 or manifest.get('high_degree_stable_fallback'),'Degree exceeds the compiled counter array.'
            command=[str(build/('bacsel-'+mode+'.exe')),'-rnd_mode','nearest','-prec',str(args.precision),
                '-n','53','-nn','53','-m',str(args.hardness),'-e_in',str(e),'-t0',str(2**52),
                '-t1',str(2**52+2**span),'-t',str(t),'-d',str(d),'-alpha',str(alpha),
                '-nthreads',str(args.threads),'-v']
            start=time.monotonic()
            with (folder/(name+'-'+build.name+'.out')).open('w') as out, \
                 (folder/(name+'-'+build.name+'.err')).open('w') as err:
                try:
                    p=subprocess.run(command,cwd=build,env=env,stdout=out,stderr=err,timeout=args.timeout)
                    code=p.returncode;state='exited'
                except subprocess.TimeoutExpired:code=None;state='timeout'
            stdout=folder/(name+'-'+build.name+'.out');stderr=folder/(name+'-'+build.name+'.err')
            done=code==0 and bool(re.search(r'^Done\s*$',stderr.read_text(),re.M))
            if done:
                candidates=sorted(set(re.findall(r'^\*\*\* x=([^,]+),',stdout.read_text(),re.M)))
                if name in completed:assert candidates==completed[name]
                completed[name]=candidates
            record={'case':name,'build':relative,'build_manifest_sha256':digest,'command':command,
                'elapsed_seconds':time.monotonic()-start,'state':state,'exit_code':code,
                'completed':done,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)}
            records.append(record)
            atomic_json(folder/'results.json',{'trials':records,'timing_only':True,
                'adds_global_coverage':False,'all_input_successful_totality_proved':False})
            print(name,build.name,round(record['elapsed_seconds'],3),state,'done='+str(done),flush=True)

if __name__=='__main__':main()
