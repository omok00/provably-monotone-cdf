"""Continue uncovered binary64 cells until coverage is complete or a check fails.

No implicit 30-minute stop. Each bounded child batch preserves its checkpoints.
Coverage completion is still distinct from successful-totality certification.
"""
from pathlib import Path
import argparse,json,os,subprocess,sys,time
import normal_chunk_search as search
from normal_audit_retry import run_with_audit_retries
ROOT=search.ROOT
def select_exponent(pending,lane):
    jobs={j['id']:j for j in search.inventory()[0]}
    exponents={jobs[name]['e_in'] for name in pending}
    if lane=='middle':return min(exponents,key=lambda e:(abs(e-5),e))
    return (max if lane=='tails' else min)(exponents)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run-date',default='2026-11-03');ap.add_argument('--threads',type=int,default=4)
    ap.add_argument('--batch-seconds',type=float,default=300);ap.add_argument('--max-seconds',type=float)
    ap.add_argument('--build-dir')
    ap.add_argument('--stop-file',type=Path,help='Stop cleanly at a batch boundary when this file exists.')
    ap.add_argument('--lane',choices=['main','tails','middle'],default='main',
                    help='Auxiliary lanes use independent checkpoints and leave finalization to main; middle prioritizes e=5.')
    ap.add_argument('--historical',action='store_true',help='Use empirical coverage rather than the separate certifying cohort.')
    ap.add_argument('--partition-file',type=Path,
                    help='Frozen disjoint scheduling plan; use dedicated checkpoint cohorts for this plan.')
    args=ap.parse_args();assert args.threads>0 and args.batch_seconds>0
    plan=None
    if args.partition_file:
        if args.historical:raise ValueError('Partitions require the certifying cohort')
        from normal_campaign_partition import load_plan,lane_mask
        plan=load_plan(ROOT,args.partition_file,search.inventory()[0])
    if args.build_dir is None:
        args.build_dir=('build/bacsel-selected-raw-0_999-safe-project2-middle' if args.lane=='middle'
                        else 'build/bacsel-selected-raw-0_999-safe'+('-project2' if args.lane=='main' else ''))
    folder=ROOT/'results'/args.run_date;folder.mkdir(parents=True,exist_ok=True)
    stem='normal-full-campaign' if args.lane=='main' else 'normal-'+args.lane+'-campaign'
    status=folder/(stem+'.json');logfile=folder/(stem+'.log')
    begin=time.monotonic();started=time.time_ns();cycles=0
    def state(stage,**other):
        search.atomic_json(status,{'client_date':args.run_date,'stage':stage,'elapsed_seconds':time.monotonic()-begin,
          'controller_pid':os.getpid(),'controller_started_unix_ns':started,
          'completed_batches':cycles,'all_input_successful_totality_proved':False,**other})
    def run(cmd):
        def once():
            with logfile.open('ab') as log:
                log.write(('\nCOMMAND '+json.dumps(cmd)+'\n').encode('utf-8'));log.flush()
                start=log.tell()
                p=subprocess.Popen(cmd,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
                try:code=p.wait()
                except KeyboardInterrupt:
                    # Never mark an interrupted cell done.
                    p.terminate();p.wait();state('interrupted');raise
            with logfile.open('rb') as log:
                log.seek(0,2);end=log.tell();log.seek(max(start,end-65536))
                tail=log.read().decode('utf-8',errors='replace')
            return code,tail
        def retry(attempt,delay,error):
            with logfile.open('a',encoding='utf-8') as log:
                log.write(f'\nAUDIT LOG READ RETRY {attempt}/3 after {delay}s: {error}\n')
            state('auditing',audit_io_retry=attempt,retry_delay_seconds=delay,last_read_error=error)
        code=run_with_audit_retries(cmd,once,root=ROOT,on_retry=retry)
        if code:state('check_failed',exit_code=code,command=cmd);raise RuntimeError('Campaign check failed; see '+str(logfile))
    with search.exclusive_lock(folder/(stem+'.lock')):
        while True:
            if args.stop_file and (ROOT/args.stop_file).exists():
                state('stopped_at_batch_boundary');break
            state('auditing')
            run([sys.executable,'scripts/audit_normal_combined.py','--run-date',args.run_date,
                 *([] if args.historical else ['--certifying'])])
            coverage=folder/('normal-combined-coverage.json' if args.historical else 'normal-certifying-coverage.json')
            data=json.loads(coverage.read_text())
            print('COVERAGE',data['complete_jobs'],'/',data['required_jobs'],
                  'inputs',data['unique_certified_or_searched_inputs'],'/',data['required_active_inputs'],flush=True)
            if data['domain_coverage_complete']:
                if args.lane!='main':
                    state('coverage_complete_main_finalization_pending');break
                state('coverage_complete_pending_candidate_and_runtime_certificate',coverage_sha256=search.sha(coverage))
                run([sys.executable,'scripts/finalize_normal_totality.py','--run-date',args.run_date])
                state('complete_under_documented_contracts',
                      all_input_successful_totality_proved_under_contracts=True,
                      numerical_certificate='normal-totality-status.json')
                print('Complete source-pinned coverage, candidate values and fixed-precision runtime were certified under the documented contracts.',flush=True)
                break
            if args.max_seconds is not None and time.monotonic()-begin>=args.max_seconds:
                state('bounded_run_ended',complete_jobs=data['complete_jobs']);break
            scheduling_coverage=coverage
            if plan is not None:
                mask,remaining=lane_mask(plan,data,search.inventory()[0],args.lane)
                if not remaining:
                    state('assigned_inputs_complete_waiting_for_other_lanes',
                          partition_file=args.partition_file.as_posix())
                    # Other lanes publish independently audited snapshots. Read
                    # them only as a wake-up signal; this loop's next iteration
                    # still performs a full audit before finalizing anything.
                    while not json.loads(coverage.read_text())['domain_coverage_complete']:
                        if args.stop_file and (ROOT/args.stop_file).exists():
                            state('stopped_at_batch_boundary');return
                        if args.max_seconds is not None and time.monotonic()-begin>=args.max_seconds:
                            state('bounded_run_ended');return
                        time.sleep(5)
                    continue
                scheduling_coverage=folder/(stem+'-scheduling-exclusions.json')
                search.atomic_json(scheduling_coverage,mask)
            e=select_exponent(mask['assigned_pending_jobs'] if plan is not None else data['pending_jobs'],args.lane);budget=args.batch_seconds
            # Fit ordinary cells into the native timeout instead of repeatedly
            # aborting a 2^48-input trial. This only changes scheduling.
            chunk_bits=48 if e<=-6 else 46 if e==-5 else max(35,46-2*max(e,0))
            if args.max_seconds is not None:budget=min(budget,max(.1,args.max_seconds-(time.monotonic()-begin)))
            state('searching',complete_jobs=data['complete_jobs'],current_e_in=e,
                  unique_covered_inputs=data['unique_certified_or_searched_inputs'])
            print('SEARCH e_in',e,'batch seconds',round(budget,1),flush=True)
            run([sys.executable,'scripts/normal_chunk_search.py','--build-dir',args.build_dir,
              '--run-date',args.run_date,'--seconds',str(budget),'--max-chunks','1000000',
              *([] if args.historical else ['--no-baseline']),
              *(['--reverse-inputs'] if args.lane=='tails' else []),
              *(['--center-inputs'] if args.lane=='middle' else []),
              '--chunk-bits',str(chunk_bits),'--timeout','30','--threads',str(args.threads),
              '--min-e-in',str(e),'--max-e-in',str(e),'--skip-covered',str(scheduling_coverage)])
            cycles+=1
    print('Campaign status:',status,flush=True)
if __name__=='__main__':main()
