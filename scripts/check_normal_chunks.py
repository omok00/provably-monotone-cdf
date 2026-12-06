"""Exercise numerical chunk/resume coverage and false-completion rejection."""
from pathlib import Path
import argparse,json,os,subprocess,sys,time
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--run-date',default='2026-11-03')
    args=parser.parse_args()
    folder=ROOT/'build/test-normal-chunks'/str(time.time_ns());folder.mkdir(parents=True)
    build=ROOT/'build/bacsel-normal-fast-generic';digest,manifest=search.verify_build(build)
    config={'target_m':56,'executables':manifest['executables']}
    center=int('1910f7e7f3b0c7',16)
    job={'id':'positive-e-50','sign':'positive','e_in':-50,'t0':center-512,'t1':center+512,'input_count':1024}
    jobs=[job];path=folder/'checkpoint.sqlite';db=search.connect(path);search.init(db,config,jobs)
    checks=[]
    assert search.native_outcome(None,'')=='incomplete'
    assert search.native_outcome(1,'Done\n')=='failed'
    assert search.native_outcome(0,'')=='failed'
    assert search.native_outcome(0,'Done\n')=='search_completed'
    checks.append('native_failures_are_not_timeout_retries')
    def audit():return search.audit(db,folder,config,jobs)
    def reject(label,action):
        try:action()
        except (AssertionError,RuntimeError):checks.append(label);return
        raise AssertionError('Incorrect acceptance: '+label)
    assert audit()['unique_completed_search_inputs']==0
    # Excluding old work is a scheduling decision, never fresh proof evidence.
    skipped=search.connect(folder/'skipped.sqlite');search.init(skipped,config,jobs)
    exclusions=folder/'exclusions.json';exclusions.write_text(json.dumps({
        'target_hardness_bits_on_searched_domain':56,
        'per_job':[{'job':job['id'],'covered_mantissa_intervals':[(job['t0'],center)]}]}))
    search.skip_covered(skipped,exclusions)
    result=search.audit(skipped,folder,config,jobs)
    assert result['unique_completed_search_inputs']==0 and not result['search_coverage_complete']
    checks.append('skipped_cells_are_not_proof_evidence')
    choice=search.choose(skipped,jobs,set(),-1,1024)
    assert choice[2]['a']==center and choice[2]['b']==job['t1']
    checks.append('external_coverage_only_changes_scheduling');skipped.close()
    # The middle worker starts at the pivot and never drops the lower half.
    centered=search.connect(folder/'centered.sqlite');search.init(centered,config,jobs)
    order=[]
    while True:
        choice=search.choose(centered,jobs,set(),-1,128,center=True)
        if choice is None:break
        cell=choice[2];order.append((cell['a'],cell['b']))
        with centered:centered.execute("UPDATE cells SET state='skipped' WHERE id=?",(cell['id'],))
    expected_order=[(center+i*128,center+(i+1)*128) for i in range(4)]
    expected_order += [(center-(i+1)*128,center-i*128) for i in range(4)]
    assert order==expected_order
    centered_audit=search.audit(centered,folder,config,jobs)
    assert centered_audit['coverage_tree_has_no_gaps_or_overlaps']
    assert centered_audit['unique_completed_search_inputs']==0
    checks.append('center_first_covers_both_halves_without_crediting_scheduling');centered.close()
    root=db.execute('SELECT * FROM cells').fetchone();search.split(db,root)
    left,right=list(db.execute('SELECT * FROM cells WHERE parent=? ORDER BY a',(root['id'],)))
    reverse=search.choose(db,jobs,set(),-1,1024,reverse=True)
    assert reverse[2]['id']==right['id']
    assert audit()['unique_completed_search_inputs']==0
    checks.append('reverse_scheduling_preserves_unsearched_partition')

    # Recovery must refuse a live child; a finished child may be retried.
    live={'state':'running','child_pid':os.getpid()}
    with db:
        attempt=db.execute('INSERT INTO attempts(cell,record) VALUES(?,?)',(left['id'],search.encode(live))).lastrowid
        db.execute("UPDATE cells SET state='running' WHERE id=?",(left['id'],))
    reject('recovery_refuses_live_process',lambda:search.recover(db))
    p=subprocess.Popen([sys.executable,'-c','pass']);p.wait()
    with db:db.execute('UPDATE attempts SET record=? WHERE id=?',(search.encode({'state':'running','child_pid':p.pid}),attempt))
    search.recover(db);assert db.execute('SELECT state FROM cells WHERE id=?',(left['id'],)).fetchone()[0]=='pending'
    checks.append('recovery_retries_finished_child')
    env=os.environ.copy();env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH'];env['OPENBLAS_NUM_THREADS']='1'

    def run(cell,degree):
        cmd=[str(build/'bacsel-normal.exe'),'-rnd_mode','nearest','-prec','384','-n','53','-nn','53','-m','56',
             '-e_in','-50','-t0',str(cell['a']),'-t1',str(cell['b']),'-t','3','-d',str(degree),'-alpha','2','-nthreads','1','-v']
        done=subprocess.run(cmd,cwd=build,env=env,capture_output=True,text=True,timeout=30)
        out=folder/f'cell-{cell["id"]}-d{degree}.out';err=out.with_suffix('.err')
        out.write_text(done.stdout);err.write_text(done.stderr)
        r={'command':cmd,'stdout':out.name,'stderr':err.name,'stdout_sha256':search.sha(out),'stderr_sha256':search.sha(err),
           'exit_code':done.returncode,'state':'search_completed','candidate_count':done.stdout.count('*** x='),
           'cell_a':cell['a'],'cell_b':cell['b'],'job':job['id'],'executable_sha256':manifest['executables']['bacsel-normal.exe']}
        vals=search.verify_record(r,folder,job,cell['a'],cell['b'],56)
        with db:
            aid=db.execute('INSERT INTO attempts(cell,record) VALUES(?,?)',(cell['id'],search.encode(r))).lastrowid
            db.execute("UPDATE cells SET state='search_completed' WHERE id=?",(cell['id'],))
        return vals,aid,r
    run(left,3);partial=audit();assert not partial['search_coverage_complete'] and partial['unique_completed_search_inputs']==512
    checks.append('partial_cell_is_not_full_coverage')
    db.close();db=search.connect(path);search.init(db,config,jobs)
    chosen=search.choose(db,jobs,set(),-1,1024);assert chosen[2]['id']==right['id']
    checks.append('resume_skips_completed_leaf')
    vals,aid,record=run(right,3);complete=audit()
    assert complete['search_coverage_complete'] and complete['unique_completed_search_inputs']==1024
    known=float.fromhex('0x1.910f7e7f3b0c7p-51').hex();assert complete['candidate_inputs']==[known]
    # Independent direct point enumeration over the WHOLE toy interval.
    toy={'id':999,'a':job['t0'],'b':job['t1']}
    # The direct scan isn't a checkpoint leaf, so keep its record out of SQLite.
    cmd=list(record['command']);cmd[cmd.index('-t0')+1]=str(job['t0']);cmd[cmd.index('-t1')+1]=str(job['t1']);cmd[cmd.index('-d')+1]='0'
    brute=subprocess.run(cmd,cwd=build,env=env,capture_output=True,text=True,timeout=30)
    assert brute.returncode==0
    out=folder/'direct.out';out.write_text(brute.stdout)
    assert search.candidate_values(out)==complete['candidate_inputs'];checks.append('partitioned_search_matches_direct_1024_inputs')
    with db:db.execute('UPDATE cells SET b=b-1 WHERE id=?',(left['id'],))
    reject('gap_rejected',audit)
    with db:db.execute('UPDATE cells SET b=b+1 WHERE id=?',(left['id'],))
    stdout=folder/record['stdout'];original=stdout.read_bytes();stdout.write_bytes(original+b'\n')
    reject('tampered_log_rejected',audit);stdout.write_bytes(original)
    for label,key,value in [('unresolved_attempt_rejected','state','incomplete'),
                            ('wrong_binary_rejected','executable_sha256','0'*64)]:
        changed=dict(record);changed[key]=value
        with db:db.execute('UPDATE attempts SET record=? WHERE id=?',(search.encode(changed),aid))
        reject(label,audit)
    changed=json.loads(search.encode(record));changed['command'][changed['command'].index('-m')+1]='57'
    with db:db.execute('UPDATE attempts SET record=? WHERE id=?',(search.encode(changed),aid))
    reject('insufficient_search_threshold_rejected',audit)
    with db:db.execute('UPDATE attempts SET record=? WHERE id=?',(search.encode(record),aid))
    assert audit()['search_coverage_complete']
    report={'checks':checks,'toy_complete_input_count':1024,'toy_candidate':known,
            'checkpoint_path':path.relative_to(ROOT).as_posix(),'global_totality_proved':False,
            'build_manifest_sha256':digest,
            'source_sha256':{p:search.sha(ROOT/p) for p in ['scripts/normal_chunk_search.py','scripts/check_normal_chunks.py']}}
    output=ROOT/'results'/args.run_date;output.mkdir(parents=True,exist_ok=True)
    (output/'normal-chunk-validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Passed',len(checks),'coverage, recovery, numerical, and rejection checks. Toy domain: 1024 inputs.')
if __name__=='__main__':main()
