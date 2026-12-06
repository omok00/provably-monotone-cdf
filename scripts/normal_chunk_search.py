"""Checkpointed normal-CDF search. Completed leaves survive interruption.

Search coverage is explicitly separate from a proof of the search algorithm,
candidate-value certificates, and successful totality of the runtime CDF.
"""
from pathlib import Path
from contextlib import contextmanager
import argparse,hashlib,json,os,re,sqlite3,subprocess,tempfile,time
from run_normal_domain_search import inventory
ROOT=Path(__file__).resolve().parents[1]
DATE='2026-11-02'
if not __debug__:raise RuntimeError('Certificate checks require Python assertions; do not use -O.')

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def encode(x):return json.dumps(x,sort_keys=True,separators=(',',':'))
def atomic_json(path,obj):
    fd,name=tempfile.mkstemp(prefix=path.name+'.',suffix='.tmp',dir=path.parent)
    temp=Path(name)
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as stream:
            stream.write(json.dumps(obj,indent=2)+'\n');stream.flush();os.fsync(stream.fileno())
        for attempt in range(100):
            try:temp.replace(path);break
            except PermissionError:
                if attempt==99:raise
                time.sleep(.005)
    finally:temp.unlink(missing_ok=True)

def verify_build(folder):
    path=folder/'build-manifest.json';manifest=json.loads(path.read_text())
    for name,h in manifest.get('patch_source_sha256',{}).items():assert sha(ROOT/name)==h,name
    for name,h in manifest.get('built_source_sha256',manifest.get('source_sha256',{})).items():
        assert sha(folder/name)==h,name
    for name,h in manifest.get('executables',{}).items():assert sha(folder/name)==h,name
    return sha(path),manifest

@contextmanager
def exclusive_lock(path):
    f=path.open('a+b');f.seek(0,2)
    if f.tell()==0:f.write(b'0');f.flush()
    f.seek(0)
    if os.name=='nt':
        import msvcrt
        msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
    else:
        import fcntl
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
    try:yield
    finally:
        f.seek(0)
        if os.name=='nt':msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)
        else:fcntl.flock(f.fileno(),fcntl.LOCK_UN)
        f.close()

def connect(path):
    db=sqlite3.connect(path);db.row_factory=sqlite3.Row
    db.execute('PRAGMA journal_mode=WAL');db.execute('PRAGMA foreign_keys=ON')
    db.executescript('''
      CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY,value TEXT NOT NULL);
      CREATE TABLE IF NOT EXISTS cells(
        id INTEGER PRIMARY KEY, job TEXT NOT NULL,a INTEGER NOT NULL,b INTEGER NOT NULL,
        parent INTEGER REFERENCES cells(id),state TEXT NOT NULL,
        UNIQUE(job,a,b),CHECK(a<b));
      CREATE TABLE IF NOT EXISTS attempts(
        id INTEGER PRIMARY KEY,cell INTEGER NOT NULL REFERENCES cells(id),record TEXT NOT NULL);
      CREATE TABLE IF NOT EXISTS evidence(hash TEXT PRIMARY KEY,record TEXT NOT NULL);
      CREATE INDEX IF NOT EXISTS attempts_cell_latest ON attempts(cell,id DESC);
      CREATE INDEX IF NOT EXISTS cells_pending_order ON cells(job,a,b) WHERE state='pending';
    ''')
    return db

def process_alive(pid):
    if os.name=='nt':
        import ctypes
        from ctypes import wintypes
        kernel=ctypes.WinDLL('kernel32',use_last_error=True)
        kernel.OpenProcess.argtypes=[wintypes.DWORD,wintypes.BOOL,wintypes.DWORD]
        kernel.OpenProcess.restype=wintypes.HANDLE
        kernel.GetExitCodeProcess.argtypes=[wintypes.HANDLE,ctypes.POINTER(wintypes.DWORD)]
        kernel.CloseHandle.argtypes=[wintypes.HANDLE]
        handle=kernel.OpenProcess(0x1000,False,pid)
        if not handle:
            error=ctypes.get_last_error()
            if error==87:return False
            raise OSError(error,'Cannot safely determine whether prior search child is alive')
        try:
            code=wintypes.DWORD()
            if not kernel.GetExitCodeProcess(handle,ctypes.byref(code)):raise ctypes.WinError(ctypes.get_last_error())
            return code.value==259
        finally:kernel.CloseHandle(handle)
    try:os.kill(pid,0);return True
    except ProcessLookupError:return False

def recover(db):
    for cell in list(db.execute("SELECT * FROM cells WHERE state='running'")):
        attempt=db.execute('SELECT * FROM attempts WHERE cell=? ORDER BY id DESC LIMIT 1',(cell['id'],)).fetchone()
        if attempt is None:raise RuntimeError('Interrupted launch without child PID: inspect the previous process before recovery.')
        record=json.loads(attempt['record']);pid=record.get('child_pid')
        if pid is None or process_alive(pid):
            raise RuntimeError(f'Prior child may still be running (PID {pid}); refusing concurrent recovery.')
        record['state']='interrupted';record['exit_code']=None
        with db:
            db.execute('UPDATE attempts SET record=? WHERE id=?',(encode(record),attempt['id']))
            db.execute("UPDATE cells SET state='pending' WHERE id=?",(cell['id'],))

def init(db,config,jobs):
    row=db.execute("SELECT value FROM meta WHERE key='config'").fetchone()
    if row:assert json.loads(row[0])==config,'campaign configuration changed'
    else:
        with db:
            db.execute('INSERT INTO meta VALUES(?,?)',('config',encode(config)))
            for j in jobs:db.execute('INSERT INTO cells(job,a,b,parent,state) VALUES(?,?,?,NULL,?)',
                                    (j['id'],j['t0'],j['t1'],'pending'))

def split(db,cell,middle=None):
    a,b=cell['a'],cell['b'];assert b-a>1;mid=(a+b)//2 if middle is None else middle
    assert a<mid<b
    with db:
        assert db.execute('UPDATE cells SET state=? WHERE id=? AND state=?',
                          ('split',cell['id'],'pending')).rowcount==1
        for first,last in [(a,mid),(mid,b)]:
            db.execute('INSERT INTO cells(job,a,b,parent,state) VALUES(?,?,?,?,?)',
                       (cell['job'],first,last,cell['id'],'pending'))

def skip_covered(db,path):
    # This is scheduling ONLY. Skipped cells contribute zero to certificates.
    # The independent union auditor still requires their original evidence.
    data=json.loads(path.read_text())
    assert data['target_hardness_bits_on_searched_domain']<=180
    for item in data['per_job']:
        for first,end in item['covered_mantissa_intervals']:
            while True:
                cell=db.execute("SELECT * FROM cells WHERE job=? AND state='pending' AND a<? AND b>? LIMIT 1",
                                (item['job'],end,first)).fetchone()
                if cell is None:break
                if cell['a']<first:split(db,cell,first)
                elif end<cell['b']:split(db,cell,end)
                else:
                    with db:db.execute("UPDATE cells SET state='skipped' WHERE id=?",(cell['id'],))

def adopt_baseline(db,folder,target_m):
    latest=json.loads((ROOT/f'results/{DATE}/normal-domain-search/latest.json').read_text())
    path=ROOT/latest['coverage_file'];raw=path.read_bytes();data=json.loads(raw)
    digest=hashlib.sha256(raw).hexdigest()
    # H_target is a subset of H_baseline exactly when baseline_m <= target_m.
    if data['hardness_threshold_bits']>target_m:return
    if db.execute('SELECT 1 FROM evidence WHERE hash=?',(digest,)).fetchone():return
    build=ROOT/latest['build_manifest'];assert sha(build)==data['build_manifest_sha256']
    verify_build(build.parent)
    source=folder/'baselines'/f'{digest}.json';source.parent.mkdir(exist_ok=True)
    source.write_bytes(raw)
    record={'snapshot':source.relative_to(folder).as_posix(),'origin':path.relative_to(ROOT).as_posix(),
            'log_directory':path.parent.relative_to(ROOT).as_posix(),
            'build_manifest':build.relative_to(ROOT).as_posix()}
    # A failed verification below must never commit baseline evidence.
    verify_baseline(data,path.parent,target_m)
    with db:db.execute('INSERT INTO evidence VALUES(?,?)',(digest,encode(record)))

def option(argv,key):return argv[argv.index(key)+1]

def native_outcome(code,stderr):
    if code is None:return 'incomplete'  # A bounded timeout may be split/retried.
    if code==0 and re.search(r'^Done\s*$',stderr,re.M):return 'search_completed'
    return 'failed'  # An actual error or malformed success must stop the parent.
def candidate_values(path):
    return sorted(set(float.fromhex(x).hex() for x in re.findall(r'^\*\*\* x=([^,]+),',path.read_text(),re.M)))

def verify_record(record,logs,job,a,b,target_m):
    assert record['exit_code']==0 and record['state']=='search_completed'
    out=logs/record['stdout'];err=logs/record['stderr']
    assert sha(out)==record['stdout_sha256'] and sha(err)==record['stderr_sha256']
    assert re.search(r'^Done\s*$',err.read_text(),re.M)
    argv=record['command']
    for flag,value in [('-t0',a),('-t1',b),('-e_in',job['e_in']),('-n',53),('-nn',53)]:
        assert option(argv,flag)==str(value),(job['id'],flag)
    assert option(argv,'-rnd_mode')=='nearest'
    assert 0<=int(option(argv,'-m'))<=target_m
    assert int(option(argv,'-prec'))>=128
    expected='bacsel-normal.exe' if job['sign']=='positive' else 'bacsel-survival.exe'
    assert Path(argv[0]).name==expected
    candidates=candidate_values(out)
    assert len(re.findall(r'^\*\*\* x=',out.read_text(),re.M))==record['candidate_count']
    for x in candidates:
        u=float.fromhex(x);n,d=u.as_integer_ratio();scale=53-job['e_in']
        if scale>=0:n<<=scale
        else:d<<=-scale
        q,r=divmod(n,d);assert r==0 and a<=q<b,('out-of-range candidate',x)
    return candidates

def verify_baseline(data,logs,target_m):
    expected,required=inventory();by_id={j['id']:j for j in expected}
    assert data['required_active_inputs']==required and data['hardness_threshold_bits']<=target_m
    assert len(data['jobs'])==len(expected) and len({j['id'] for j in data['jobs']})==len(expected)
    complete={}
    for j in data['jobs']:
        canonical=by_id[j['id']]
        for key in ('t0','t1','e_in','sign','input_count'):assert j[key]==canonical[key]
        if j['state']=='search_completed':
            assert int(option(j['command'],'-m'))==data['hardness_threshold_bits']
            complete[j['id']]=verify_record(j,logs,j,j['t0'],j['t1'],target_m)
    assert data['completed_jobs']==len(complete)
    assert data['completed_search_inputs']==sum(by_id[k]['input_count'] for k in complete)
    return complete

def audit(db,folder,config,jobs,check_logs=True):
    expected={j['id']:j for j in jobs};baseline={};candidate_inputs=set()
    for row in db.execute('SELECT * FROM evidence'):
        item=json.loads(row['record']);path=folder/item['snapshot'];assert sha(path)==row['hash']
        data=json.loads(path.read_text())
        if check_logs:found=verify_baseline(data,ROOT/item['log_directory'],config['target_m'])
        else:found={j['id']:[] for j in data['jobs'] if j['state']=='search_completed'}
        baseline.update(found)
        for name,values in found.items():
            for x in values:candidate_inputs.add((-float.fromhex(x) if expected[name]['sign']=='negative' else float.fromhex(x)).hex())
    rows=list(db.execute('SELECT * FROM cells'));by_id={c['id']:c for c in rows};children={}
    for c in rows:
        assert c['job'] in expected
        if c['parent'] is not None:children.setdefault(c['parent'],[]).append(c)
    roots={c['job']:c for c in rows if c['parent'] is None}
    assert len(roots)==len(jobs) and sum(c['parent'] is None for c in rows)==len(jobs)
    visited=set();leaf_counts={j['id']:0 for j in jobs};leaf_total=0
    def visit(cell):
        nonlocal leaf_total
        assert cell['id'] not in visited;visited.add(cell['id'])
        sub=sorted(children.get(cell['id'],[]),key=lambda c:c['a'])
        if cell['state']=='split':
            assert len(sub)==2 and sub[0]['a']==cell['a'] and sub[0]['b']==sub[1]['a'] and sub[1]['b']==cell['b']
            for c in sub:assert c['job']==cell['job'];visit(c)
        else:
            assert not sub
            if cell['state']=='search_completed':
                attempt=db.execute('SELECT record FROM attempts WHERE cell=? ORDER BY id DESC LIMIT 1',(cell['id'],)).fetchone()
                assert attempt is not None;record=json.loads(attempt[0]);j=expected[cell['job']]
                assert record['cell_a']==cell['a'] and record['cell_b']==cell['b'] and record['job']==cell['job']
                assert record['executable_sha256']==config['executables'][Path(record['command'][0]).name]
                if check_logs:
                    vals=verify_record(record,folder,j,cell['a'],cell['b'],config['target_m'])
                    for x in vals:candidate_inputs.add((-float.fromhex(x) if j['sign']=='negative' else float.fromhex(x)).hex())
                leaf_counts[cell['job']]+=cell['b']-cell['a'];leaf_total+=1
            else:assert cell['state'] in ('pending','running','failed','skipped')
    for j in jobs:
        cell=roots[j['id']];assert cell['a']==j['t0'] and cell['b']==j['t1'];visit(cell)
    assert len(visited)==len(rows),'orphan cells in checkpoint'
    coverage={j['id']:(j['input_count'] if j['id'] in baseline else leaf_counts[j['id']]) for j in jobs}
    total=sum(coverage.values());required=sum(j['input_count'] for j in jobs)
    completed=[j['id'] for j in jobs if coverage[j['id']]==j['input_count']]
    return {'target_hardness_bits':config['target_m'],'fixed_runtime_precision':256,
       'baseline_complete_jobs':len(baseline),'complete_jobs':len(completed),'required_jobs':len(jobs),
       'unique_completed_search_inputs':total,'required_active_inputs':required,
       'completed_chunk_leaves':leaf_total,'per_job_completed_inputs':coverage,
       'candidate_inputs':sorted(candidate_inputs),'search_coverage_complete':total==required,
       'all_input_successful_totality_proved':False,'search_algorithm_formally_verified':False,
       'candidate_value_certification_complete':False,'logs_verified':check_logs,
       'coverage_tree_has_no_gaps_or_overlaps':True}

def choose(db,jobs,skip,last,maximum,reverse=False,center=False):
    assert not (reverse and center)
    for step in range(1,len(jobs)+1):
        index=(last+step)%len(jobs);j=jobs[index]
        if j['id'] in skip:continue
        while True:
            if center:
                pivot=(j['t0']+j['t1'])//2
                crossing=db.execute("SELECT * FROM cells WHERE job=? AND state='pending' AND a<? AND b>? LIMIT 1",
                                    (j['id'],pivot,pivot)).fetchone()
                if crossing is not None:
                    split(db,crossing,pivot);continue
                cell=db.execute("SELECT * FROM cells WHERE job=? AND state='pending' AND a>=? ORDER BY a,b LIMIT 1",
                                (j['id'],pivot)).fetchone()
                if cell is None:
                    cell=db.execute("SELECT * FROM cells WHERE job=? AND state='pending' AND b<=? ORDER BY a DESC,b DESC LIMIT 1",
                                    (j['id'],pivot)).fetchone()
            else:
                order='a DESC,b DESC' if reverse else 'a,b'
                cell=db.execute("SELECT * FROM cells WHERE job=? AND state='pending' ORDER BY "+order+" LIMIT 1",(j['id'],)).fetchone()
            if cell is None:break
            if cell['b']-cell['a']>maximum:split(db,cell);continue
            return index,j,cell
    return None

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--seconds',type=float,default=300)
    ap.add_argument('--max-chunks',type=int,default=100)
    ap.add_argument('--chunk-bits',type=int,default=40)
    ap.add_argument('--timeout',type=float,default=30)
    ap.add_argument('--threads',type=int,default=2)
    ap.add_argument('--target-m',type=int,default=180)
    ap.add_argument('--build-dir',type=Path,default=Path('build/bacsel-selected-raw-0_999-safe'))
    ap.add_argument('--run-date',default='2026-11-03')
    ap.add_argument('--skip-covered',type=Path,help='Scheduling exclusion only; never counted as proof evidence.')
    ap.add_argument('--no-baseline',action='store_true',help='Do not credit historical searches from different arithmetic builds.')
    ap.add_argument('--degree',type=int)
    ap.add_argument('--alpha',type=int)
    ap.add_argument('--initial-t',type=int)
    ap.add_argument('--min-e-in',type=int,default=-10)
    ap.add_argument('--max-e-in',type=int,default=6)
    ap.add_argument('--skip-job',action='append',default=[],help='Exclude a job already covered by separate evidence; does not mark it searched.')
    ap.add_argument('--reverse-inputs',action='store_true',help='Schedule pending cells from the high end; native intervals remain ascending.')
    ap.add_argument('--center-inputs',action='store_true',help='Start at each input-binade midpoint, then work upward and finally downward; changes only scheduling.')
    ap.add_argument('--audit',action='store_true')
    ap.add_argument('--require-complete',action='store_true')
    args=ap.parse_args()
    assert not (args.reverse_inputs and args.center_inputs)
    assert 0<=args.target_m<=187 and 1<=args.chunk_bits<=52 and args.threads>0
    assert re.fullmatch(r'\d{4}-\d{2}-\d{2}',args.run_date)
    build=(ROOT/args.build_dir).resolve();digest,manifest=verify_build(build)
    config={'schema':1,'target_m':args.target_m,'build_manifest_sha256':digest,
            'build_directory':build.relative_to(ROOT).as_posix(),'precision':384,
            'executables':manifest['executables']}
    if args.no_baseline:config['baseline_policy']='disabled'
    fingerprint=hashlib.sha256(encode(config).encode()).hexdigest()[:12]
    folder=ROOT/f'results/{args.run_date}/normal-domain-chunks'/fingerprint;folder.mkdir(parents=True,exist_ok=True)
    jobs,required=inventory();db=connect(folder/'checkpoint.sqlite');init(db,config,jobs)
    atomic_json(folder.parent/'latest.json',{'directory':folder.relative_to(ROOT).as_posix(),'configuration':config})
    if args.audit:
        result=audit(db,folder,config,jobs);atomic_json(folder/'coverage.json',result)
        print(json.dumps({k:v for k,v in result.items() if k not in ('per_job_completed_inputs','candidate_inputs')},indent=2))
        return 2 if args.require_complete and not result['search_coverage_complete'] else 0
    assert args.seconds>0 and args.max_chunks>=0 and args.timeout>0
    with exclusive_lock(folder/'campaign.lock'):
        # A fresh writer never overwrites an interrupted attempt's logs.
        # Refuse recovery of live children; no PID-based kill is attempted.
        recover(db)
        if not args.no_baseline:adopt_baseline(db,folder,args.target_m)
        if args.skip_covered:skip_covered(db,(ROOT/args.skip_covered).resolve())
        first=audit(db,folder,config,jobs);atomic_json(folder/'coverage.json',first)
        # Only this locked writer mutates the partition. Progress counters are
        # cheap; an independent full tree/log audit remains mandatory at exit.
        counts=dict(first['per_job_completed_inputs']);total=first['unique_completed_search_inputs']
        started=time.monotonic();done=0;last=-1;fatal=False
        env=os.environ.copy();env['PATH']=str(ROOT/'build/bacsel-deps/mingw64/bin')+os.pathsep+env['PATH'];env['OPENBLAS_NUM_THREADS']='1'
        while done<args.max_chunks and time.monotonic()-started<args.seconds:
            if not args.no_baseline:
                adopt_baseline(db,folder,args.target_m)
                current=audit(db,folder,config,jobs,False)
                counts=dict(current['per_job_completed_inputs']);total=current['unique_completed_search_inputs']
            skip=set(args.skip_job)|{j['id'] for j in jobs if counts[j['id']]==j['input_count'] or not args.min_e_in<=j['e_in']<=args.max_e_in}
            selected=choose(db,jobs,skip,last,1<<args.chunk_bits,reverse=args.reverse_inputs,center=args.center_inputs)
            if selected is None:break
            last,j,cell=selected;e=j['e_in']
            degree,alpha,t=(1,1,min(48,17-e)) if e<=-25 else (2,2,min(47,(106-3*e)//4)) if e<=-11 else (3,2,min(44,33-e)) if e<=-5 else (9,4,33)
            if e==-5:degree,alpha,t=9,4,38
            if e>0 and j['sign']=='negative':t=33-2*e
            # Near underflow F/g loses about forty bits. With t=21 the top
            # integer Taylor coefficient can vanish and trigger point scans.
            # A larger starting cell retains that coefficient; SLZ still checks
            # the same full norm and may shrink the cell without dropping inputs.
            if e==6 and j['sign']=='negative':
                # The largest |x| in this e=6 cell is below 37.5 once b is
                # below 75*2^46. There the p=53 output is normal, and the
                # smaller pilot-tested initial cell avoids repeated failures.
                # Both choices retain the same checked native algorithm.
                t=25 if cell['b']<=75*2**46 else 29
            if e==4 and j['sign']=='negative':t=27
            if e==5 and j['sign']=='negative':t=25
            degree=args.degree or degree;alpha=args.alpha or alpha
            if args.initial_t is not None:t=args.initial_t
            exe=build/('bacsel-normal.exe' if j['sign']=='positive' else 'bacsel-survival.exe')
            assert sha(exe)==config['executables'][exe.name]
            cmd=[str(exe),'-rnd_mode','nearest','-prec','384','-n','53','-nn','53','-m',str(args.target_m),
                 '-e_in',str(e),'-t0',str(cell['a']),'-t1',str(cell['b']),'-t',str(t),'-d',str(degree),
                 '-alpha',str(alpha),'-nthreads',str(args.threads),'-v']
            stamp=time.time_ns();stem=f'{j["id"]}-{cell["a"]}-{cell["b"]}-{stamp}'
            out=folder/(stem+'.out');err=folder/(stem+'.err');begin=time.monotonic()
            launching={'command':cmd,'stdout':out.name,'stderr':err.name,'state':'launching',
                       'cell_a':cell['a'],'cell_b':cell['b'],'job':j['id'],'child_pid':None,
                       'runner_sha256':sha(Path(__file__))}
            with db:
                db.execute("UPDATE cells SET state='running' WHERE id=?",(cell['id'],))
                attempt_id=db.execute('INSERT INTO attempts(cell,record) VALUES(?,?)',(cell['id'],encode(launching))).lastrowid
            interrupted=False
            with out.open('w') as stdout,err.open('w') as stderr:
                try:p=subprocess.Popen(cmd,cwd=build,env=env,stdout=stdout,stderr=stderr)
                except OSError:
                    launching['state']='launch_failed'
                    with db:
                        db.execute('UPDATE attempts SET record=? WHERE id=?',(encode(launching),attempt_id))
                        db.execute("UPDATE cells SET state='pending' WHERE id=?",(cell['id'],))
                    raise
                launching.update(state='running',child_pid=p.pid)
                with db:db.execute('UPDATE attempts SET record=? WHERE id=?',(encode(launching),attempt_id))
                try:code=p.wait(timeout=min(args.timeout,max(.1,args.seconds-(time.monotonic()-started))))
                except subprocess.TimeoutExpired:p.terminate();p.wait();code=None
                except KeyboardInterrupt:p.terminate();p.wait();code=None;interrupted=True
                # Persist native evidence before a SQLite transaction can
                # publish this attempt as completed, including across reboot.
                stdout.flush();stderr.flush();os.fsync(stdout.fileno());os.fsync(stderr.fileno())
            record={'command':cmd,'stdout':out.name,'stderr':err.name,'stdout_sha256':sha(out),
                    'stderr_sha256':sha(err),'executable_sha256':sha(exe),'exit_code':code,
                    'elapsed_seconds':time.monotonic()-begin,'child_pid':p.pid,
                    'cell_a':cell['a'],'cell_b':cell['b'],'job':j['id'],
                    'runner_sha256':launching['runner_sha256'],
                    'candidate_count':len(re.findall(r'^\*\*\* x=',out.read_text(),re.M)),
                    'state':native_outcome(code,err.read_text())}
            success=record['state']=='search_completed'
            fatal=record['state']=='failed'
            if success:verify_record(record,folder,j,cell['a'],cell['b'],args.target_m)
            with db:
                db.execute('UPDATE attempts SET record=? WHERE id=?',(encode(record),attempt_id))
                db.execute('UPDATE cells SET state=? WHERE id=?',('search_completed' if success else 'failed' if fatal else 'pending',cell['id']))
            if success:
                done+=1;counts[j['id']]+=cell['b']-cell['a'];total+=cell['b']-cell['a']
            elif not fatal and not interrupted and cell['b']-cell['a']>1:split(db,db.execute('SELECT * FROM cells WHERE id=?',(cell['id'],)).fetchone())
            atomic_json(folder/'progress.json',{'kind':'writer_progress_not_a_coverage_certificate',
                'unique_completed_search_inputs':total,'per_job_completed_inputs':counts,
                'new_completed_chunks':done,'elapsed_seconds':time.monotonic()-started,
                'all_input_successful_totality_proved':False})
            print(('DONE' if success else 'INCOMPLETE'),j['id'],cell['b']-cell['a'],
                  'seconds',round(record['elapsed_seconds'],3),'completed chunks',done,
                  'unique searched',total,flush=True)
            if interrupted or fatal:break
        if not args.no_baseline:adopt_baseline(db,folder,args.target_m)
        final=audit(db,folder,config,jobs);atomic_json(folder/'coverage.json',final)
        if args.no_baseline:
            assert final['per_job_completed_inputs']==counts
            assert final['unique_completed_search_inputs']==total
        print('Verified checkpoint:',folder,'complete jobs',final['complete_jobs'],'/',len(jobs),flush=True)
        return 1 if fatal else 0

if __name__=='__main__':raise SystemExit(main())
