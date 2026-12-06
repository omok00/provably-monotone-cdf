"""Revoke damaged completed leaves for recomputation; never repair their hashes.

Use --quarantine after inspecting an interruption. Original attempt records and
files are retained, and a durable ledger is written before any state is changed.
"""
from pathlib import Path
import argparse,json,time
import normal_chunk_search as search
ROOT=search.ROOT

def scan(db,folder):
    damaged=[];checked=0
    for cell in db.execute("SELECT * FROM cells WHERE state='search_completed'").fetchall():
        attempt=db.execute('SELECT id,record FROM attempts WHERE cell=? ORDER BY id DESC LIMIT 1',(cell['id'],)).fetchone()
        assert attempt is not None
        record=json.loads(attempt['record']);changes=[];checked+=1
        for kind in ('stdout','stderr'):
            path=folder/record[kind]
            actual=search.sha(path) if path.is_file() else None
            if actual!=record[kind+'_sha256']:
                changes.append({'kind':kind,'path':record[kind],
                    'expected_sha256':record[kind+'_sha256'],'actual_sha256':actual})
        if changes:damaged.append({'cell':dict(cell),'attempt_id':attempt['id'],
            'original_record':record,'changed_artifacts':changes})
    return checked,damaged

def quarantine(db,damaged,ledger):
    report={'state':'planned_revocation','damaged_leaves':damaged,
            'new_coverage_evidence':False,'original_attempts_preserved':True}
    search.atomic_json(ledger,report)
    with db:
        for item in damaged:
            cell=item['cell']
            current=db.execute('SELECT record FROM attempts WHERE id=?',(item['attempt_id'],)).fetchone()
            assert json.loads(current['record'])==item['original_record']
            assert db.execute("UPDATE cells SET state='pending' WHERE id=? AND state='search_completed'",
                              (cell['id'],)).rowcount==1
    report['state']='revoked_pending_recomputation';search.atomic_json(ledger,report)
    return report

def startup_failures(db,folder):
    """Select only recorded DLL initialization failures with intact empty logs."""
    selected=[]
    config=json.loads(db.execute("SELECT value FROM meta WHERE key='config'").fetchone()[0])
    for cell in db.execute("SELECT * FROM cells WHERE state='failed'").fetchall():
        attempt=db.execute('SELECT id,record FROM attempts WHERE cell=? ORDER BY id DESC LIMIT 1',
                           (cell['id'],)).fetchone()
        assert attempt is not None
        record=json.loads(attempt['record'])
        if record.get('state')!='failed' or record.get('exit_code')!=0xC0000142:
            continue
        assert record.get('candidate_count')==0
        assert record['executable_sha256']==config['executables'][Path(record['command'][0]).name]
        for kind in ('stdout','stderr'):
            path=folder/record[kind]
            assert path.is_file() and path.stat().st_size==0
            assert search.sha(path)==record[kind+'_sha256']
        selected.append({'cell':dict(cell),'attempt_id':attempt['id'],'original_record':record})
    return selected

def requeue_startup_failures(db,selected,ledger):
    report={'state':'planned_startup_retry','startup_failures':selected,
        'reason':'Native Windows DLL initialization failed (0xC0000142) before producing output.',
        'new_coverage_evidence':False,'original_attempts_preserved':True}
    search.atomic_json(ledger,report)
    with db:
        for item in selected:
            current=db.execute('SELECT record FROM attempts WHERE id=?',(item['attempt_id'],)).fetchone()
            assert json.loads(current['record'])==item['original_record']
            assert db.execute("UPDATE cells SET state='pending' WHERE id=? AND state='failed'",
                              (item['cell']['id'],)).rowcount==1
    report['state']='startup_retry_pending_recomputation';search.atomic_json(ledger,report)
    return report

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--quarantine',action='store_true')
    ap.add_argument('--retry-startup-failures',action='store_true',
                    help='Requeue only intact, empty-log 0xC0000142 failures; retain original attempts.')
    ap.add_argument('--campaign-date',default='2026-11-03')
    ap.add_argument('--recovery-date',default='2026-11-04');args=ap.parse_args()
    output=ROOT/'results'/args.recovery_date/'reboot-recovery';output.mkdir(parents=True,exist_ok=True)
    reports=[]
    for checkpoint in sorted((ROOT/'results'/args.campaign_date/'normal-domain-chunks').glob('*/checkpoint.sqlite')):
        folder=checkpoint.parent
        with search.exclusive_lock(folder/'campaign.lock'):
            db=search.connect(checkpoint)
            config=json.loads(db.execute("SELECT value FROM meta WHERE key='config'").fetchone()[0])
            digest,_=search.verify_build(ROOT/config['build_directory'])
            assert digest==config['build_manifest_sha256']
            checked,damaged=scan(db,folder)
            ledger=output/(folder.name+'-'+str(time.time_ns())+'.json')
            if args.quarantine and damaged:quarantine(db,damaged,ledger)
            else:search.atomic_json(ledger,{'state':'scan_only','checked_leaves':checked,'damaged_leaves':damaged})
            retries=[]
            if args.retry_startup_failures:
                retries=startup_failures(db,folder)
                if retries:
                    retry_ledger=output/(folder.name+'-startup-'+str(time.time_ns())+'.json')
                    requeue_startup_failures(db,retries,retry_ledger)
            reports.append({'cohort':folder.name,'checked_leaves':checked,'damaged_leaves':len(damaged),
                'revoked_leaves':len(damaged) if args.quarantine else 0,
                'startup_failures_requeued':len(retries),'ledger':ledger.relative_to(ROOT).as_posix()})
            db.close();print(folder.name,'checked',checked,'damaged',len(damaged),
                            'startup retries',len(retries),flush=True)
    search.atomic_json(output/'summary.json',{'cohorts':reports,'original_attempts_preserved':True,
        'all_input_successful_totality_proved':False})

if __name__=='__main__':main()
