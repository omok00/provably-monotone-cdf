"""Compare live writer counters to an independent full SQLite/log audit."""
from pathlib import Path
import argparse,json,time
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cohort',default='results/2026-11-03/normal-domain-chunks/d39515f4eb5d')
    ap.add_argument('--timeout',type=float,default=360)
    args=ap.parse_args();folder=ROOT/args.cohort;end=time.monotonic()+args.timeout
    db=search.connect(folder/'checkpoint.sqlite')
    config=json.loads(db.execute("SELECT value FROM meta WHERE key='config'").fetchone()[0])
    digest,_=search.verify_build(ROOT/config['build_directory']);assert digest==config['build_manifest_sha256']
    jobs,_=search.inventory()
    while time.monotonic()<end:
        initial=(folder/'progress.json').read_bytes();progress=json.loads(initial)
        db.execute('BEGIN')
        audited=search.audit(db,folder,config,jobs)
        db.commit()
        # Both snapshots may be historical by now. Equality of their counters
        # is what matters; the live writer need not remain paused for the audit.
        if audited['per_job_completed_inputs']!=progress['per_job_completed_inputs']:
            time.sleep(.25);continue
        assert audited['logs_verified'] and audited['coverage_tree_has_no_gaps_or_overlaps']
        assert audited['per_job_completed_inputs']==progress['per_job_completed_inputs']
        assert audited['unique_completed_search_inputs']==progress['unique_completed_search_inputs']
        dest=ROOT/'results/2026-11-03';archive=dest/'normal-progress-validation-inputs'
        archive.mkdir(parents=True,exist_ok=True);snapshots={}
        for label,value in [('progress',progress),('independent-audit',audited)]:
            raw=(json.dumps(value,indent=2)+'\n').encode()
            import hashlib
            h=hashlib.sha256(raw).hexdigest();path=archive/(label+'-'+h[:16]+'.json')
            if path.exists():assert path.read_bytes()==raw
            else:path.write_bytes(raw)
            snapshots[label]={'path':path.relative_to(ROOT).as_posix(),'sha256':h}
        report={'progress_matches_independent_full_tree_and_log_audit':True,
            'new_completed_chunks_in_observed_batch':progress['new_completed_chunks'],
            'snapshots':snapshots,'source_sha256':{name:search.sha(ROOT/name) for name in
                ['scripts/normal_chunk_search.py','scripts/check_normal_progress.py']},
            'global_totality_proved':False}
        search.atomic_json(dest/'normal-progress-validation.json',report)
        print('Writer counters match independent full audit; immutable snapshots saved.',flush=True)
        db.close();return
    db.close();raise RuntimeError('No stable completed-batch observation within the allotted time.')

if __name__=='__main__':main()
