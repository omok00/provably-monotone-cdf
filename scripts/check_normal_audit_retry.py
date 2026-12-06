"""Exercise the audit-retry boundary without consuming production evidence."""
from pathlib import Path
import json,tempfile
import normal_chunk_search as search
from normal_audit_retry import retryable_log_read,run_with_audit_retries
ROOT=search.ROOT

def main():
    checks=[]
    cmd=['python','scripts/audit_normal_combined.py','--certifying']
    with tempfile.TemporaryDirectory(prefix='audit-retry-test-',dir=ROOT/'build') as folder:
        root=Path(folder)
        logs=root/'results/2026-11-15/normal-domain-chunks/abcdef012345'
        logs.mkdir(parents=True)
        target=logs/'evidence.out';target.write_bytes(b'')
        error='OSError: [Errno 22] Invalid argument: '+repr(str(target))
        cases=[('observed EINVAL log',cmd,error,True),
          ('hash mismatch',cmd,'AssertionError: log hash mismatch',False),
          ('missing evidence',cmd,'FileNotFoundError: '+repr(str(target)),False),
          ('native search failure',['python','scripts/normal_chunk_search.py'],error,False),
          ('invalid exception literal',cmd,'OSError: [Errno 22] Invalid argument: nope',False),
          ('later failure is authoritative',cmd,error+'\nAssertionError: changed source',False),
          ('native Done alone',cmd,'Done',False),
          ('out-of-workspace path',cmd,'OSError: [Errno 22] Invalid argument: '+repr(str(root.parent/'outside.out')),False),
          ('missing EINVAL path',cmd,'OSError: [Errno 22] Invalid argument: '+repr(str(logs/'missing.err')),False),
          ('checkpoint EINVAL',cmd,'OSError: [Errno 22] Invalid argument: '+repr(str(logs/'checkpoint.sqlite')),False)]
        for label,command,tail,expected in cases:
            assert retryable_log_read(command,tail,root)==expected,label
            checks.append(label)
        events=[];delays=[];outcomes=iter([(1,error),(0,'audit passed')])
        code=run_with_audit_retries(cmd,lambda:next(outcomes),root=root,sleep=delays.append,
            on_retry=lambda *args:events.append(args))
        assert code==0 and len(events)==1 and delays==[1]
        checks.append('transient read reruns full audit and requires success')
        calls=[];delays=[]
        def persistent():calls.append(1);return 1,error
        code=run_with_audit_retries(cmd,persistent,root=root,sleep=delays.append)
        assert code==1 and len(calls)==4 and delays==[1,2,4]
        checks.append('persistent read stops after three retries')
        calls=[];delays=[]
        def invalid():calls.append(1);return 1,'AssertionError: log hash mismatch'
        code=run_with_audit_retries(cmd,invalid,root=root,sleep=delays.append)
        assert code==1 and len(calls)==1 and not delays
        checks.append('hash mismatch fails immediately')
    result={'checks':checks,'passed':True,'all_input_successful_totality_proved':False,
      'source_sha256':{name:search.sha(ROOT/name) for name in
        ['scripts/normal_audit_retry.py','scripts/run_normal_full_campaign.py','scripts/check_normal_audit_retry.py']}}
    output=ROOT/'results/2026-11-15/normal-audit-retry-validation.json'
    search.atomic_json(output,result)
    print('Passed',len(checks),'audit retry boundary checks; failed evidence remains rejected.')

if __name__=='__main__':main()
