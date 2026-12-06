"""Retry only the observed EINVAL read of existing search-log evidence.

Every retry runs the complete audit again. No completed cell, hash mismatch,
missing evidence, native failure, or candidate certificate is bypassed.
"""
from pathlib import Path
import ast,re,time

def retryable_log_read(command,tail,root):
    if len(command)<2 or command[1]!='scripts/audit_normal_combined.py':return False
    lines=tail.rstrip().splitlines()
    if not lines:return False
    match=re.fullmatch(r"OSError: \[Errno 22\] Invalid argument: (.+)",lines[-1])
    if not match:return False
    try:
        value=ast.literal_eval(match[1])
        if not isinstance(value,str):return False
        path=Path(value).resolve()
        relative=path.relative_to((Path(root)/'results').resolve())
        if (len(relative.parts)!=4 or relative.parts[1]!='normal-domain-chunks'
            or not re.fullmatch(r'[0-9a-f]{12}',relative.parts[2])
            or path.suffix not in ('.out','.err') or not path.is_file()):return False
    except (OSError,ValueError,SyntaxError,TypeError):return False
    return True

def run_with_audit_retries(command,run_once,*,root,max_retries=3,sleep=time.sleep,on_retry=None):
    if not 0<=max_retries<=5:raise ValueError('Invalid audit retry limit')
    for attempt in range(max_retries+1):
        code,tail=run_once()
        if code==0 or attempt==max_retries or not retryable_log_read(command,tail,root):
            return code
        delay=2**attempt
        if on_retry:on_retry(attempt+1,delay,tail.rstrip().splitlines()[-1])
        sleep(delay)
    raise AssertionError('Unreachable')
