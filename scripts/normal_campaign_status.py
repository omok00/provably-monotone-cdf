"""Report actual controller liveness rather than trusting cached stage names."""
from datetime import datetime, timezone
from pathlib import Path
import argparse,json,re,subprocess

ROOT=Path(__file__).resolve().parents[1]


def classify(state,process,lane):
    if not state.get('controller_pid') or not state.get('controller_started_unix_ns'):
        return False,'unverified_legacy_status'
    if process is None:
        return False,'stopped_stale_status'
    cmd=process['CommandLine'] or ''
    actual_lane=(re.search(r'--lane\s+(\w+)',cmd) or [None,'main'])[1]
    if ('run_normal_full_campaign.py' not in cmd or actual_lane!=lane
        or abs(process['CreatedMilliseconds']-state['controller_started_unix_ns']/1e6)>15000):
        return False,'pid_identity_mismatch'
    return True,state['stage']


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-date',default='2026-11-03')
    parser.add_argument('--output',type=Path)
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test:
        state={'controller_pid':12,'controller_started_unix_ns':100000000000,'stage':'searching'}
        process={'CommandLine':'python scripts/run_normal_full_campaign.py --lane middle','CreatedMilliseconds':100000}
        assert classify(state,None,'middle')==(False,'stopped_stale_status')
        assert classify(state,process,'middle')==(True,'searching')
        assert classify(state,process,'main')==(False,'pid_identity_mismatch')
        process['CreatedMilliseconds']=1
        assert classify(state,process,'middle')==(False,'pid_identity_mismatch')
        assert classify({'stage':'searching'},None,'main')==(False,'unverified_legacy_status')
        print('Passed stale-state, legacy-state, lane-identity, and PID-reuse checks.')
        return
    command=r'''
    [Console]::OutputEncoding = [System.Text.UTF8Encoding]::new($false)
    @(Get-CimInstance Win32_Process -Filter "Name='python3.11.exe' OR Name='python.exe' OR Name='bacsel-survival.exe' OR Name='bacsel-normal.exe'" | ForEach-Object {
      [PSCustomObject]@{ProcessId=$_.ProcessId;ParentProcessId=$_.ParentProcessId;Name=$_.Name;CommandLine=$_.CommandLine;CreatedMilliseconds=([DateTimeOffset]$_.CreationDate).ToUnixTimeMilliseconds()}
    }) | ConvertTo-Json -Compress
    '''
    result=subprocess.run(['powershell','-NoProfile','-Command',command],capture_output=True,
                          text=True,encoding='utf-8',check=True)
    processes=json.loads(result.stdout)
    if isinstance(processes,dict):processes=[processes]
    by_pid={p['ProcessId']:p for p in processes}
    rows=[]
    for lane,stem in [('main','normal-full-campaign'),('tails','normal-tails-campaign'),('middle','normal-middle-campaign')]:
        path=ROOT/'results'/args.run_date/(stem+'.json')
        if not path.exists():continue
        state=json.loads(path.read_text());pid=state.get('controller_pid')
        alive,stage=classify(state,by_pid.get(pid),lane)
        children=[p for p in processes if p['ParentProcessId']==pid] if alive else []
        rows.append({'lane':lane,'controller_pid':pid,'identity_verified_alive':alive,
                     'effective_stage':stage,'cached_stage':state['stage'],
                     'children':[{'pid':p['ProcessId'],'name':p['Name'],
                                  'stage':'audit' if 'audit_normal_combined.py' in (p['CommandLine'] or '') else 'batch'}
                                 for p in children]})
        print(lane,'PID',pid,stage,'verified_alive='+str(alive),flush=True)
    output={'recorded_utc':datetime.now(timezone.utc).isoformat(),'controllers':rows,
            'kind':'runtime_liveness_snapshot_not_a_numerical_certificate'}
    if args.output:
        target=ROOT/args.output;target.parent.mkdir(parents=True,exist_ok=True)
        target.write_text(json.dumps(output,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':main()
