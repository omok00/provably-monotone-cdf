# Preserve completed leaves and reduce repeated auditing of the two outer lanes.
$ErrorActionPreference = 'Stop'
$taskRoot = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$taskPython = (Get-Command python).Source
$taskFolder = Join-Path $taskRoot 'results/2026-11-10/controllers'
$taskPlan = @(
    @{ lane='main'; stem='full'; cohort='d39515f4eb5d'; build='build/bacsel-selected-raw-0_999-safe-project2' },
    @{ lane='tails'; stem='tails'; cohort='6a64e7db05b2'; build='build/bacsel-selected-raw-0_999-safe-project2-tails' }
)
foreach ($taskItem in $taskPlan) {
    $taskPath = Join-Path $taskRoot "results/2026-11-03/normal-$($taskItem.stem)-campaign.json"
    $taskItem.state = Get-Content -LiteralPath $taskPath -Raw | ConvertFrom-Json
    $taskOldId = [int]$taskItem.state.controller_pid
    $taskProc = Get-CimInstance Win32_Process -Filter "ProcessId=$taskOldId"
    if (-not $taskProc -or $taskProc.CommandLine -notmatch 'run_normal_full_campaign\.py') {
        throw "The owned $($taskItem.lane) controller is absent."
    }
    $taskCreated = ([DateTimeOffset]$taskProc.CreationDate).ToUnixTimeMilliseconds()
    if ([Math]::Abs($taskCreated - [double]$taskItem.state.controller_started_unix_ns/1e6) -gt 15000) {
        throw 'Controller PID identity changed.'
    }
    $taskActualLane = if ($taskProc.CommandLine -match '--lane\s+(\w+)') { $Matches[1] } else { 'main' }
    if ($taskActualLane -ne $taskItem.lane -or $taskProc.CommandLine -match '--batch-seconds\s+1800') {
        throw 'Unexpected lane or already retuned controller.'
    }
    $taskItem.stop = "results/2026-11-10/controllers/$($taskItem.lane)-long-batch.stop"
    if (Test-Path -LiteralPath (Join-Path $taskRoot $taskItem.stop)) { throw 'Stop request already present.' }
    $taskItem.command = $taskProc.CommandLine
}
$taskCode = @'
import sys,json
sys.path.insert(0,'scripts')
import normal_chunk_search as s
from audit_normal_combined import CERTIFYING_VALIDATIONS
p=s.ROOT/'results/2026-11-03/normal-domain-chunks'/sys.argv[1]
db=s.connect(p/'checkpoint.sqlite')
c=json.loads(db.execute('SELECT value FROM meta WHERE key=?',('config',)).fetchone()[0])
assert c['build_directory']==sys.argv[2]
d,m=s.verify_build(s.ROOT/c['build_directory'])
v=json.loads((s.ROOT/CERTIFYING_VALIDATIONS[d]).read_text())
assert len(v['checks'])==14 and v['build_manifest_sha256']==d
assert all(s.sha(s.ROOT/name)==h for name,h in v['source_sha256'].items())
if sys.argv[3]=='recover':
    records=[dict(r) for r in db.execute('SELECT * FROM cells WHERE state=?',('running',))]
    attempts=[dict(r) for cell in records for r in db.execute('SELECT * FROM attempts WHERE cell=? ORDER BY id DESC LIMIT 1',(cell['id'],))]
    s.atomic_json(s.ROOT/'results/2026-11-10/controllers'/('outer-recovery-'+sys.argv[1]+'.json'),
                  {'cells_before_recovery':records,'unfinished_attempts_before_recovery':attempts})
    with s.exclusive_lock(p/'campaign.lock'):s.recover(db)
db.close()
'@
Push-Location -LiteralPath $taskRoot
try {
    foreach ($taskItem in $taskPlan) {
        $taskCode | & $taskPython - $taskItem.cohort $taskItem.build 'check'
        if ($LASTEXITCODE -ne 0) { throw 'Native source-pin preflight failed.' }
    }
    $taskStamp = [DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds()
    $taskPlan | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $taskFolder "outer-before-$taskStamp.json") -Encoding UTF8
    foreach ($taskItem in $taskPlan) {
        & taskkill.exe /PID ([int]$taskItem.state.controller_pid) /T /F
        if ($LASTEXITCODE -ne 0) { throw 'Could not stop the owned controller tree.' }
        $taskCode | & $taskPython - $taskItem.cohort $taskItem.build 'recover'
        if ($LASTEXITCODE -ne 0) { throw 'Unfinished child recovery refused.' }
        $taskOut = Join-Path $taskFolder "$($taskItem.lane)-long-$taskStamp.out"
        $taskErr = Join-Path $taskFolder "$($taskItem.lane)-long-$taskStamp.err"
        $taskArgs = @('scripts/run_normal_full_campaign.py','--lane',$taskItem.lane,
            '--build-dir',$taskItem.build,'--threads','4','--batch-seconds','1800',
            '--stop-file',$taskItem.stop)
        $taskNext = Start-Process -FilePath $taskPython -ArgumentList $taskArgs `
            -WorkingDirectory $taskRoot -WindowStyle Hidden -RedirectStandardOutput $taskOut `
            -RedirectStandardError $taskErr -PassThru
        $taskItem.launcher_pid = $taskNext.Id
        $taskItem.arguments = $taskArgs
        $taskItem.stdout = $taskOut
        $taskItem.stderr = $taskErr
        Write-Output "Started $($taskItem.lane) controller PID $($taskNext.Id) with 1800-second batches."
    }
    @{hidden=$true;started_utc=[DateTimeOffset]::UtcNow.ToString('o');controllers=$taskPlan} |
        ConvertTo-Json -Depth 10 | Set-Content -LiteralPath (Join-Path $taskFolder "launch-outer-long-$taskStamp.json") -Encoding UTF8
} finally {
    Pop-Location
}
