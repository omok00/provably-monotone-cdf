param(
    [Parameter(Mandatory=$true)][ValidateSet('main','tails','middle')][string]$Lane,
    [Parameter(Mandatory=$true)][string]$BuildDirectory,
    [int]$Threads = 2
)
# Switch only an identified owned controller after all new evidence is checked.
$ErrorActionPreference = 'Stop'
if ($Threads -lt 1 -or $Threads -gt 512) { throw 'Invalid thread count.' }
$taskRoot = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$taskPython = (Get-Command python).Source
$taskFolder = Join-Path $taskRoot 'results/2026-11-11/controllers'
$null = New-Item -ItemType Directory -Path $taskFolder -Force
$taskStem = if ($Lane -eq 'main') { 'full' } else { $Lane }
$taskState = Get-Content -LiteralPath (Join-Path $taskRoot "results/2026-11-03/normal-$taskStem-campaign.json") -Raw | ConvertFrom-Json
if ($taskState.stage -notin @('searching','auditing')) { throw 'Controller is outside the search phase.' }
$taskOldId = [int]$taskState.controller_pid
$taskProc = Get-CimInstance Win32_Process -Filter "ProcessId=$taskOldId"
if (-not $taskProc -or $taskProc.CommandLine -notmatch 'run_normal_full_campaign\.py') { throw 'Owned controller absent.' }
$taskCreated = ([DateTimeOffset]$taskProc.CreationDate).ToUnixTimeMilliseconds()
if ([Math]::Abs($taskCreated - [double]$taskState.controller_started_unix_ns/1e6) -gt 15000) { throw 'Controller identity changed.' }
$taskActualLane = if ($taskProc.CommandLine -match '--lane\s+(\w+)') { $Matches[1] } else { 'main' }
if ($taskActualLane -ne $Lane) { throw 'Controller lane mismatch.' }
if ($taskProc.CommandLine -notmatch '--build-dir\s+(\S+)') { throw 'Cannot identify prior build.' }
$taskOldBuild = $Matches[1]
if ($taskOldBuild -eq $BuildDirectory) { throw 'The requested build is already running.' }
$taskStop = "results/2026-11-11/controllers/$Lane-economized.stop"
if (Test-Path -LiteralPath (Join-Path $taskRoot $taskStop)) { throw 'A stop request already exists.' }
$taskCheckCode = @'
import sys,json
sys.path.insert(0,'scripts')
import normal_chunk_search as s
from audit_normal_combined import CERTIFYING_VALIDATIONS
p=(s.ROOT/sys.argv[1]).resolve()
assert p.is_relative_to((s.ROOT/'build').resolve())
d,m=s.verify_build(p)
v=json.loads((s.ROOT/CERTIFYING_VALIDATIONS[d]).read_text())
assert v['build_manifest_sha256']==d and len(v['checks'])==14
assert len(v['additional_safety_checks'])==21
assert v['independent_residual_regressions']['point_checks']==459
assert len(v['cached_recurrence_equivalence'])==2
assert sum(r['cases'] for r in v['cached_recurrence_equivalence'])==324
assert all(s.sha(s.ROOT/name)==h for name,h in v['source_sha256'].items())
lean=json.loads((s.ROOT/'results/2026-11-11/economization-lean.json').read_text())
assert lean['kernel_check_passed'] and lean['theorem_count']==3
assert all(s.sha(s.ROOT/name)==h for name,h in lean['source_sha256'].items())
from normal_economization_evidence import validate
validate(d,s.ROOT/CERTIFYING_VALIDATIONS[d])
print('Verified native build, 35 search checks, 459 residual checks, recurrence equivalence, and Lean proof.')
'@
$taskRecoverCode = @'
import sys,json
sys.path.insert(0,'scripts')
import normal_chunk_search as s
found=0
for p in (s.ROOT/'results').glob('*/normal-domain-chunks/*/checkpoint.sqlite'):
    db=s.connect(p)
    c=json.loads(db.execute('SELECT value FROM meta WHERE key=?',('config',)).fetchone()[0])
    if c['build_directory']!=sys.argv[1]:db.close();continue
    with s.exclusive_lock(p.parent/'campaign.lock'):
        records=[dict(r) for r in db.execute('SELECT * FROM cells WHERE state=?',('running',))]
        attempts=[dict(r) for cell in records for r in db.execute('SELECT * FROM attempts WHERE cell=? ORDER BY id DESC LIMIT 1',(cell['id'],))]
        ledger=s.ROOT/'results/2026-11-11/controllers'/('recovery-'+sys.argv[2]+'-'+p.parent.name+'.json')
        s.atomic_json(ledger,{'cells_before_recovery':records,'attempts_before_recovery':attempts})
        s.recover(db)
    db.close();found+=1
assert found>0
print('Prior completed evidence retained; unfinished attempts marked for retry.')
'@
Push-Location -LiteralPath $taskRoot
try {
    $taskCheckCode | & $taskPython - $BuildDirectory
    if ($LASTEXITCODE -ne 0) { throw 'New evidence preflight failed.' }
    $taskStamp = [DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds()
    $taskRecord = @{lane=$Lane;previous_state=$taskState;previous_command=$taskProc.CommandLine;new_build=$BuildDirectory;hidden=$true}
    $taskRecord | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $taskFolder "before-$Lane-$taskStamp.json") -Encoding UTF8
    & taskkill.exe /PID $taskOldId /T /F
    if ($LASTEXITCODE -ne 0) { throw 'Could not stop the owned process tree.' }
    $taskRecoverCode | & $taskPython - $taskOldBuild $Lane
    if ($LASTEXITCODE -ne 0) { throw 'Recovery refused.' }
    $taskArgs = @('scripts/run_normal_full_campaign.py','--lane',$Lane,'--build-dir',$BuildDirectory,
                  '--threads',"$Threads",'--batch-seconds','1800','--stop-file',$taskStop)
    $taskOut = Join-Path $taskFolder "$Lane-$taskStamp.out"
    $taskErr = Join-Path $taskFolder "$Lane-$taskStamp.err"
    $taskNext = Start-Process -FilePath $taskPython -ArgumentList $taskArgs `
        -WorkingDirectory $taskRoot -WindowStyle Hidden -RedirectStandardOutput $taskOut `
        -RedirectStandardError $taskErr -PassThru
    $taskRecord.launcher_pid=$taskNext.Id;$taskRecord.arguments=$taskArgs
    $taskRecord.stdout=$taskOut;$taskRecord.stderr=$taskErr
    $taskRecord.started_utc=[DateTimeOffset]::UtcNow.ToString('o')
    $taskRecord | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $taskFolder "launch-$Lane-$taskStamp.json") -Encoding UTF8
    Write-Output "Started $Lane controller PID $($taskNext.Id)."
} finally { Pop-Location }
