# Replace the owned middle worker, keeping all completed evidence intact.
$ErrorActionPreference = 'Stop'
$taskRoot = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$taskFolder = Join-Path $taskRoot 'results/2026-11-10/controllers'
$taskPython = (Get-Command python).Source
$taskStatusPath = Join-Path $taskRoot 'results/2026-11-03/normal-middle-campaign.json'
$taskState = Get-Content -LiteralPath $taskStatusPath -Raw | ConvertFrom-Json
$taskPreviousId = [int]$taskState.controller_pid
$taskProcess = Get-CimInstance Win32_Process -Filter "ProcessId=$taskPreviousId"
if (-not $taskProcess -or
    $taskProcess.CommandLine -notmatch 'run_normal_full_campaign\.py' -or
    $taskProcess.CommandLine -notmatch '--lane\s+middle(?:\s|$)' -or
    $taskProcess.CommandLine -notmatch '--build-dir\s+build/bacsel-selected-raw-0_999-safe-project1(?:\s|$)') {
    throw 'The recorded process is not the owned original middle controller.'
}
$taskCreated = ([DateTimeOffset]$taskProcess.CreationDate).ToUnixTimeMilliseconds()
if ([Math]::Abs($taskCreated - [double]$taskState.controller_started_unix_ns / 1e6) -gt 15000) {
    throw 'Controller PID creation time does not match the recorded owner.'
}
$taskStop = Join-Path $taskFolder 'middle-refined.stop'
if (Test-Path -LiteralPath $taskStop) { throw 'The refined controller stop file already exists.' }
Push-Location -LiteralPath $taskRoot
try {
    # Complete every review/check before interrupting the previous owned worker.
    & $taskPython -c "import sys,json;sys.path.insert(0,'scripts');import normal_chunk_search as s;from audit_normal_combined import CERTIFYING_VALIDATIONS;d,m=s.verify_build(s.ROOT/'build/bacsel-selected-raw-0_999-safe-project1-lazy-window-complete');v=json.loads((s.ROOT/CERTIFYING_VALIDATIONS[d]).read_text());assert v['build_manifest_sha256']==d and len(v['checks'])==14 and len(v['additional_safety_checks'])==21;assert all(s.sha(s.ROOT/p)==h for p,h in v['source_sha256'].items());l=json.loads((s.ROOT/'results/2026-11-10/lazy-row-lean.json').read_text());assert l['kernel_check_passed'] and l['theorem_count']==7;assert all(s.sha(s.ROOT/p)==h for p,h in l['source_sha256'].items());print('New native build, 35 checks and 7 Lean lemmas verified.')"
    if ($LASTEXITCODE -ne 0) { throw 'Refined build validation failed.' }
    $taskStamp = [DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds()
    $taskRecord = @{
        lane = 'middle'; previous_state = $taskState
        previous_command = $taskProcess.CommandLine
        previous_created_milliseconds = $taskCreated
        purpose = 'Retain completed leaves; retry only the interrupted unfinished leaf in the independent new cohort'
        all_input_successful_totality_proved = $false
    }
    $taskRecord | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $taskFolder "refinement-before-$taskStamp.json") -Encoding UTF8
    & taskkill.exe /PID $taskPreviousId /T /F
    if ($LASTEXITCODE -ne 0) { throw 'Could not stop the verified owned process tree.' }
    # Preserve the original unfinished attempt before marking it interrupted.
    $taskRecoverCode = @'
import sys
sys.path.insert(0,'scripts')
import normal_chunk_search as s
p=s.ROOT/'results/2026-11-03/normal-domain-chunks/c97a6e344275'
db=s.connect(p/'checkpoint.sqlite')
sql='SELECT a.id,a.cell,a.record FROM attempts a JOIN cells c ON c.id=a.cell '
sql+= 'WHERE c.state=? '
sql+= 'AND a.id=(SELECT max(b.id) FROM attempts b WHERE b.cell=c.id)'
records=[dict(r) for r in db.execute(sql,('running',))]
s.atomic_json(s.ROOT/'results/2026-11-10/controllers/interrupted-p1-before-refinement.json',
              {'unfinished_attempts':records,'kind':'recovery_ledger_not_a_certificate'})
with s.exclusive_lock(p/'campaign.lock'):
    s.recover(db)
db.close()
print('Unfinished attempt preserved and marked interrupted; completed leaves retained.')
'@
    $taskRecoverCode | & $taskPython -
    if ($LASTEXITCODE -ne 0) { throw 'Checkpoint recovery refused; inspect before restarting.' }
    $taskOut = Join-Path $taskFolder "middle-refined-$taskStamp.out"
    $taskErr = Join-Path $taskFolder "middle-refined-$taskStamp.err"
    $taskArgs = @('scripts/run_normal_full_campaign.py', '--lane', 'middle',
        '--build-dir', 'build/bacsel-selected-raw-0_999-safe-project1-lazy-window-complete',
        '--threads', '2', '--batch-seconds', '1800',
        '--stop-file', 'results/2026-11-10/controllers/middle-refined.stop')
    $taskNext = Start-Process -FilePath $taskPython -ArgumentList $taskArgs `
        -WorkingDirectory $taskRoot -WindowStyle Hidden -RedirectStandardOutput $taskOut `
        -RedirectStandardError $taskErr -PassThru
    $taskRecord.launcher_pid = $taskNext.Id
    $taskRecord.arguments = $taskArgs
    $taskRecord.hidden = $true
    $taskRecord.stdout = $taskOut
    $taskRecord.stderr = $taskErr
    $taskRecord.started_utc = [DateTimeOffset]::UtcNow.ToString('o')
    $taskRecord | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $taskFolder "launch-middle-refined-$taskStamp.json") -Encoding UTF8
    Write-Output "Started refined middle controller PID $($taskNext.Id)."
} finally {
    Pop-Location
}
