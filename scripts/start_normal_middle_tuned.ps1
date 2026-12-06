# Restart only after the previous middle controller has saved its batch.
# All old checkpoints and native evidence remain in their original cohorts.
$ErrorActionPreference = 'Stop'
$taskRoot = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$taskStatusPath = Join-Path $taskRoot 'results/2026-11-03/normal-middle-campaign.json'
$taskOldState = Get-Content -LiteralPath $taskStatusPath -Raw | ConvertFrom-Json
if ($taskOldState.stage -ne 'stopped_at_batch_boundary') {
    throw 'The previous middle controller has not completed its clean stop.'
}
$taskExisting = @(Get-CimInstance Win32_Process | Where-Object {
    $_.Name -match '^python.*\.exe$' -and
    $_.CommandLine -match 'run_normal_full_campaign\.py' -and
    $_.CommandLine -match '--lane\s+middle(?:\s|$)'
})
if ($taskExisting.Count) { throw 'A middle controller is still running.' }
$taskFolder = Join-Path $taskRoot 'results/2026-11-10/controllers'
$null = New-Item -ItemType Directory -Path $taskFolder -Force
$taskStopFile = Join-Path $taskFolder 'middle.stop'
if (Test-Path -LiteralPath $taskStopFile) { throw 'The new controller stop file already exists.' }
$taskPython = (Get-Command python).Source
Push-Location -LiteralPath $taskRoot
try {
    & $taskPython -c "import sys;sys.path.insert(0,'scripts');import normal_chunk_search as s;from audit_normal_combined import CERTIFYING_VALIDATIONS;import json;d,m=s.verify_build(s.ROOT/'build/bacsel-selected-raw-0_999-safe-project1');v=json.loads((s.ROOT/CERTIFYING_VALIDATIONS[d]).read_text());assert len(v['checks'])==14 and v['build_manifest_sha256']==d;assert all(s.sha(s.ROOT/p)==h for p,h in v['source_sha256'].items());print('Verified the new native build and its validation source pins.')"
    if ($LASTEXITCODE -ne 0) { throw 'Native build validation failed.' }
    $taskStamp = [DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds()
    $taskOut = Join-Path $taskFolder "middle-$taskStamp.out"
    $taskErr = Join-Path $taskFolder "middle-$taskStamp.err"
    $taskArgs = @('scripts/run_normal_full_campaign.py', '--lane', 'middle',
        '--build-dir', 'build/bacsel-selected-raw-0_999-safe-project1',
        '--threads', '2', '--batch-seconds', '1800',
        '--stop-file', 'results/2026-11-10/controllers/middle.stop')
    $taskProcess = Start-Process -FilePath $taskPython -ArgumentList $taskArgs `
        -WorkingDirectory $taskRoot -WindowStyle Hidden -RedirectStandardOutput $taskOut `
        -RedirectStandardError $taskErr -PassThru
    $taskRecord = @{
        lane = 'middle'; launcher_pid = $taskProcess.Id; hidden = $true
        started_utc = [DateTimeOffset]::UtcNow.ToString('o')
        previous_state = $taskOldState; arguments = $taskArgs
        stdout = $taskOut; stderr = $taskErr
        all_input_successful_totality_proved = $false
    }
    $taskRecord | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $taskFolder "launch-middle-$taskStamp.json") -Encoding UTF8
    Write-Output "Started tuned middle controller PID $($taskProcess.Id)."
} finally {
    Pop-Location
}
