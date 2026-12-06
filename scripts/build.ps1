$ErrorActionPreference = 'Stop'
$repoRoot = Split-Path -Parent $PSScriptRoot
$buildDir = Join-Path $repoRoot 'build'
New-Item -ItemType Directory -Force -Path $buildDir | Out-Null
$output = Join-Path $buildDir 'cdf.exe'
$sources = @(
    (Join-Path $repoRoot 'src/cdf.cpp'),
    (Join-Path $repoRoot 'src/main.cpp')
)
& g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -fno-fast-math -ffp-contract=off @sources -lmpfr -lgmp -o $output
if ($LASTEXITCODE -ne 0) { throw "g++ failed with exit code $LASTEXITCODE" }
Write-Output $output
