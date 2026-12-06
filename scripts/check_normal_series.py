"""Build and check the independent positive-series normal CDF certificate."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
SOURCES = ['scripts/check_normal_series.py',
           'src/normal_series.hpp', 'src/normal_series.cpp', 'src/normal_series_tool.cpp',
           'src/normal_checked.hpp', 'src/normal_checked.cpp', 'src/sqrt2_rounding.cpp',
           'src/sqrt2_rounding.hpp', 'src/table.hpp', 'src/table.cpp', 'vendor/core-math/erfc.c']


def main():
    build = ROOT/'build/normal-series'
    report = ROOT/'results/2026-11-02/normal-series.json'
    build.mkdir(parents=True, exist_ok=True)
    report.parent.mkdir(parents=True, exist_ok=True)
    digests = {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}
    common = ['-O2', '-fno-fast-math', '-ffp-contract=off']
    commands = [
        [shutil.which('gcc') or 'gcc', '-std=c11', *common, '-msse4.1', '-mavx', '-mfma',
         '-c', 'vendor/core-math/erfc.c', '-o', 'build/normal-series/core-erfc.o'],
        [shutil.which('g++') or 'g++', '-std=c++17', *common, '-Wall', '-Wextra', '-Werror', '-pedantic',
         'src/normal_series.cpp', 'src/normal_series_tool.cpp', 'src/normal_checked.cpp',
         'src/sqrt2_rounding.cpp', 'src/table.cpp', 'build/normal-series/core-erfc.o',
         '-lmpfr', '-lgmp', '-o', 'build/normal-series/normal-series.exe'],
    ]
    for command in commands:
        subprocess.run(command, cwd=ROOT, check=True)
    subprocess.run(['build/normal-series/normal-series.exe', 'selftest', report.relative_to(ROOT).as_posix()],
                   cwd=ROOT, check=True)
    for name, digest in digests.items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    data = json.loads(report.read_text(encoding='utf-8'))
    data['source_sha256'] = digests
    data['build_commands'] = commands
    report.write_text(json.dumps(data, indent=2)+'\n', encoding='utf-8')
    print('Report:', report)


if __name__ == '__main__':
    main()
