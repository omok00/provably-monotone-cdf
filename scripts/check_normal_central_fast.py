"""Build and compare the binary64-only central certificate with directed MPFR."""
from pathlib import Path
import hashlib,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]

def main():
    subprocess.run([sys.executable,'scripts/generate_normal_central_constants.py'],cwd=ROOT,check=True)
    build=ROOT/'build/normal-central-fast';build.mkdir(parents=True,exist_ok=True)
    report=ROOT/'results/2026-11-09/normal-central-fast.json'
    flags=['-O2','-fno-fast-math','-ffp-contract=off','-msse4.1','-mavx','-mfma']
    subprocess.run(['gcc',*flags,'-c',str(ROOT/'vendor/core-math/erfc.c'),'-o',str(build/'erfc.o')],check=True,cwd=ROOT)
    cpp=['normal_central_fast.cpp','normal_central_fast_tool.cpp','normal_checked.cpp','sqrt2_rounding.cpp']
    command=['g++','-std=c++17',*flags,*[str(ROOT/'src'/n) for n in cpp],str(build/'erfc.o'),
             '-lmpfr','-lgmp','-o',str(build/'normal-central-fast.exe')]
    subprocess.run(command,cwd=ROOT,check=True)
    env=os.environ.copy();env['PATH']='C:/msys64/mingw64/bin'+os.pathsep+env['PATH']
    subprocess.run([str(build/'normal-central-fast.exe'),str(report)],cwd=ROOT,env=env,check=True)
    data=json.loads(report.read_text());assert data['wrong_results']==0 and data['accepted']>70000
    assert data['outer_accepted']>10000
    cli=[]
    for argv,code,path in [(['eval','0.5','--fast-only'],0,'binary64-FMA-certificate'),
                          (['eval','-2','--fast-only'],0,'binary64-FMA-certificate'),
                          (['eval','0x1.910f7e7f3b0c7p-51'],0,'original-checked-fallback'),
                          (['eval','0x1.910f7e7f3b0c7p-51','--fast-only'],2,'no value returned'),
                          (['eval','3','--fast-only'],2,'no value returned')]:
        trial=subprocess.run([str(build/'normal-central-fast.exe'),*argv],cwd=ROOT,env=env,
                             capture_output=True,text=True)
        assert trial.returncode==code and path in trial.stdout,(argv,trial.stdout,trial.stderr)
        cli.append({'arguments':argv,'exit_code':code,'output':trial.stdout.strip()})
    data['cli_checks']=cli
    sources=[ROOT/'src'/n for n in cpp]+[ROOT/'src/normal_central_fast.hpp',ROOT/'src/normal_central_constants.hpp',
        Path(__file__),ROOT/'scripts/generate_normal_central_constants.py',ROOT/'vendor/core-math/erfc.c']
    data['source_sha256']={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    data['build_command']=command;data['timing_domain']='uniform [-2,2) and [-1,1), 3000 points each, median of five trials with rotating order, three repetitions per trial, concurrent search workers'
    data['proof_scope']='Certified returned values on |x|<=2 under the documented binary64/EFT assumptions; samples are regression checks, not an exhaustive proof.'
    report.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(report)

if __name__=='__main__':main()
