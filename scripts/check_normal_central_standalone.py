"""Link and exercise the fast certificate without MPFR, GMP or CORE-MATH."""
from pathlib import Path
import hashlib,json,os,re,subprocess
ROOT=Path(__file__).resolve().parents[1]

def main():
    folder=ROOT/'build/normal-central-fast';folder.mkdir(parents=True,exist_ok=True)
    exe=folder/'normal-central-only.exe'
    sources=[ROOT/'src/normal_central_fast.cpp',ROOT/'src/normal_central_standalone.cpp']
    command=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off','-mfma',
             *map(str,sources),'-o',str(exe)]
    subprocess.run(command,cwd=ROOT,check=True)
    imports=subprocess.check_output(['objdump','-p',str(exe)],text=True,encoding='utf-8',errors='replace')
    names=re.findall(r'DLL Name:\s*(\S+)',imports)
    assert names and not any('mpfr' in n.lower() or 'gmp' in n.lower() for n in names)
    env=os.environ.copy();env['PATH']='C:/msys64/mingw64/bin'+os.pathsep+env['PATH']
    checks=[]
    for x,code,answer in [('0.5',0,'0x1.62075e232ac77p-1'),('-2',0,None),
                          ('0',0,'0x1p-1'),('0x1.910f7e7f3b0c7p-51',2,None),
                          ('3',2,None),('nan',2,None),('garbage',1,None)]:
        run=subprocess.run([str(exe),x],cwd=ROOT,env=env,capture_output=True,text=True)
        assert run.returncode==code,(x,run.stdout,run.stderr)
        if answer is not None:assert float.fromhex(run.stdout.strip())==float.fromhex(answer)
        if code==2:assert run.stdout.strip()=='UNRESOLVED: no value returned'
        checks.append({'input':x,'exit_code':code,'stdout':run.stdout.strip(),'stderr':run.stderr.strip()})
    paths=sources+[ROOT/'src/normal_central_fast.hpp',ROOT/'src/normal_central_constants.hpp',Path(__file__)]
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    report={'build_command':command,'dll_imports':names,'links_mpfr_or_gmp':False,
            'links_core_math':False,'checks':checks,'executable_sha256':sha(exe),
            'source_sha256':{p.relative_to(ROOT).as_posix():sha(p) for p in paths},
            'global_all_input_successful_totality_proved':False}
    out=ROOT/'results/2026-11-09/normal-central-standalone.json'
    out.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('Passed seven standalone CLI checks. No MPFR/GMP or CORE-MATH linked.')
    print('DLL imports:',', '.join(names))

if __name__=='__main__':main()
