"""Check the analytic Chebyshev bound and both economization error lemmas."""
from pathlib import Path
import json,os,re,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    source=ROOT/'formal/Economization.lean';raw=source.read_text(encoding='utf-8')
    text=re.sub(r'/\-.*?\-/','',raw,flags=re.S);text=re.sub(r'--[^\n]*','',text)
    assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b',text)
    assert 'debug.skipKernelTC' not in text
    names=re.findall(r'(?m)^theorem\s+(\w+)',text);assert len(names)==3
    compiler=ROOT/'build/tools/lean/lean-4.19.0-windows/bin/lake.exe'
    env=os.environ.copy();env['PATH']=str(compiler.parent)+os.pathsep+env['PATH']
    run=subprocess.run([str(compiler),'env','lean',str(source)],cwd=ROOT/'formal',env=env,
                       capture_output=True,text=True,encoding='utf-8',errors='replace')
    folder=ROOT/'results/2026-11-11';folder.mkdir(exist_ok=True)
    log=folder/'economization-lean.log';log.write_text(run.stdout+run.stderr,encoding='utf-8')
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    axioms={}
    for name in names:
        full='CdfEconomization.'+name
        match=re.search(re.escape("'"+full+"'")+r' depends on axioms:\s*\[([^\]]*)\]',run.stdout)
        if match:deps={v.strip() for v in match[1].split(',') if v.strip()}
        else:
            assert "'"+full+"' does not depend on any axioms" in run.stdout;deps=set()
        assert deps<={'propext','Classical.choice','Quot.sound'};axioms[full]=sorted(deps)
    sources=[source,Path(__file__).resolve(),ROOT/'formal/lean-toolchain',ROOT/'formal/lake-manifest.json']
    search.atomic_json(folder/'economization-lean.json',{'kernel_check_passed':True,'theorem_count':3,
        'theorem_axioms':axioms,'no_admitted_proofs':True,'no_new_global_axioms':True,
        'source_sha256':{p.relative_to(ROOT).as_posix():search.sha(p) for p in sources},
        'log_sha256':search.sha(log),'cpp_source_refinement_verified':False,'global_totality_proved':False})
    print('Kernel-checked Chebyshev bound, economization bound and coefficient conversion bound.')

if __name__=='__main__':main()
