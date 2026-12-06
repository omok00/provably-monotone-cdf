"""Kernel-check seven cache/full-matrix lemmas without changing the old project."""
from pathlib import Path
import json,os,re,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    source=ROOT/'formal/LazyRows.lean'
    text=source.read_text(encoding='utf-8')
    uncommented=re.sub(r'/\-.*?\-/','',text,flags=re.S)
    uncommented=re.sub(r'--[^\n]*','',uncommented)
    assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b',uncommented)
    assert 'debug.skipKernelTC' not in uncommented
    names=re.findall(r'(?m)^theorem\s+(\w+)',uncommented);assert len(names)==7
    compiler=ROOT/'build/tools/lean/lean-4.19.0-windows/bin/lake.exe'
    env=os.environ.copy();env['PATH']=str(compiler.parent)+os.pathsep+env['PATH']
    run=subprocess.run([str(compiler),'env','lean',str(source)],cwd=ROOT/'formal',env=env,
                       capture_output=True,text=True,encoding='utf-8',errors='replace')
    log=ROOT/'results/2026-11-10/lazy-row-lean.log'
    log.write_text(run.stdout+run.stderr,encoding='utf-8')
    if run.returncode:raise RuntimeError(run.stdout+run.stderr)
    axioms={}
    for name in names:
        full='CdfLazyRows.'+name
        match=re.search(re.escape("'"+full+"'")+r' depends on axioms:\s*\[([^\]]*)\]',run.stdout)
        if match:deps={x.strip() for x in match[1].split(',') if x.strip()}
        else:
            assert "'"+full+"' does not depend on any axioms" in run.stdout
            deps=set()
        assert deps<={'propext','Classical.choice','Quot.sound'},(name,deps)
        axioms[full]=sorted(deps)
    sources=[source,Path(__file__).resolve(),*sorted((ROOT/'formal/CdfProof').glob('*.lean'))]
    result={'kernel_check_passed':True,'theorem_count':len(names),'theorem_axioms':axioms,
            'no_new_global_axioms':True,'no_sorry_or_admit':True,
            'source_sha256':{p.relative_to(ROOT).as_posix():search.sha(p) for p in sources},
            'log_sha256':search.sha(log),'cpp_source_refinement_verified':False,
            'all_input_successful_totality_proved':False}
    search.atomic_json(ROOT/'results/2026-11-10/lazy-row-lean.json',result)
    print('Kernel-checked 7 lazy-row/full-matrix lemmas; no new axioms or admitted proofs.')

if __name__=='__main__':main()
