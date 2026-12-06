"""Build an isolated degree-nine search with a certified economized polynomial."""
from pathlib import Path
import json,shutil,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    parent=ROOT/'build/bacsel-selected-raw-0_999-safe-project1-lazy-window-complete'
    digest,original=search.verify_build(parent)
    target=ROOT/'build/bacsel-economized-d9';target.mkdir(exist_ok=False)
    for name in original['source_sha256']:shutil.copy2(parent/name,target/name)
    shutil.copy2(parent/'COPYING',target/'COPYING')
    extra=ROOT/'research/bacsel_normal/normal_economized.hpp'
    shutil.copy2(extra,target/extra.name)
    source=target/'normal.h';text=source.read_text()
    marker='inline void taylor(';assert text.count(marker)==1
    text=text.replace(marker,'inline void taylor_original(')
    marker='\n}\n#ifdef NORMAL_SURVIVAL\n#define NAME';assert text.count(marker)==1
    text=text.replace(marker,'\n}\n#include "normal_economized.hpp"\n#ifdef NORMAL_SURVIVAL\n#define NAME')
    source.write_text(text)
    source=target/'taylor.c';text=source.read_text()
    marker='  unsigned long i;';assert text.count(marker)==1
    text=text.replace(marker,'  d = normal_search::approximation_degree(d);\n'+marker)
    source.write_text(text)
    # Independently derive the two integer Chebyshev polynomials before build.
    prev,cur=[1],[0,1];polynomials={1:cur}
    for n in range(2,12):
        nxt=[0]*(n+1)
        for j,c in enumerate(cur):nxt[j+1]+=2*c
        for j,c in enumerate(prev):nxt[j]-=c
        prev,cur=cur,nxt;polynomials[n]=cur
    for n in (10,11):
        import re
        found=re.search(r'chebyshev'+str(n)+r'\[12\]=\{([^}]*)\}',extra.read_text())
        values=[int(v) for v in found[1].split(',')]
        assert values==polynomials[n]+[0]*(11-n)
        assert values[n]==2**(n-1)
    for command in original['commands']:subprocess.run(command,cwd=target,check=True)
    manifest={**original,'parent_build_manifest_sha256':digest,'economized_degree9':True,
      'analytic_taylor_degree_for_slz9':11,'final_slz_degree':9,
      'builder_sha256':search.sha(Path(__file__)),
      'patch_source_sha256':{**original.get('patch_source_sha256',{}),
          **{p.relative_to(ROOT).as_posix():search.sha(p) for p in [Path(__file__).resolve(),extra]}},
      'source_sha256':{p.name:search.sha(p) for p in target.iterdir() if p.suffix in ('.c','.cpp','.h','.hpp')},
      'executables':{name:search.sha(target/name) for name in ('bacsel-normal.exe','bacsel-survival.exe')}}
    (target/'build-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Built isolated economized degree-nine search:',target)

if __name__=='__main__':main()
