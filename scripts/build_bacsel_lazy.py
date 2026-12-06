"""Build an isolated lazy-row variant; never overwrite a running native build."""
from pathlib import Path
import json,shutil,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    parent=ROOT/'build/bacsel-selected-raw-0_999-safe-project1'
    digest,original=search.verify_build(parent)
    target=ROOT/'build/bacsel-selected-raw-0_999-safe-project1-lazy'
    target.mkdir(exist_ok=False)
    for name in original['source_sha256']:
        shutil.copy2(parent/name,target/name)
    shutil.copy2(parent/'COPYING',target/'COPYING')
    adapter=ROOT/'research/bacsel_normal/selected_lll_lazy.cpp'
    shutil.copy2(adapter,target/'flint_wrapper.cpp')
    header=target/'fplll_wrapper.h'
    header.write_text(header.read_text()+'\nvoid PrepareLLLRow(mpz_t*,int,int,int);\nint PreparedLLLRows();\n')
    source=target/'slz.c';text=source.read_text()
    for index in ('i','j'):
        marker=f'Norm1 (ztmp, B_lll[{index}-1], ncoefs);'
        assert text.count(marker)==1
        text=text.replace(marker,f'PrepareLLLRow(B_lll[{index}-1],{index}-1,npols,ncoefs);\n      '+marker)
    source.write_text(text)
    # The alternate D3A2 reconstruction reads rows before Norm1; it is excluded.
    for command in original['commands']:
        assert not any(a.startswith('-DD3A2') for a in command)
        subprocess.run(command,cwd=target,check=True)
    manifest={**original,'parent_build_manifest_sha256':digest,'lazy_full_rows':True,
      'builder_sha256':search.sha(Path(__file__)),
      'proof_requirement':'Prepare every read row as the complete U*A row; check the full norm and independently verify every used row. No LLL-quality or unimodularity assumption.',
      'patch_source_sha256':{p.relative_to(ROOT).as_posix():search.sha(p) for p in [Path(__file__).resolve(),adapter]},
      'source_sha256':{p.name:search.sha(p) for p in target.iterdir() if p.suffix in ('.c','.cpp','.h')},
      'executables':{name:search.sha(target/name) for name in ('bacsel-normal.exe','bacsel-survival.exe')}}
    (target/'build-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Built isolated lazy-row variant:',target)

if __name__=='__main__':main()
