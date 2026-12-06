"""Isolate the completed-point return fix, optionally with lazy full rows."""
from pathlib import Path
import argparse,json,shutil,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--lazy',action='store_true')
    args=ap.parse_args()
    parent=ROOT/'build/bacsel-selected-raw-0_999-safe-project1'
    digest,original=search.verify_build(parent)
    target=ROOT/'build'/('bacsel-selected-raw-0_999-safe-project1'+('-lazy-window' if args.lazy else '')+'-complete')
    target.mkdir(exist_ok=False)
    for name in original['source_sha256']:shutil.copy2(parent/name,target/name)
    shutil.copy2(parent/'COPYING',target/'COPYING')
    source=target/'bacsel.c';text=source.read_text()
    marker='  }\n\n#pragma omp atomic update\n  Failures += failures;'
    assert text.count(marker)==1
    text=text.replace(marker,'  }\n\n  // The whole half-open interval was processed, even if the last SLZ\n'
        '  // trial failed and its final point was checked directly. Early\n'
        '  // incomplete exits jump past this statement to clear_and_exit.\n'
        '  mpz_set(t1_done,t1);\n  success=1;\n\n#pragma omp atomic update\n  Failures += failures;')
    source.write_text(text)
    patch_sources=[Path(__file__).resolve()]
    if args.lazy:
        adapter=ROOT/'research/bacsel_normal/selected_lll_lazy_window.cpp'
        shutil.copy2(adapter,target/'flint_wrapper.cpp');patch_sources.append(adapter)
        header=target/'fplll_wrapper.h'
        header.write_text(header.read_text()+'\nvoid PrepareLLLRow(mpz_t*,int,int,int);\nint PreparedLLLRows();\n')
        source=target/'slz.c';text=source.read_text()
        for index in ('i','j'):
            marker=f'Norm1 (ztmp, B_lll[{index}-1], ncoefs);';assert text.count(marker)==1
            text=text.replace(marker,f'PrepareLLLRow(B_lll[{index}-1],{index}-1,npols,ncoefs);\n      '+marker)
        source.write_text(text)
    for command in original['commands']:
        assert not any(a.startswith(('-DD3A2','-DNO_OVERPASS_FAILURES','-DSINBIG')) for a in command)
        subprocess.run(command,cwd=target,check=True)
    manifest={**original,'parent_build_manifest_sha256':digest,
      'completed_point_return_fix':True,'lazy_full_rows':args.lazy,
      'builder_sha256':search.sha(Path(__file__)),
      'patch_source_sha256':{p.relative_to(ROOT).as_posix():search.sha(p) for p in patch_sources},
      'source_sha256':{p.name:search.sha(p) for p in target.iterdir() if p.suffix in ('.c','.cpp','.h')},
      'executables':{name:search.sha(target/name) for name in ('bacsel-normal.exe','bacsel-survival.exe')}}
    (target/'build-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Built isolated completed-point fix:',target)

if __name__=='__main__':main()
