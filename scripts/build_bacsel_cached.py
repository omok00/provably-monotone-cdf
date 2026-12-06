"""Build a recurrence-cache control and an economized variant in isolated folders."""
from pathlib import Path
import argparse,json,shutil,subprocess
import normal_chunk_search as search
ROOT=search.ROOT

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--economized',action='store_true')
    args=ap.parse_args()
    parent=ROOT/'build/bacsel-selected-raw-0_999-safe-project1-lazy-window-complete'
    digest,original=search.verify_build(parent)
    target=ROOT/'build'/('bacsel-economized-cached-d9' if args.economized else 'bacsel-taylor-cached-d9')
    target.mkdir(exist_ok=False)
    for name in original['source_sha256']:shutil.copy2(parent/name,target/name)
    shutil.copy2(parent/'COPYING',target/'COPYING')
    extras=[ROOT/'research/bacsel_normal/normal_cached_taylor.hpp']
    if args.economized:extras.append(ROOT/'research/bacsel_normal/normal_economized.hpp')
    for p in extras:shutil.copy2(p,target/p.name)
    source=target/'normal.h';text=source.read_text()
    assert text.count('inline void taylor(')==1
    text=text.replace('inline void taylor(','inline void taylor_uncached(')
    marker='\n}\n#ifdef NORMAL_SURVIVAL\n#define NAME';assert text.count(marker)==1
    insert='\n}\n'
    if args.economized:insert+='#define NORMAL_ECONOMIZATION_ENABLED 1\n'
    insert+='#include "normal_cached_taylor.hpp"\n'
    if args.economized:insert+='#include "normal_economized.hpp"\n'
    text=text.replace(marker,insert+'#ifdef NORMAL_SURVIVAL\n#define NAME');source.write_text(text)
    if args.economized:
        source=target/'taylor.c';text=source.read_text();marker='  unsigned long i;';assert text.count(marker)==1
        source.write_text(text.replace(marker,'  d = normal_search::approximation_degree(d);\n'+marker))
    for command in original['commands']:subprocess.run(command,cwd=target,check=True)
    manifest={**original,'parent_build_manifest_sha256':digest,'cached_taylor_prefixes':True,
      'economized_degree9':args.economized,'analytic_taylor_degree_for_slz9':11 if args.economized else 9,
      'builder_sha256':search.sha(Path(__file__)),
      'patch_source_sha256':{**original.get('patch_source_sha256',{}),
          **{p.relative_to(ROOT).as_posix():search.sha(p) for p in [Path(__file__).resolve(),*extras]}},
      'source_sha256':{p.name:search.sha(p) for p in target.iterdir() if p.suffix in ('.c','.cpp','.h','.hpp')},
      'executables':{name:search.sha(target/name) for name in ('bacsel-normal.exe','bacsel-survival.exe')}}
    (target/'build-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Built isolated cached recurrence variant:',target)

if __name__=='__main__':main()
