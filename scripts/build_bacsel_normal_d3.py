"""Build BaCSeL's specialized, upstream D3A2 reduction for cubic searches."""
from pathlib import Path
import hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    parent=ROOT/'build/bacsel-normal';base=json.loads((parent/'build-manifest.json').read_text())
    for name,h in base['built_source_sha256'].items():assert sha(parent/name)==h,name
    names=['bacsel','mat','io','taylor','slz','hensel','poly','utils','getexp','pow','flint_wrapper']
    special=parent/'slz-d3.c'
    special.write_text((parent/'slz.c').read_text().replace('int use_d3a2 = 1;',
                        'int use_d3a2 = (d == 3 && alpha == 2);'))
    commands=[]
    for mode,extra in [('normal',[]),('survival',['-DNORMAL_SURVIVAL'])]:
        for name in names:
            src='slz-d3.c' if name=='slz' else name+('.cpp' if name=='flint_wrapper' else '.c')
            cmd=['g++','-std=c++17','-O3','-fopenmp','-fno-strict-aliasing','-fno-fast-math',
                 '-ffp-contract=off','-DNORMALCDF','-DD3A2','-DBASIS=2','-DAUTOMATIC','-DMONOTONIC',
                 '-DVBSE',*extra,'-I../bacsel-deps/mingw64/include','-I.',
                 '-c',src,'-o',name+'-d3.o']
            subprocess.run(cmd,cwd=parent,check=True);commands.append(cmd)
        cmd=['g++','-fopenmp',*[n+'-d3.o' for n in names],'-L../bacsel-deps/mingw64/lib',
             '-lflint','-lmpfr','-lgmp','-o','bacsel-'+mode+'-d3.exe']
        subprocess.run(cmd,cwd=parent,check=True);commands.append(cmd)
    data={'base_build_manifest_sha256':sha(parent/'build-manifest.json'),'commands':commands,
          'source_sha256':base['built_source_sha256'],
          'specialized_source_sha256':sha(special),
          'builder_sha256':sha(Path(__file__)),
          'executables':{name:sha(parent/name) for name in ('bacsel-normal-d3.exe','bacsel-survival-d3.exe')}}
    (parent/'d3-build-manifest.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Built upstream D3A2 normal and survival search tools')
if __name__=='__main__':main()
