"""Build an isolated FLINT-APPROX performance experiment, never a certificate."""
from pathlib import Path
import argparse,hashlib,json,shutil,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--generic',action='store_true')
    args=ap.parse_args()
    parent=ROOT/'build/bacsel-normal';target=ROOT/('build/bacsel-normal-fast-generic' if args.generic else 'build/bacsel-normal-fast')
    base=json.loads((parent/'build-manifest.json').read_text())
    target.mkdir(parents=True,exist_ok=True)
    for name,h in base['built_source_sha256'].items():
        assert sha(parent/name)==h,name
        shutil.copy2(parent/name,target/name)
    shutil.copy2(parent/'COPYING',target/'COPYING')
    wrapper=target/'flint_wrapper.cpp'
    wrapper.write_text(wrapper.read_text().replace('Z_BASIS,EXACT','Z_BASIS,APPROX'))
    slz=target/'slz.c'
    slz.write_text(slz.read_text().replace('int use_d3a2 = 1;',
                       'int use_d3a2 = (d == 3 && alpha == 2);'))
    names=['bacsel','mat','io','taylor','slz','hensel','poly','utils','getexp','pow','flint_wrapper']
    commands=[]
    for mode,extra in [('normal',[]),('survival',['-DNORMAL_SURVIVAL'])]:
        for name in names:
            cmd=['g++','-std=c++17','-O3','-fopenmp','-fno-strict-aliasing','-fno-fast-math',
                 '-ffp-contract=off','-DNORMALCDF',*([] if args.generic else ['-DD3A2']),'-DBASIS=2','-DAUTOMATIC','-DMONOTONIC',
                 '-DVBSE',*extra,'-I../bacsel-deps/mingw64/include','-I.',
                 '-c',name+('.cpp' if name=='flint_wrapper' else '.c'),'-o',name+'.o']
            subprocess.run(cmd,cwd=target,check=True);commands.append(cmd)
        cmd=['g++','-fopenmp',*[n+'.o' for n in names],'-L../bacsel-deps/mingw64/lib',
             '-lflint','-lmpfr','-lgmp','-o','bacsel-'+mode+'.exe']
        subprocess.run(cmd,cwd=target,check=True);commands.append(cmd)
    data={'base_build_manifest_sha256':sha(parent/'build-manifest.json'),'commands':commands,
          'experiment_only':True,'builder_sha256':sha(Path(__file__)),
          'source_sha256':{p.name:sha(p) for p in target.iterdir() if p.suffix in ('.c','.cpp','.h')},
          'executables':{name:sha(target/name) for name in ('bacsel-normal.exe','bacsel-survival.exe')}}
    (target/'build-manifest.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Built isolated APPROX experiment; exact unimodular basis checks retained.')
if __name__=='__main__':main()
