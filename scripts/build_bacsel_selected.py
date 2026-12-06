"""Isolated BaCSeL variant: exact certificates only for rows used by SLZ."""
from pathlib import Path
import argparse,hashlib,json,shutil,subprocess
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--raw',action='store_true');ap.add_argument('--delta',default='0.999')
    ap.add_argument('--high-degree',action='store_true')
    ap.add_argument('--counter64',action='store_true')
    ap.add_argument('--project-factor',type=int)
    ap.add_argument('--shifts',type=int,default=1,help='Increase the number of valid horizontal polynomial multiples.')
    args=ap.parse_args();assert .25<float(args.delta)<1
    assert 1<=args.shifts<=9
    parent=ROOT/'build/bacsel-normal-fast-generic';base=json.loads((parent/'build-manifest.json').read_text())
    name='bacsel-selected-'+('raw-' if args.raw else 'full-')+args.delta.replace('.','_')
    if args.high_degree:name+='-high'
    if args.counter64:name+='-safe'
    if args.project_factor:
        assert args.project_factor>=1
        name+='-project'+str(args.project_factor)
    if args.shifts!=1:name+='-shifts'+str(args.shifts)
    target=ROOT/'build'/name;target.mkdir(parents=True,exist_ok=True)
    for file,h in base['source_sha256'].items():assert sha(parent/file)==h;shutil.copy2(parent/file,target/file)
    shutil.copy2(parent/'COPYING',target/'COPYING')
    shutil.copy2(ROOT/'research/bacsel_normal/selected_lll.cpp',target/'flint_wrapper.cpp')
    p=target/'fplll_wrapper.h';p.write_text(p.read_text()+'\nvoid VerifyLLLRow(mpz_t*,int,int,int);\n')
    p=target/'slz.c';text=p.read_text()
    for index in ('i','j'):
        marker=f'if (ok[{index}] == 1) {{\n'
        assert text.count(marker)==1
        text=text.replace(marker,marker+f'        VerifyLLLRow(B_lll[{index}-1],{index}-1,npols,ncoefs);\n')
    p.write_text(text)
    if args.shifts!=1:
        p=target/'slz.c';text=p.read_text()
        marker='for (i=0; i<=alpha-j; i++) {';assert text.count(marker)==1
        text=text.replace(marker,'for (i=0; i<=std::min(d,HORIZONTAL_SHIFTS)*(alpha-j); i++) {');p.write_text(text)
        p=target/'bacsel.c';text=p.read_text()
        marker='npols  = ((alpha + 1) * (alpha + 2)) / 2;';assert text.count(marker)==1
        text=text.replace(marker,'npols  = ((alpha + 1) * (std::min(d,HORIZONTAL_SHIFTS)*alpha + 2)) / 2;');p.write_text(text)
    if args.counter64:
        p=target/'bacsel.c';text=p.read_text()
        for old,new in [
          ('long Failures = 0, Good = 0;','long long Failures = 0, Good = 0;'),
          ('long nsols = 0;','long long nsols = 0;'),
          ('long failures = 0, good = 0;','long long failures = 0, good = 0;'),
          ('Failure rate: %ld%%.','Failure rate: %lld%%.'),
          ('Number of calls to LLL: %ld (%ld successful).','Number of calls to LLL: %lld (%lld successful).'),
          ('Found %ld solution(s).','Found %lld solution(s).'),
          ('mpfr_div_si (tmp, tmp, Good, MPFR_RNDN);',
           'mpfr_set_d(eps, static_cast<double>(Good), MPFR_RNDN); mpfr_div(tmp,tmp,eps,MPFR_RNDN);')]:
            assert old in text,old;text=text.replace(old,new)
        p.write_text(text)
    if args.high_degree:
        p=target/'bacsel.c';text=p.read_text()
        assert '#define DMAX 16' in text
        text=text.replace('#define DMAX 16','#define DMAX 128')
        text=text.replace('new_alpha = (new_d <= 1 || new_alpha <= 1) ? 1 : new_alpha - 1;',
                          'new_alpha = (new_d <= 1) ? 1 : alpha;')
        text=text.replace('new_t = 1.0 + new_t / 2.0;', 'new_t = t;')
        p.write_text(text)
    names=['bacsel','mat','io','taylor','slz','hensel','poly','utils','getexp','pow','flint_wrapper'];commands=[]
    for mode,extra in [('normal',[]),('survival',['-DNORMAL_SURVIVAL'])]:
        for name in names:
            cmd=['g++','-std=c++17','-O3','-fopenmp','-fno-strict-aliasing','-fno-fast-math','-ffp-contract=off',
                 '-DNORMALCDF','-DBASIS=2','-DAUTOMATIC','-DMONOTONIC','-DVBSE',
                 '-DDELTA='+args.delta,*(['-DRAW_LLL'] if args.raw else []),*extra,
                 *(['-fwrapv'] if args.counter64 else []),
                 *(['-DPROJECT_FACTOR='+str(args.project_factor)] if args.project_factor else []),
                 *(['-DHORIZONTAL_SHIFTS='+str(args.shifts)] if args.shifts!=1 else []),
                 '-I../bacsel-deps/mingw64/include','-I.','-c',name+('.cpp' if name=='flint_wrapper' else '.c'),'-o',name+'.o']
            subprocess.run(cmd,cwd=target,check=True);commands.append(cmd)
        cmd=['g++','-fopenmp',*[n+'.o' for n in names],'-L../bacsel-deps/mingw64/lib',
             '-lflint','-lmpfr','-lgmp','-o','bacsel-'+mode+'.exe']
        subprocess.run(cmd,cwd=target,check=True);commands.append(cmd)
    manifest={'base_build_manifest_sha256':sha(parent/'build-manifest.json'),'commands':commands,
      'proof_requirement':'Every used row must be an exactly verified integer combination; no LLL-quality or unimodularity assumption.',
      'raw_lll':args.raw,'delta':args.delta,'builder_sha256':sha(Path(__file__)),
      'high_degree_stable_fallback':args.high_degree,
      'proof_counter_width_bits':64 if args.counter64 else 32,
      'projection_factor':args.project_factor,
      'horizontal_shifts':args.shifts,
      'source_sha256':{p.name:sha(p) for p in target.iterdir() if p.suffix in ('.c','.cpp','.h')},
      'executables':{n:sha(target/n) for n in ('bacsel-normal.exe','bacsel-survival.exe')}}
    (target/'build-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Built',target)
if __name__=='__main__':main()
