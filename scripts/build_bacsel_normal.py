"""Build a pinned, conservatively adapted BaCSeL normal-CDF search.

The tool must complete a covering search before it can support totality. A
successful build, test, or single completed job is NOT a full-domain proof.
Third-party code/dependencies stay in build/; no system installation is used.
"""
from pathlib import Path
import hashlib,json,os,re,shutil,subprocess
ROOT=Path(__file__).resolve().parents[1]
PIN='e372414bc6af4a2911e07abe03de9854f32561fd'

def main():
    source=ROOT/'build/bacsel-study';target=ROOT/'build/bacsel-normal'
    target.mkdir(parents=True,exist_ok=True)
    actual=subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()
    assert actual==PIN,actual
    files=[p for p in source.iterdir() if p.is_file() and p.suffix in ('.c','.h')]
    for p in files:shutil.copy2(p,target/p.name)
    shutil.copy2(source/'COPYING',target/'COPYING')
    adapter=ROOT/'research/bacsel_normal'
    shutil.copy2(adapter/'normal.h',target/'normal.h');shutil.copy2(adapter/'flint_wrapper.cpp',target/'flint_wrapper.cpp')
    path=target/'function.h';path.write_text(path.read_text()+ '\n#ifdef NORMALCDF\n#include "normal.h"\n#endif\n')
    # Native Windows uses 32-bit long even with 64-bit GMP limbs. Use the small
    # modular Hensel phase, then switch to mpz. Avoid overflowing native long.
    path=target/'hensel.c';s=path.read_text()
    s=s.replace('mp_bits_per_limb >> 6','0')
    s=s.replace('{1220703125LL, 1977326743LL, 2357947691LL, 815730721LL, 410338673LL}',
                '{15625, 16807, 14641, 28561, 4913}')
    path.write_text(s)
    for name in ('mat.c','utils.c'):
        path=target/name;s=path.read_text(encoding='latin1').replace('#include <sys/resource.h>','#include <chrono>')
        if name=='utils.c':
            start=s.index('  struct rusage rus;');end=s.index('\n}',start)
            s=s[:start]+'''  static const auto origin = std::chrono::steady_clock::now();
  return (long) std::chrono::duration_cast<std::chrono::milliseconds>(
      std::chrono::steady_clock::now()-origin).count();'''+s[end:]
        path.write_text(s,encoding='latin1')
    path=target/'getexp.c';s=path.read_text();s=s.replace('res = mpfr_get_exp (y);',
        'res = mpfr_get_exp (y);\n#ifdef NORMALCDF\n  if (res < -1021) res = -1021; // fixed subnormal output grid\n#endif')
    path.write_text(s)
    path=target/'slz.c';s=path.read_text()
    s=s.replace('    mpfr_mul_z (tmp, P[i], C, MPFR_RNDN);\n    mpfr_get_z (PP[i], tmp, MPFR_RNDN);',
        '    normal_search::integer_coefficient(PP[i], P[i], C);')
    # Make the normal helper visible to the coefficient conversion.
    s=s.replace('#include "slz.h"','#include "slz.h"\n#include "normal.h"')
    path.write_text(s)
    path=target/'bacsel.c';s=path.read_text()
    s=s.replace('main (int argc, char *argv[])\n{',
                'main (int argc, char *argv[])\n{\n  setvbuf(stdout, NULL, _IONBF, 0);\n  setvbuf(stderr, NULL, _IONBF, 0);')
    start=s.index('      /* deduce Mprime, C and Calpha:');end=s.index('\n#ifdef SINBIG',start)
    s=s[:start]+s[end:]
    marker='      success = slz (&Res, &Nb, P, C, T, d, alpha, tmp, &W,'
    patch='''      normal_search::add_error(eps, mpfr_get_default_prec());
      mpfr_ui_div(Mprime, 1, M, MPFR_RNDU);
      mpfr_add(Mprime, Mprime, eps, MPFR_RNDU);
      mpfr_mul_2ui(Mprime, Mprime, 1, MPFR_RNDU);
      mpfr_ui_div(Mprime, 1, Mprime, MPFR_RNDD);
      mpfr_get_z(C, Mprime, MPFR_RNDD);
      if(mpz_sgn(C)==0){ success=-2; goto clear_and_exit; }
      mpz_pow_ui(Calpha, C, alpha);
'''
    assert marker in s;s=s.replace(marker,patch+marker)
    # Guard final classification against errors of the rounded point estimate.
    s=s.replace('if ((mpfr_cmp (y1, oneoverM) <= 0))',
      '''mpfr_set_ui_2exp(y2, 1, 64-mpfr_get_default_prec(), MPFR_RNDN);
        mpfr_add(y2, oneoverM, y2, MPFR_RNDU);
        if ((mpfr_cmp (y1, y2) <= 0))''')
    # The upstream d=0 shortcut uses a different hardness screen; use the
    # conservative final point test for every input in fallback cells.
    start=s.index('  while (mpz_cmp (u, t1) < 0)',s.index('naive_search ('))
    end=s.index('\n  mpz_clear (u);',start)
    s=s[:start]+'''  while(mpz_cmp(u,t1)<0){
    mpfr_set_z(t,u,MPFR_RNDN); mpfr_div(t,t,Nin,MPFR_RNDN); EVAL(t,MPFR_RNDN);
    const long exponent = std::max<long>(mpfr_get_exp(t), -1021);
    mpfr_mul_2si(t,t,nn-exponent,MPFR_RNDN);
    if(near==2)mpfr_mul_2ui(t,t,1,MPFR_RNDN);
    if(near==1)mpfr_sub_d(t,t,0.5,MPFR_RNDN);
    mpfr_round(y1,t); mpfr_sub(t,t,y1,MPFR_RNDN); mpfr_abs(t,t,MPFR_RNDN);
    mpfr_set_ui_2exp(y1,1,-(long)m,MPFR_RNDU);
    mpfr_set_ui_2exp(z,1,64-mpfr_get_prec(t),MPFR_RNDU);
    mpfr_add(y1,y1,z,MPFR_RNDU);
    if(mpfr_cmp(t,y1)<=0){
      #pragma omp critical
      {print_sol(u,e_in-n);mpfr_out_str(stdout,10,10,t,MPFR_RNDN);printf("\\n");fflush(stdout);}
    }
    mpz_add_ui(u,u,1);
  }
'''+s[end:]
    s=s.replace('/* insert new function here */','fprintf(stderr," -DNORMALCDF (directed coefficients, fixed subnormal grid)");')
    path.write_text(s)
    deps=ROOT/'build/bacsel-deps/mingw64'
    flags=['-O3','-fopenmp','-fno-strict-aliasing','-fno-fast-math','-ffp-contract=off',
           '-DNORMALCDF','-DBASIS=2','-DAUTOMATIC','-DMONOTONIC','-DVBSE',
           '-I'+str(deps/'include'),'-I'+str(target)]
    names=['bacsel','mat','io','taylor','slz','hensel','poly','utils','getexp','pow']
    commands=[]
    for mode,extra in [('normal',[]),('survival',['-DNORMAL_SURVIVAL'])]:
        for name in names+['flint_wrapper']:
            src=target/(name+('.cpp' if name=='flint_wrapper' else '.c'))
            command=['g++','-std=c++17',*flags,*extra,'-c',src.name,'-o',name+'.o']
            subprocess.run(command,cwd=target,check=True);commands.append(command)
        command=['g++','-fopenmp',*[name+'.o' for name in names+['flint_wrapper']],
            '-L../bacsel-deps/mingw64/lib','-lflint','-lmpfr','-lgmp','-o','bacsel-'+mode+'.exe']
        subprocess.run(command,cwd=target,check=True);commands.append(command)
    manifest={'upstream':PIN,'commands':commands,'not_a_global_certificate':True,
      'patch_source_sha256':{p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in [Path(__file__).resolve(),*adapter.glob('*') ] if p.is_file()},
      'built_source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in target.iterdir() if p.suffix in ('.c','.cpp','.h')}}
    (target/'build-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Built',target/'bacsel-normal.exe')

if __name__=='__main__':main()
