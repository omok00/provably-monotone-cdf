"""Issue a fixed-256-bit normal CDF only after complete, source-pinned coverage.

Incomplete coverage returns status 2 and never creates the production header.
All success claims remain explicitly conditional on the documented arithmetic,
library and source-model contracts, not end-to-end machine-code verification.
"""
from pathlib import Path
import argparse,hashlib,json,os,shutil,subprocess,sys,tempfile
import normal_chunk_search as search
from audit_normal_combined import CERTIFYING_VALIDATIONS
from certify_normal_points import certify
from normal_completion_document import render_completion
ROOT=search.ROOT
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def make_header(points,coverage_hash,ready):
    rows=sorted(points,key=lambda p:p['input_bits'])
    text=['// Generated after certificate checks; template tests do not assert global totality.',
      '// Complete coverage: '+str(ready)+'; coverage SHA-256: '+coverage_hash,
      '// Requires the documented binary64/MPFR execution environment and unchanged exponent range.',
      '#pragma once','#include <array>','#include "normal_checked_with_tails.hpp"',
      'namespace monotone_cdf {','namespace normal_complete_detail {',
      'struct Point {std::uint64_t input,value;};',
      f'inline constexpr std::array<Point,{len(rows)}> hard_points{{{{']
    for p in rows:text.append('  {0x'+p['input_bits']+'ULL,0x'+p['rounded_bits']+'ULL},')
    text+=['}};','}',
      'inline double normal_cdf_rn(double x) {',
      '  double value;if(normal_tail_certified(x,value))return value;',
      '  std::uint64_t raw;std::memcpy(&raw,&x,8);',
      '  const auto& points=normal_complete_detail::hard_points;',
      '  std::size_t lo=0,hi=points.size();',
      '  while(lo<hi){const auto mid=lo+(hi-lo)/2;if(points[mid].input<raw)lo=mid+1;else hi=mid;}',
      '  if(lo<points.size()&&points[lo].input==raw){std::memcpy(&value,&points[lo].value,8);return value;}',
      '  NormalRoundOptions options;options.use_core=false;',
      '  options.initial_precision=options.maximum_precision=256;',
      '  return normal_round_checked(x,options).value;',
      '}','} // namespace monotone_cdf','']
    return '\n'.join(text)
def exercise(header,points):
    source=ROOT/'build'/('test-'+header.stem+'.cpp')
    statements=[]
    for p in points:
        statements.append('check_bits(0x'+p['input_bits']+'ULL,0x'+p['rounded_bits']+'ULL);')
    source.write_text('#include "'+header.name+'"\n#include "table.hpp"\n#include <stdexcept>\n#include <iostream>\n'
      'using namespace monotone_cdf;\n'
      'void check_bits(std::uint64_t x,std::uint64_t expected){double input;std::memcpy(&input,&x,8);'
      'double y=normal_cdf_rn(input);std::uint64_t actual;std::memcpy(&actual,&y,8);'
      'if(actual!=expected)throw std::runtime_error("certificate template mismatch");}\n'
      'int main(){check_fp_environment();'+''.join(statements)+
      'check_bits(0,0x3fe0000000000000ULL);check_bits(0x7ff0000000000000ULL,0x3ff0000000000000ULL);'
      'check_bits(0xfff0000000000000ULL,0);std::cout<<"certificate template passed";}',encoding='utf-8')
    exe=source.with_suffix('.exe')
    cmd=['g++','-std=c++17','-O2','-fno-fast-math','-ffp-contract=off','-Isrc','-Ibuild',
       str(source),'src/table.cpp','src/sqrt2_rounding.cpp','src/normal_checked.cpp',
       'build/core-erfc-for-tails.o','-lmpfr','-lgmp','-o',str(exe)]
    subprocess.run(cmd,cwd=ROOT,check=True)
    out=subprocess.check_output([str(exe)],cwd=ROOT,text=True);assert out=='certificate template passed'
    return {'command':cmd,'output':out,'executable_sha256':sha(exe)}
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--smoke-test',action='store_true')
    ap.add_argument('--run-date',default='2026-11-03');args=ap.parse_args()
    folder=ROOT/'results'/args.run_date;folder.mkdir(parents=True,exist_ok=True)
    with search.exclusive_lock(folder/'normal-finalization.lock'):
        return finalize(args,folder)

def finalize(args,folder):
    if args.smoke_test:
        data=json.loads((ROOT/'results/2026-11-03/normal-point-regression.json').read_text())
        tests=[]
        for label,rows in [('points',data['points']),('empty',[])]:
            path=ROOT/'build'/('normal-total-template-'+label+'.hpp')
            path.write_text(make_header(rows,'not-a-coverage-certificate',False))
            tests.append(exercise(path,data['points']))
        result={'templates':tests,'all_input_successful_totality_proved':False}
        search.atomic_json(folder/'normal-total-template-test.json',result);print('Template passed; no production totality header was created.');return 0
    # This invocation must consume its own coherent audit, not a shared file
    # which an older concurrent audit could replace just before it is read.
    fd,name=tempfile.mkstemp(prefix='normal-finalize-coverage-',suffix='.json',dir=ROOT/'build');os.close(fd)
    private=Path(name)
    try:
        subprocess.run([sys.executable,'scripts/audit_normal_combined.py','--certifying',
            '--run-date',args.run_date,'--output',str(private)],cwd=ROOT,check=True)
        raw=private.read_bytes()
    finally:private.unlink(missing_ok=True)
    data=json.loads(raw)
    status=folder/'normal-totality-status.json'
    if not data['domain_coverage_complete']:
        search.atomic_json(status,{'state':'incomplete_source_pinned_coverage','complete_jobs':data['complete_jobs'],
          'required_jobs':data['required_jobs'],'all_input_successful_totality_proved':False})
        print('REJECTED: source-pinned covering certificate is incomplete. No production totality header emitted.');return 2
    lean=json.loads((folder/'lean-proof-audit.json').read_text())
    assert lean['project_build_passed'] and lean['kernel_axiom_audit_passed'] and lean['theorem_count']>=65
    for name,h in lean['source_sha256'].items():assert sha(ROOT/name)==h
    # Bind the actual runtime and enclosure code to the reviewed mathematical
    # model. A later source edit invalidates this gate rather than inheriting it.
    validated_reports=[ROOT/'results/2026-11-02/normal-tail-integration.json',
      folder/'selected-search-validation.json',folder/'normal-chunk-validation.json',
      folder/'normal-point-regression.json']
    used_builds={c['configuration']['build_manifest_sha256'] for c in data['chunk_campaigns']
                 if c['completed_chunk_leaves']}
    economized=[]
    for digest in sorted(used_builds):
        report=ROOT/CERTIFYING_VALIDATIONS[digest]
        row=json.loads(report.read_text())
        assert row['build_manifest_sha256']==digest and len(row['checks'])==14
        if report not in validated_reports:validated_reports.append(report)
        campaign=next(c for c in data['chunk_campaigns']
            if c['configuration']['build_manifest_sha256']==digest and c['completed_chunk_leaves'])
        actual,manifest=search.verify_build(ROOT/campaign['configuration']['build_directory'])
        assert actual==digest
        if manifest.get('economized_degree9'):
            from normal_economization_evidence import validate,PROOF,LEAN
            assert manifest['analytic_taylor_degree_for_slz9']==11 and manifest['cached_taylor_prefixes']
            economized.append(validate(digest,report))
            for additional in (PROOF,LEAN):
                if additional not in validated_reports:validated_reports.append(additional)
    pinned=dict(lean['source_sha256'])
    for report in validated_reports:
        validation=json.loads(report.read_text())
        for name,h in validation['source_sha256'].items():assert sha(ROOT/name)==h,name;pinned[name]=h
    hard=certify(data['candidate_inputs'],folder/'normal-hard-point-certificates.json')
    digest=hashlib.sha256(raw).hexdigest()
    frozen=folder/('complete-normal-coverage-'+digest[:16]+'.json');frozen.write_bytes(raw)
    staged=ROOT/'build/normal-total-template.hpp';staged.write_text(make_header(hard['points'],sha(frozen),True))
    # Even a genuinely empty hard set must exercise actual finite CDF calls.
    regressions=json.loads((folder/'normal-point-regression.json').read_text())['points']
    tested=exercise(staged,hard['points']+regressions)
    for name,h in pinned.items():assert sha(ROOT/name)==h,'source changed during certification: '+name
    theory=json.loads((folder/'normal-totality-proof-validation.json').read_text())
    assert theory['all_fonts_embedded'] and not theory['missing_glyphs']
    for name,digest in [('docs/NORMAL_TOTALITY_CERTIFICATE.tex',theory['source_sha256']),
                        ('docs/NORMAL_TOTALITY_CERTIFICATE.pdf',theory['pdf_sha256']),
                        ('docs/NORMAL_TOTALITY_STATE.tex',theory['state_tex_sha256'])]:
        assert sha(ROOT/name)==digest,'Detailed theory changed since typesetting: '+name
        pinned[name]=digest
    theory_folder=folder/('normal-certified-theory-'+theory['pdf_sha256'][:16]);theory_folder.mkdir(exist_ok=True)
    theory_files=['NORMAL_TOTALITY_CERTIFICATE.tex','NORMAL_TOTALITY_CERTIFICATE.pdf','NORMAL_TOTALITY_STATE.tex']
    if economized:theory_files+=['NORMAL_ECONOMIZED_SEARCH.tex','NORMAL_ECONOMIZED_SEARCH.pdf']
    for name in theory_files:
        original=ROOT/'docs'/name;copy=theory_folder/name
        if copy.exists():assert copy.read_bytes()==original.read_bytes()
        else:shutil.copy2(original,copy)
    pinned['scripts/finalize_normal_totality.py']=sha(Path(__file__))
    pinned['scripts/normal_completion_document.py']=sha(ROOT/'scripts/normal_completion_document.py')
    if economized:
        pinned['scripts/normal_economization_evidence.py']=sha(ROOT/'scripts/normal_economization_evidence.py')
        for e in economized:
            for key in ('proof','numerical','lean'):
                pinned[e[key+'_validation']]=e[key+'_validation_sha256']
    result={'state':'complete_under_documented_contracts','complete_jobs':data['complete_jobs'],
      'coverage_snapshot':frozen.relative_to(ROOT).as_posix(),'coverage_sha256':sha(frozen),
      'header_sha256':sha(staged),'template_test':tested,'hard_point_count':len(hard['points']),
      'lean_auxiliary_theorems':lean['theorem_count'],
      'economization_search_proofs':economized,
      'point_certificates_sha256':sha(folder/'normal-hard-point-certificates.json'),
      'theory_snapshot_directory':theory_folder.relative_to(ROOT).as_posix(),
      'theory_pdf_sha256':theory['pdf_sha256'],'theory_source_sha256':theory['source_sha256'],
      'source_sha256':pinned,'finalizer_sha256':sha(Path(__file__)),
      'all_input_successful_totality_proved_under_contracts':True,
      'cpp_end_to_end_formally_verified':False,
      'contracts':['IEEE binary64 representation and specified execution environment',
        'MPFR directed-rounding and exact integer arithmetic contracts',
        'Source-pinned searched cells implement the documented SLZ/Hensel model',
        'Uniform width and monotone constant-interval theorems in NORMAL_TOTALITY_CERTIFICATE.tex']}
    document=render_completion(data,result,ROOT/'build/latex/normal-completion-certified',production=True)
    for name,h in pinned.items():assert sha(ROOT/name)==h,'Source changed while rendering completion proof: '+name
    for campaign in data['chunk_campaigns']:
        digest,_=search.verify_build(ROOT/campaign['configuration']['build_directory'])
        assert digest==campaign['configuration']['build_manifest_sha256']
    for key in ('source','pdf'):
        original=ROOT/document[key];target=ROOT/'docs'/original.name
        shutil.copy2(original,target);document['published_'+key]=target.relative_to(ROOT).as_posix()
    target=ROOT/'src/normal_total_certificate.hpp';target.write_text(staged.read_text())
    assert sha(target)==result['header_sha256']
    result['completion_document']=document
    search.atomic_json(status,result)
    print('Complete certificate, runtime header and proof PDF emitted under the documented contracts.');return 0
if __name__=='__main__':raise SystemExit(main())
