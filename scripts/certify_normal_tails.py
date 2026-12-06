"""Build, independently check, and export monotone constant-tail certificates."""
from pathlib import Path
from fractions import Fraction
import hashlib,json,re,struct,subprocess
ROOT=Path(__file__).resolve().parents[1]
REPORT=ROOT/'results/2026-11-02/normal-tail-certificate.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def real_bits(b):
    e=(b>>52)&2047;m=b&((1<<52)-1)
    assert b>>63==0 and e!=2047
    if e:m+=1<<52;power=e-1075
    else:power=-1074
    return Fraction(m<<power) if power>=0 else Fraction(m,1<<-power)
def exact_hex(s):
    found=re.fullmatch(r'([+-]?)0x([0-9a-f]+)(?:\.([0-9a-f]*))?p([+-]?\d+)',s,re.I)
    assert found,s
    sign,integer,fraction,power=found.groups();fraction=fraction or ''
    exponent=int(power)-4*len(fraction);n=int(integer+fraction,16)*(-1 if sign=='-' else 1)
    return Fraction(n<<exponent) if exponent>=0 else Fraction(n,1<<-exponent)
def rounded_cell_contains(lo,hi,bits):
    assert 0<=lo<=hi and 0<=bits<=0x3ff0000000000000
    y=real_bits(bits);upper=(y+real_bits(bits+1))/2
    lower=(real_bits(bits-1)+y)/2 if bits else Fraction(0)
    if bits%2:return lower<lo<=hi<upper
    return lower<=lo<=hi<=upper
def validate_structure(data):
    assert data['schema']==1 and len(data['regions'])==2
    lines=[];count=0;covered=0
    for region in data['regions']:
        points=region['points'];first=int(region['first_bits'],16);end=int(region['end_bits'],16)
        expected=first;previous=None
        assert first<end<0x7ff0000000000000
        for block in region['blocks']:
            a,b,y=(int(block[k],16) for k in ('a','b','rounded_bits'))
            assert a==expected and a<b<=end
            if previous is not None:
                assert y<=previous if region['negative_input'] else previous<=y
            previous=y
            for raw in (a,b-1):
                point=points[f'{raw:016x}'];assert int(point['rounded_bits'],16)==y
                assert point['precision']>=128
                assert rounded_cell_contains(exact_hex(point['lo']),exact_hex(point['hi']),y)
            expected=b;count+=1
        assert expected==end
        assert previous==(0 if region['negative_input'] else 0x3ff0000000000000)
        used={f'{i:016x}' for b in region['blocks'] for i in (int(b['a'],16),int(b['b'],16)-1)}
        assert set(points)==used
        for raw,point in points.items():
            lines.append(f'{int(region["negative_input"])} {raw} {point["lo"]} {point["hi"]}\n')
        covered+=end-first
    return ''.join(lines),{'constant_blocks':count,'retained_endpoints':len(lines),
                          'certified_finite_input_patterns':covered}
def header(data):
    text=['// Generated numerical data: python scripts/certify_normal_tails.py',
          '// Proof: docs/NORMAL_TOTALITY_CERTIFICATE.tex; certificate SHA-256: '+sha(REPORT),
          '// This function covers the certified tails, not the whole normal CDF.',
          '#pragma once','#include <cstdint>','#include <cstring>','#include <limits>',
          'namespace monotone_cdf {','namespace normal_tail_detail {',
          'static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559',
          '              && std::numeric_limits<double>::digits==53);',
          'struct Block {std::uint64_t first,end,value;};']
    for r in data['regions']:
        name='left' if r['negative_input'] else 'right'
        text.append('inline constexpr Block '+name+'[] = {')
        for i,b in enumerate(r['blocks']):
            end='7ff0000000000001' if i==len(r['blocks'])-1 else b['b']
            text.append('  {0x'+b['a']+'ULL,0x'+end+'ULL,0x'+b['rounded_bits']+'ULL},')
        text.append('};')
    text+=['} // namespace normal_tail_detail',
      'inline bool normal_tail_certified(double x,double& value) noexcept {',
      '  using namespace normal_tail_detail;',
      '  std::uint64_t raw;std::memcpy(&raw,&x,8);const auto magnitude=raw&0x7fffffffffffffffULL;',
      '  const bool negative=(raw>>63)!=0;const Block* table=negative?left:right;',
      '  std::size_t lo=0,hi=negative?sizeof(left)/sizeof(left[0]):sizeof(right)/sizeof(right[0]);',
      '  const auto size=hi;',
      '  while(lo<hi){const auto mid=lo+(hi-lo)/2;if(table[mid].end<=magnitude)lo=mid+1;else hi=mid;}',
      '  if(lo==size||magnitude<table[lo].first)return false;',
      '  std::memcpy(&value,&table[lo].value,8);return true;',
      '}','} // namespace monotone_cdf','']
    return '\n'.join(text)
def main():
    exe=ROOT/'build/normal-tail-certificate.exe'
    cmd=['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
         'research/bacsel_normal/tail_certificate.cpp','-lmpfr','-lgmp','-o',str(exe)]
    subprocess.run(cmd,cwd=ROOT,check=True)
    raw=ROOT/'build/normal-tail-certificate.json'
    subprocess.run([str(exe),raw.relative_to(ROOT).as_posix()],cwd=ROOT,check=True)
    data=json.loads(raw.read_text());lines,stats=validate_structure(data)
    checked=subprocess.run([str(exe),'verify'],input=lines,cwd=ROOT,capture_output=True,text=True,check=True)
    assert checked.stdout.strip()==f'verified_endpoints={stats["retained_endpoints"]}'
    data['verification']={**stats,'independent_512_bit_division_enclosures_verified':True,
       'rounding_cells_checked_with_exact_rationals':True,'constant_interval_proof_uses_monotonicity':True,
       'all_input_successful_totality_proved':False,'command':cmd,'tool_sha256':sha(exe),
       'source_sha256':{p:sha(ROOT/p) for p in ['scripts/certify_normal_tails.py',
          'research/bacsel_normal/tail_certificate.cpp','research/bacsel_normal/normal.h']}}
    REPORT.write_text(json.dumps(data,indent=2)+'\n')
    target=ROOT/'src/normal_tail_table.hpp';target.write_text(header(data),encoding='utf-8')
    validation={**data['verification'],'certificate_sha256':sha(REPORT),'runtime_header_sha256':sha(target)}
    (REPORT.parent/'normal-tail-validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(checked.stdout.strip());print(json.dumps(stats));print('Generated',target)
if __name__=='__main__':main()
