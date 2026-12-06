"""Validate provenance and summarize the normal-CDF brute-force campaigns."""
from pathlib import Path
import json
import math
import struct
import bruteforce_normal as base

LABELS={
 'core_original_cutoff8':'기존 CORE-MATH 조합, x≥8 포화',
 'core_cutoff9':'CORE-MATH 조합, x≥9 포화',
 'rounded_argument_erfc':'정확히 반올림한 x/√2 + erfc',
 'fma_linear_correction_experimental':'FMA 입력 보정 + 1차 Taylor 보정',
 'core_bracket_checked':'CORE-MATH 끝점 판정 + MPFR 인증',
 'mpfr_interval_checked':'MPFR erfc 구간 인증',
 'positive_series_checked':'독립 양수 항 급수 인증',
}

def main():
    root=base.ROOT;reports=root/'results/2026-11-02'
    folders=[reports/'bruteforce-full',reports/'bruteforce-midpoints',reports/'bruteforce-transform']
    for folder in folders:
        manifest=json.loads((folder/'manifest.json').read_text(encoding='utf-8'))
        for name,digest in manifest['source_sha256'].items():
            assert base.digest(root/name)==digest,'source changed: '+name
    phase_paths=[folders[0]/(name+'.json') for name in ('screen','refine','deep')]
    phase_paths+=[folders[1]/'deep.json',folders[2]/'screen.json',folders[2]/'deep.json']
    phases=[json.loads(p.read_text(encoding='utf-8')) for p in phase_paths]
    inputs=[]
    for name in ('screen','refine','deep'):
        info=json.loads((folders[0]/(name+'-inputs.json')).read_text())
        path=root/info['path'];assert base.digest(path)==info['sha256'];inputs.append(path)
    info=json.loads((folders[1]/'inputs.json').read_text())
    path=root/info['path'];assert base.digest(path)==info['sha256'];inputs.append(path)
    info=json.loads((folders[2]/'manifest.json').read_text())
    for prefix in ('input','deep_input'):
        path=root/info[prefix+'_path'];assert base.digest(path)==info[prefix+'_sha256'];inputs.append(path)
    unique=set()
    for path in inputs:
        unique.update(b for _,b in base.RECORD.iter_unpack(path.read_bytes()))
    names=list(LABELS);methods=[]
    for name in names:
        rows=[m for phase in phases for m in phase['methods'] if m['name']==name]
        total={field:sum(m[field] for m in rows) for field in
               ('calls','wrong','unresolved','unexpected_errors','invalid_results','adjacent_pairs','adjacent_reversals')}
        assert total['calls']==sum(sum(m['histogram']) for m in rows)
        assert not total['unexpected_errors'] and not total['invalid_results']
        total.update(name=name,label=LABELS[name],max_precision=max(m['max_precision'] for m in rows),
                     max_terms=max(m['max_terms'] for m in rows),
                     worst=max((m['worst'] for m in rows),key=lambda w:w['rank_distance']))
        if name.endswith('checked'):
            assert total['wrong']==total['unresolved']==total['adjacent_reversals']==0
        methods.append(total)
    assert all(phase['oracle_failures']==0 for phase in phases)
    hardest=min((h for phase in phases for h in phase['hardest_inputs']),key=lambda h:h['clearance_ulp_lower'])
    filter_info=json.loads((folders[2]/'filter.json').read_text())
    source_paths=sorted({p for folder in folders for p in json.loads((folder/'manifest.json').read_text())['source_sha256']}
                        |{'scripts/summarize_normal_bruteforce.py'})
    summary={'date':'2026-11-02','distinct_primary_input_bit_patterns':len(unique),
        'primary_input_occurrences':sum(p['input_evaluations'] for p in phases),
        'method_reference_comparisons':sum(m['calls'] for m in methods),
        'method_adjacent_pair_checks':sum(m['adjacent_pairs'] for m in methods),
        'transform_patterns_prescreened':filter_info['input_patterns_prescreened'],
        'prescreen_is_not_full_cdf_evaluation':True,
        'independent_2048_bit_erf_comparisons':sum(p['independent_2048_erf_checks'] for p in phases),
        'maximum_oracle_precision_observed':max(p['max_oracle_precision'] for p in phases),
        'reference_shortcuts':'Analytically proved x<=-40 -> +0; x>=9 -> 1; abs(x)<=2^-55 -> 0.5; other inputs require directed MPFR endpoint agreement.',
        'closest_stored_midpoint_clearance':hardest,'methods':methods,
        'source_sha256':{name:base.digest(root/name) for name in source_paths},
        'reports_sha256':{p.relative_to(root).as_posix():base.digest(p) for p in phase_paths},
        'comparison_executable_sha256':base.digest(root/'build/normal-bruteforce/normal-bruteforce.exe'),
        'all_binary64_inputs_tested':False,'global_precision_bound_proved':False,
        'observed_max_distance_is_not_a_proved_bound':True,
        'series_only_on_deep_corpora':True,
        'distance':'positive binary64 rank steps from correctly rounded reference; not a real-valued ulp error'}
    destination=reports/'normal-bruteforce-summary.json';base.save(destination,summary)
    full=json.loads((folders[0]/'corpora.json').read_text())
    mapped=full['groups'][-1]
    rounded=next(m for m in methods if m['name']=='rounded_argument_erfc')
    fma=next(m for m in methods if m['name']=='fma_linear_correction_experimental')
    def witness(w):return f"x={w['x']}, got={w['got']}, RN64(Phi(x))={w['reference']}"
    lines=['# 표준정규 CDF의 여러 구현에 대한 브루트포스 탐색','',
      '2026-11-02 실행. 확률분포는 평균 0, 분산 1로 고정했다.',
      f"정답을 비교한 서로 다른 입력 비트 패턴은 **{len(unique):,}개**다. "
      f"단계 사이 중복을 포함한 입력 횟수는 {summary['primary_input_occurrences']:,}회다.",
      '아래 최대 거리는 이번 탐색에서 관측한 값이다. 모든 binary64 입력에 대한 상한 증명은 아니다.','',
      '| 구현 | 정답 비교 횟수 | 오답 | 관측 최대 거리 | 미확정 | 인접 입력 역전 |',
      '| --- | ---: | ---: | ---: | ---: | ---: |']
    for m in methods:
        lines.append(f"| {m['label']} | {m['calls']:,} | {m['wrong']:,} | {m['worst']['rank_distance']:,} | "
                     f"{m['unresolved']:,} | {m['adjacent_reversals']:,} |")
    lines+=['',
      '거리는 정확히 반올림한 참조값과 몇 개의 인접 양수 binary64 수만큼 차이 나는지를 센 값이다. '
      '0·정규수·subnormal과 binade 경계를 일관되게 비교하기 위해 비트 순위 차이를 사용했다.',
      '정답 비교 횟수에는 단계 사이 중복이 포함된다. 각 본 입력의 정답을 비교한 뒤 '
      '`nextafter(x,+∞)`와의 출력 순서도 별도로 검사했다. successor의 정답을 매번 따로 비교한 것은 아니다.',
      '**세 인증 방식의 0 오답은 이번 입력 집합에 대한 결과다. 전체 입력의 성공적 종료 증명으로 확대하지 않는다.**','',
      '## 탐색 범위','',
      '- 17개 위치에서 각각 연속된 binary64 입력 32,768개를 전수 검사했다. '
      '기존 1,716단계 반례, 입력 변환만 정확히 한 반례, ±2^-55 및 8·9·-40 경계를 포함한다.',
      '- 중앙·왼쪽 꼬리·오른쪽 꼬리의 실수 균등 표본, 부호·지수·가수 층화 표본, '
      '유한 raw 비트 균등 표본을 각각 131,072개 만들었다. 이들은 전수 검사가 아니다.',
      f"- 고정한 CORE-MATH `erfc.wc`의 {mapped['source_erfc_arguments_read']:,}개 항목을 읽고 "
      f"특수값 {mapped['special_erfc_arguments_skipped']}개를 제외했다. "
      f"정규 입력 `-sqrt(2)*z`와 양 옆 입력으로 옮긴 서로 다른 {mapped['count']:,}개를 비교했다. "
      '이 변환은 시험 입력을 만들기 위한 것이며 정규 CDF의 완전한 어려운 입력 목록이라는 뜻은 아니다.',
      '- 중점 거리가 작은 입력 128개 주변을 다시 탐색했다. 겹침을 제거한 추가 단계는 770,082개다.',
      '- 비용이 큰 독립 급수는 대표 표본, 발견한 어려운 입력, 오답 주변을 포함한 deep 집합에서 검사했다.',
      '- 출력 반올림 중점을 역으로 풀어 5,184개 후보 중심을 만들고 이웃 입력을 검사했다. '
      '1 바로 아래의 중점 4,096개, 중앙의 중점 1,024개, 0·최소 양수·최소 정규수 주변 64개를 포함한다. '
      'mpmath는 입력 제안에만 사용했으며 참조값의 정확성 근거로 사용하지 않았다.',
      f"- 큰 꼬리 오차를 겨냥하여 연속 입력 **{filter_info['input_patterns_prescreened']:,}개**의 입력 변환을 선별했다. "
      f"그중 **{filter_info['selected_for_cdf_comparison']:,}개**의 CDF를 실제로 비교했다. "
      '선별은 휴리스틱이며 1억여 개의 CDF 전체를 계산하거나 검사한 것으로 세지 않는다.','',
      '## 새로 확인한 반례와 의미','',
      '**정확히 반올림한 입력 + correctly rounded erfc도 850단계 틀리는 입력을 찾았다.** '
      '첫 탐색의 최대 849보다 큰 반례를 후속 탐색에서 발견했다. 입력 변환의 correct rounding과 함수 합성의 '
      'correct rounding이 다름을 실제 값으로 확인한다.','',
      '```text',witness(rounded['worst']),f"distance={rounded['worst']['rank_distance']}",'```','',
      '**FMA 입력 보정과 1차 Taylor 보정도 correct rounding을 완성하지 못했다.** '
      '이번 관측 거리는 1단계 이하였지만 오답이 존재한다. '
      '`cr_erfc`의 double 반환에서 이미 버린 반올림 잔차를 이 보정만으로 복구하지 못한다.','',
      '```text',witness(fma['worst']),f"distance={fma['worst']['rank_distance']}",'```','',
      '이 실험 후보는 다음 계산이다. 속도나 오차에 대한 전역 보장을 부여하지 않는다.','',
      '```text','hi = RN(x*c_hi)',
      'lo = RN(fma(x,c_hi,-hi) + RN(x*c_lo))',
      'base = RN(0.5*cr_erfc(-hi))',
      'answer = clamp(fma(lo, inv_sqrt_pi*exp(-hi*hi), base), 0, 1)',
      'c_hi = 0x1.6a09e667f3bcdp-1',
      'c_lo = -0x1.bdd3413b26456p-55','```','',
      '`exp`는 이 후보에서 일반 `std::exp`를 사용한다. 정확히 반올림된 지수함수라고 가정하지 않는다.','',
      '## 정밀도와 기준값','',
      '기준값은 해석적으로 증명한 단축 구간 `x≤-40`, `x≥9`, `|x|≤2^-55`에서 각각 0·1·0.5로 정했다. '
      f"일반 경로에서는 방향 반올림 MPFR `erfc` 포함 구간의 양 끝이 같은 binary64 값으로 "
      f"반올림될 때만 채택했다. 이번 일반 경로는 {summary['maximum_oracle_precision_observed']}비트에서 모두 판정됐다. "
      '기존 MPFR 인증 평가기는 96→192 방식으로 정밀도를 높이므로 관측 최대가 192비트다. '
      '이는 192비트가 반드시 필요하다는 뜻이 아니다. 독립 급수의 최대 관측 정밀도는 2048비트였으며, '
      '왼쪽 꼬리에서 `1/2-G`의 상쇄로 잃는 비트의 영향이 크다.',
      f"각 deep 집합의 가까운 중점 사례에는 `sqrt`·나눗셈·중심 `erf` 공식의 방향 반올림 "
      f"2048비트 계산을 추가했다. 총 {summary['independent_2048_bit_erf_comparisons']}회 비교가 일치했다.",
      '정밀도 상한을 검사하려고 53·64·80·96·128비트를 각각 고정한 별도 판정도 실행했다. '
      '가까운 중점 128개 중 고정 96비트에서 미확정인 입력이 있었으며 고정 128비트에서는 모두 판정됐다. '
      '각 세부 JSON의 `precision_grid`에 횟수가 있다.',
      '가장 작은 것으로 저장된 중점 거리 사례는 다음과 같다. 단위는 참조값 양옆 간격의 작은 쪽이다.','',
      '```text',f"x = {hardest['x']}",
      f"clearance / local_spacing in [{hardest['clearance_ulp_lower']:.17g}, {hardest['clearance_ulp_upper']:.17g}]",'```','',
      '이 양의 거리 구간은 이 개별 입력의 반올림 경계 분리를 인증한다. 전체 입력에 대한 양의 거리 하한을 증명한 것은 아니다.','',
      '## 재현과 기록','',
      '```powershell','python scripts/bruteforce_normal.py --threads 4',
      'python scripts/bruteforce_midpoints.py','python scripts/bruteforce_transform.py',
      'python scripts/summarize_normal_bruteforce.py','```','',
      '- [합친 결과와 소스·결과 해시](../results/2026-11-02/normal-bruteforce-summary.json)',
      '- [넓은 탐색과 반복 탐색](../results/2026-11-02/bruteforce-full/SUMMARY.md)',
      '- [중점 주변 검사](../results/2026-11-02/bruteforce-midpoints/deep.json)',
      '- [입력 변환 선별 후 검사](../results/2026-11-02/bruteforce-transform/screen.json)',
      '- [비교 코드](../src/normal_bruteforce.cpp)',
      '- [독립 급수의 수학적 증명](NORMAL_SERIES_CERTIFICATE.pdf)','',
      '모든 값 비교는 지정된 MPFR·IEEE 환경의 계약 아래 이루어졌다. 입력 원본은 '
      'Git에서 제외하는 `results/raw/`에 있으며 각 결과의 해시로 확인한다. '
      '병렬 실행의 완료 순서에 따라 동일 최대 오차를 가진 대표 입력의 선택이나 실행 시간은 달라질 수 있다.','']
    document=root/'docs/NORMAL_BRUTE_FORCE.md';document.write_text('\n'.join(lines),encoding='utf-8')
    print('distinct primary inputs:',len(unique))
    print('reference comparisons:',summary['method_reference_comparisons'])
    for m in methods:print(m['label'],m['calls'],m['wrong'],m['worst']['rank_distance'])
    print(document)

if __name__=='__main__':main()
