"""Reproducible multi-method normal-CDF brute force and hard-case refinement.

Finite consecutive binary64 ranges and sampled inputs are tested; this does not
exhaust all binary64 inputs and does not establish a global precision bound.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import os
import platform
import random
import shutil
import struct
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
PIN='91d2102cefc484aacfccc9acd737c4f4410813af'
SEED=2026110207
RECORD=struct.Struct('<BQ')
SOURCES=['src/normal_bruteforce.cpp','src/core_cdf.cpp','src/table.cpp','src/table.hpp',
         'src/sqrt2_rounding.cpp','src/sqrt2_rounding.hpp',
         'src/normal_checked.cpp','src/normal_checked.hpp',
         'src/normal_series.cpp','src/normal_series.hpp','vendor/core-math/erfc.c',
         'scripts/bruteforce_normal.py']

def raw(x):return struct.unpack('<Q',struct.pack('<d',x))[0]
def val(u):return struct.unpack('<d',struct.pack('<Q',u))[0]
def order(x):
    b=raw(x)
    return (~b)&((1<<64)-1) if b>>63 else b|(1<<63)
def unorder(k):return k&((1<<63)-1) if k>>63 else (~k)&((1<<64)-1)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def save(path,data):path.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')

def build(folder):
    flags=['-O2','-fno-fast-math','-ffp-contract=off']
    commands=[
        [shutil.which('gcc') or 'gcc','-std=c11',*flags,'-msse4.1','-mavx','-mfma','-c',
         'vendor/core-math/erfc.c','-o',str(folder/'core-erfc.o')],
        [shutil.which('g++') or 'g++','-std=c++17',*flags,'-fopenmp','-Wall','-Wextra','-Werror','-pedantic',
         'src/normal_bruteforce.cpp','src/normal_checked.cpp','src/normal_series.cpp',
         'src/sqrt2_rounding.cpp','src/core_cdf.cpp','src/table.cpp',str(folder/'core-erfc.o'),
         '-lmpfr','-lgmp','-o',str(folder/'normal-bruteforce.exe')]]
    for cmd in commands:subprocess.run(cmd,cwd=ROOT,check=True)
    return commands

def write_inputs(path,records):
    data=bytearray()
    for group,b in records:data.extend(RECORD.pack(group,b))
    path.write_bytes(data)

def generate_screen(radius,random_count,wc_path,wc_limit):
    rng=random.Random(SEED)
    centers=[-40.0,-39.9,-38.5,-37.519379347,-37.5,
             float.fromhex('-0x1.2c01def39fb1cp+5'),
             float.fromhex('-0x1.204933f801d79p+4'),-10.0,-8.0,-1.0,
             -2.0**-55,0.0,2.0**-55,1.0,8.0,
             float.fromhex('0x1.095b059d67c4cp+3'),9.0]
    records=[];groups=[]
    def add(name,values,**more):
        group=len(groups);start=len(records)
        records.extend((group,b) for b in values)
        groups.append({'id':group,'name':name,'count':len(records)-start,**more})
    for center in centers:
        middle=order(center);low=middle-radius;high=middle+radius
        add('consecutive_'+center.hex(),(unorder(k) for k in range(low,high)),
            exhaustive_consecutive=True,ordered_first=hex(low),ordered_last=hex(high-1),
            first_input=val(unorder(low)).hex(),last_input=val(unorder(high-1)).hex())
    for name,lo,hi in [('uniform_central',-8,8),('uniform_left_tail',-40,-8),('uniform_right_tail',8,9)]:
        add(name,(raw(lo+(hi-lo)*rng.random()) for _ in range(random_count)),exhaustive_consecutive=False)
    values=[]
    for i in range(random_count):
        exponent=-55+(i%61)
        b=((exponent+1023)<<52)|rng.getrandbits(52)
        if rng.getrandbits(1):b|=1<<63
        values.append(b)
    add('stratified_sign_exponent_mantissa',values,exhaustive_consecutive=False)
    values=[]
    while len(values)<random_count:
        b=rng.getrandbits(64)
        if (b>>52)&2047!=2047:values.append(b)
    add('uniform_finite_raw_bits',values,exhaustive_consecutive=False)
    # Map ALL supplied erfc worst-case dyadic arguments into nearest normal
    # inputs using a high-precision sqrt(2), then probe both adjacent inputs.
    # These are test seeds, not the normal CDF's own complete hard-case set.
    import mpmath as mp
    mp.mp.dps=100;root_two=mp.sqrt(2);mapped=set();source_count=0;special_skipped=0
    for line in wc_path.read_text(encoding='ascii').splitlines():
        if not line or line.startswith('#'):continue
        source_count+=1
        if wc_limit and source_count>wc_limit:break
        token=line.strip()
        if token.lower().lstrip('+-') in ('snan','nan','inf','infinity'):
            special_skipped+=1
            continue
        x=float(-root_two*mp.mpf(float.fromhex(token)))
        if not -40<x<9:continue
        center=order(x)
        for offset in (-1,0,1):mapped.add(unorder(center+offset))
    add('mapped_core_erfc_hardcases',sorted(mapped),exhaustive_consecutive=False,
        source_erfc_arguments_read=min(source_count,wc_limit) if wc_limit else source_count,
        special_erfc_arguments_skipped=special_skipped,
        pinned_commit=PIN,source_sha256=digest(wc_path),mapping_precision_decimal_digits=100)
    return records,groups

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--radius',type=int,default=16384)
    p.add_argument('--random-count',type=int,default=131072)
    p.add_argument('--deep-count',type=int,default=32768)
    p.add_argument('--refine-radius',type=int,default=4096)
    p.add_argument('--refine-seeds',type=int,default=128)
    p.add_argument('--wc-limit',type=int,default=0)
    p.add_argument('--tag',default='full')
    p.add_argument('--skip-build',action='store_true')
    args=p.parse_args()
    if min(args.radius,args.random_count,args.deep_count,args.refine_radius,args.refine_seeds)<1:
        p.error('counts must be positive')
    build_dir=ROOT/'build/normal-bruteforce';build_dir.mkdir(parents=True,exist_ok=True)
    reports=ROOT/'results/2026-11-02'/('bruteforce-'+args.tag);reports.mkdir(parents=True,exist_ok=True)
    raw_dir=ROOT/'results/raw'/('normal-bruteforce-'+args.tag);raw_dir.mkdir(parents=True,exist_ok=True)
    hashes={name:digest(ROOT/name) for name in SOURCES}
    commands=[] if args.skip_build else build(build_dir)
    wc=ROOT/'build/normal-cr-study/erfc.wc'
    if not wc.exists():raise RuntimeError('Download pinned CORE-MATH src/binary64/erfc/erfc.wc into '+str(wc))
    records,groups=generate_screen(args.radius,args.random_count,wc,args.wc_limit)
    save(reports/'corpora.json',{'seed':SEED,'parameters':vars(args),'groups':groups,
        'record_format':'little-endian <BQ: corpus id and raw binary64 bits',
        'mapped_erfc_hardcases_are_not_a_complete_normal_hardcase_set':True})
    def run(name,mode,items):
        path=raw_dir/(name+'-inputs.bin');write_inputs(path,items)
        save(reports/(name+'-inputs.json'),{'path':path.relative_to(ROOT).as_posix(),
             'sha256':digest(path),'input_occurrences':len(items),'distinct_bit_patterns':len({b for _,b in items})})
        cmd=[str(build_dir/'normal-bruteforce.exe'),str(path),str(reports/(name+'.json')),
             mode,str(args.threads),str(max(1000,len(items)//30))]
        print('\n'+name+': '+str(len(items))+' inputs',flush=True)
        with (reports/(name+'.log')).open('w',encoding='utf-8') as log:
            process=subprocess.Popen(cmd,cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                     text=True,encoding='utf-8',errors='replace')
            for line in process.stdout:log.write(line);log.flush();print(line,end='',flush=True)
            code=process.wait()
        if code:raise RuntimeError(f'{name} failed (exit {code}); preserved report and log at {reports}')
        return json.loads((reports/(name+'.json')).read_text(encoding='utf-8'))
    screen=run('screen','screen',records)
    refine_bits=set()
    for h in screen['hardest_inputs'][:args.refine_seeds]:
        center=order(float.fromhex(h['x']))
        refine_bits.update(unorder(k) for k in range(center-args.refine_radius,center+args.refine_radius))
    refine_records=[(30,b) for b in sorted(refine_bits)]
    refined=run('refine','screen',refine_records)
    rng=random.Random(SEED+1)
    deep_bits={b for _,b in rng.sample(records,min(args.deep_count,len(records)))}
    for phase in (screen,refined):
        for h in phase['hardest_inputs']:
            center=order(float.fromhex(h['x']))
            deep_bits.update(unorder(k) for k in range(center-32,center+33))
        for method in phase['methods']:
            for w in [method['worst'],*method['reversal_examples']]:
                if 'x' not in w:continue
                center=order(float.fromhex(w['x']))
                deep_bits.update(unorder(k) for k in range(center-32,center+33))
    deep_records=[(31,b) for b in sorted(deep_bits)]
    deep=run('deep','deep',deep_records)
    for name,hash_value in hashes.items():
        assert digest(ROOT/name)==hash_value,'source changed during run: '+name
    summary={'audit_date':'2026-11-02','seed':SEED,'parameters':vars(args),
      'phases':{k:{f:v[f] for f in ('input_evaluations','elapsed_seconds','max_oracle_precision')}
                for k,v in [('screen',screen),('refine',refined),('deep',deep)]},
      'distinct_input_bit_patterns_all_phases':len({b for _,b in records}|refine_bits|deep_bits),
      'source_sha256':hashes,'build_commands':commands,'os':platform.platform(),
      'python':sys.version,'compiler':subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
      'mpfr':deep['mpfr_version'],'fp_contract':'nearest/ties-to-even, gradual underflow; no fast-math',
      'reference':'directed MPFR erfc enclosure, starts at 128 bits; endpoint agreement required',
      'independent_reference':'deep hard cases also compared with directed 2048-bit centered-erf/sqrt/division formula',
      'distance_unit':'number of positive binary64 rank steps from the correctly rounded reference; not real-valued ulp error',
      'hardness_unit':'distance to closest RN midpoint divided by min(reference-predecessor,successor-reference)',
      'complete_binary64_exhaustion':False,'all_input_successful_totality_proved':False,
      'series_tested_on':'deep corpus only; other six methods tested in all phases',
      'histogram_buckets':['0','1','2-4','5-16','17-64','65-256','257-1024','1025+']}
    save(reports/'manifest.json',summary)
    lines=['# Standard normal CDF brute-force results','',
      'This is a finite search, not a proof over all binary64 inputs.','',
      '| Method | Screen+refine inputs | Wrong | Max rank distance | Deep wrong / inputs | Adjacent reversals (all tested) |',
      '| --- | ---: | ---: | ---: | ---: | ---: |']
    for m in deep['methods']:
        wide=[s for phase in (screen,refined) for s in phase['methods'] if s['name']==m['name']]
        calls=sum(s['calls'] for s in wide);wrong=sum(s['wrong'] for s in wide)
        maximum=max([s['worst']['rank_distance'] for s in wide]+[m['worst']['rank_distance']])
        reversals=sum(s['adjacent_reversals'] for s in wide)+m['adjacent_reversals']
        lines.append(f"| {m['name']} | {calls:,} | {wrong:,} | {maximum:,} | {m['wrong']:,} / {m['calls']:,} | {reversals:,} |")
    lines+=['',f"Distinct input bit patterns: {summary['distinct_input_bit_patterns_all_phases']:,}.",
            'Each evaluated finite input also probes its nextafter successor for ordering.',
            'The expensive positive-series method is tested on the deep corpus, including discovered hard cases.',
            'Per-corpus counts, exact hex witnesses, midpoint clearance intervals, and precision probes are in JSON.',
            'The FMA correction is an experimental first-order approximation using ordinary std::exp.',
            'Counts include overlapping phases; use the distinct-pattern count for unique inputs.','']
    (reports/'SUMMARY.md').write_text('\n'.join(lines),encoding='utf-8')
    print('\n'+ '\n'.join(lines),flush=True)
    print('Reports:',reports,flush=True)

if __name__=='__main__':main()
