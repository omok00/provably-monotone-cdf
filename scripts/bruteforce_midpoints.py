"""Attack normal-CDF RN midpoint neighborhoods, then compare all seven methods.

mpmath is used ONLY to propose input seeds, not as the correctness oracle.
The compiled harness certifies each reference with directed MPFR endpoints.
"""
from pathlib import Path
import argparse
import json
import math
import random
import subprocess
import time
import mpmath as mp
import bruteforce_normal as base

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--upper-count',type=int,default=4096)
    parser.add_argument('--central-count',type=int,default=1024)
    parser.add_argument('--radius',type=int,default=2)
    parser.add_argument('--threads',type=int,default=2)
    args=parser.parse_args()
    root=base.ROOT;reports=root/'results/2026-11-02/bruteforce-midpoints'
    reports.mkdir(parents=True,exist_ok=True)
    raw_dir=root/'results/raw/normal-midpoints';raw_dir.mkdir(parents=True,exist_ok=True)
    exe=root/'build/normal-bruteforce/normal-bruteforce.exe'
    if not exe.exists():raise RuntimeError('Build with scripts/bruteforce_normal.py first')
    sources=[*base.SOURCES,'scripts/bruteforce_midpoints.py']
    hashes={name:base.digest(root/name) for name in sources}
    mp.mp.dps=110;two=mp.mpf(2);root_two=mp.sqrt(two)
    rng=random.Random(base.SEED+2);targets=[]
    # Midpoints between 1-n*2^-53 and the preceding binary64 value.
    for n in range(args.upper_count):targets.append(('upper',mp.mpf(1)-(2*n+1)*mp.power(2,-54)))
    for _ in range(args.central_count):
        y=0.01+0.98*rng.random()
        targets.append(('central',(mp.mpf(y)+mp.mpf(math.nextafter(y,math.inf)))/2))
    # Output half-min-subnormal and neighboring subnormal midpoint boundaries,
    # plus boundaries around the smallest normal output. 450 decimal digits
    # prevent 2*target-1 from losing these extremely small probabilities.
    for n in range(32):targets.append(('zero_subnormal',(2*n+1)*mp.power(2,-1075)))
    for n in range(-16,16):
        targets.append(('smallest_normal',mp.power(2,-1022)+(2*n+1)*mp.power(2,-1075)))
    records=set();examples=[];started=time.monotonic()
    for i,(kind,target) in enumerate(targets):
        with mp.workdps(450 if kind in ('zero_subnormal','smallest_normal') else 110):
            x=float(mp.sqrt(2)*mp.erfinv(2*target-1))
        middle=base.order(x)
        for delta in range(-args.radius,args.radius+1):records.add(base.unorder(middle+delta))
        if len(examples)<12:examples.append({'family':kind,'center':x.hex(),'target':mp.nstr(target,70)})
        if (i+1)%512==0:print(f'{i+1}/{len(targets)} inverse seeds ({time.monotonic()-started:.1f} s)',flush=True)
    inputs=[(29,b) for b in sorted(records)]
    path=raw_dir/'inputs.bin';base.write_inputs(path,inputs)
    base.save(reports/'inputs.json',{'targets':len(targets),'families':vars(args),
        'unique_input_bit_patterns':len(inputs),'path':path.relative_to(root).as_posix(),'sha256':base.digest(path),
        'mpmath_seed_precision_decimal_digits':110,
        'extreme_left_tail_seed_precision_decimal_digits':450,
        'seed_generation_is_not_a_certified_inverse_or_complete_midpoint_search':True,
        'examples':examples})
    command=[str(exe),str(path),str(reports/'deep.json'),'deep',str(args.threads),str(max(1000,len(inputs)//20))]
    with (reports/'run.log').open('w',encoding='utf-8') as log:
        process=subprocess.Popen(command,cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                 text=True,encoding='utf-8',errors='replace')
        for line in process.stdout:log.write(line);log.flush();print(line,end='',flush=True)
        code=process.wait()
    for name,digest in hashes.items():assert base.digest(root/name)==digest,name
    base.save(reports/'manifest.json',{'source_sha256':hashes,'command':command,
        'all_binary64_inputs_tested':False,'global_precision_bound_proved':False,
        'reference':'MPFR directed enclosure; mpmath used only for seed proposal'})
    if code:raise RuntimeError(f'midpoint brute force returned {code}; report preserved')
    report=json.loads((reports/'deep.json').read_text())
    print('Midpoint input checks:',report['input_evaluations'],flush=True)
    for method in report['methods']:
        print(method['name'], 'wrong',method['wrong'],'max steps',method['worst']['rank_distance'],
              'unresolved',method['unresolved'],'max p',method['max_precision'],flush=True)

if __name__=='__main__':main()
