"""Audit the binary64 bit ranges, completed-job logs and remaining gaps.

This validates the inventory and provenance. It does not formally verify the
BaCSeL algorithm, and never promotes incomplete coverage to a total CDF proof.
"""
from pathlib import Path
import argparse,hashlib,json,math,re,struct,sys
ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def bits(x):return struct.unpack('<Q',struct.pack('<d',x))[0]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--coverage',type=Path)
    parser.add_argument('--require-complete',action='store_true')
    args=parser.parse_args()
    latest=json.loads((ROOT/'results/2026-11-02/normal-domain-search/latest.json').read_text())
    path=args.coverage or ROOT/latest['coverage_file'];state=json.loads(path.read_text())
    manifest_path=ROOT/latest['build_manifest']
    assert sha(manifest_path)==state['build_manifest_sha256'],'build provenance mismatch'
    manifest=json.loads(manifest_path.read_text())
    for name,h in manifest['patch_source_sha256'].items():assert sha(ROOT/name)==h,name
    for name,h in manifest['built_source_sha256'].items():assert sha(manifest_path.parent/name)==h,name
    jobs=state['jobs'];assert len(jobs)==120 and len({j['id'] for j in jobs})==120
    cutoff=bits(2.**-55);boundaries={'positive':bits(9.),'negative':bits(40.)}
    total=0
    for sign,upper in boundaries.items():
        ranges=[]
        for j in jobs:
            if j['sign']!=sign:continue
            a,b,e=j['t0'],j['t1'],j['e_in']
            assert 2**52<=a<b<=2**53 and j['input_count']==b-a
            first=bits(math.ldexp(float(a),e-53));last=bits(math.ldexp(float(b-1),e-53))
            assert last-first+1==b-a
            ranges.append((first,last,j['id']))
        ranges.sort();next_bit=cutoff+1
        for first,last,name in ranges:
            assert first==next_bit,('gap or overlap',name,first,next_bit)
            total+=last-first+1;next_bit=last+1
        assert next_bit==upper,(sign,next_bit,upper)
    assert total==533113605889982462==state['required_active_inputs']
    inf=bits(math.inf);nan_count=2*((1<<52)-1)
    central=2*(cutoff+1);positive_tail=inf-boundaries['positive']+1;negative_tail=inf-boundaries['negative']+1
    assert total+central+positive_tail+negative_tail+nan_count==1<<64
    complete=[];pending=[]
    for j in jobs:
        if j['state']!='search_completed':pending.append(j['id']);continue
        assert j['exit_code']==0
        out=path.parent/j['stdout'];err=path.parent/j['stderr']
        assert sha(out)==j['stdout_sha256'] and sha(err)==j['stderr_sha256'],j['id']
        assert j['candidate_count']==len(re.findall(r'^\*\*\* x=',out.read_text(),re.M)),j['id']
        text=err.read_text();assert '\nDone\n' in text.replace('\r\n','\n'),j['id']
        argv=j['command']
        for key,val in [('-t0',j['t0']),('-t1',j['t1']),('-e_in',j['e_in']),('-n',53),('-nn',53),('-m',60)]:
            assert str(argv[argv.index(key)+1])==str(val),(j['id'],key)
        assert argv[argv.index('-rnd_mode')+1]=='nearest'
        executable=Path(argv[0]).name
        assert executable==('bacsel-normal.exe' if j['sign']=='positive' else 'bacsel-survival.exe')
        complete.append(j)
    counted=sum(j['input_count'] for j in complete);assert counted==state['completed_search_inputs']
    assert state['completed_jobs']==len(complete) and state['required_jobs']==len(jobs)
    assert state['search_coverage_complete']==(not pending)
    assert state['all_input_successful_totality_proved'] is False
    result={'coverage_sha256':sha(path),'bit_partition_without_gaps_or_overlaps':True,
            'all_2_to_64_patterns_classified':True,'required_active_inputs':total,
            'completed_job_count':len(complete),'completed_search_inputs':counted,
            'pending_job_count':len(pending),'pending_jobs':pending,
            'candidate_outputs':sum(j['candidate_count'] for j in complete),
            'search_coverage_complete':not pending,'all_input_successful_totality_proved':False,
            'search_algorithm_formally_verified':False,
            'auditor_sha256':sha(Path(__file__))}
    target=path.parent/'coverage-audit.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print(f'Bit partition covers all 2^64 patterns without gaps/overlaps. Search jobs complete: {len(complete)}/120.')
    print(f'Completed search inputs: {counted}/{total}; pending: {len(pending)} jobs.')
    if args.require_complete and pending:
        print('REJECTED: complete coverage is missing. No total correctly-rounded CDF claim can be issued.')
        return 2
    return 0
if __name__=='__main__':sys.exit(main())
