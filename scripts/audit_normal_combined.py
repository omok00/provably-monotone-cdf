"""Union of searched input cells and directly certified constant intervals."""
from pathlib import Path
import argparse,json,os,re,sqlite3,struct,subprocess,tempfile,time
import normal_chunk_search as search
from certify_normal_tails import validate_structure
ROOT=search.ROOT
# Each source-pinned build retains its own finite enumeration/corruption checks.
# Projection changes how U is obtained; every used FULL row is still verified.
CERTIFYING_VALIDATIONS={
 '02b25191092b84a970c6c6330cf741e96a760b2540620c54aec5244080c1f40c':
     'results/2026-11-03/selected-search-validation.json',
 'f4b421a3855daf3d5071fcb35d24946a6e64fc3ca9c935977842d579a1fdb8d1':
     'results/2026-11-03/projection-search-validation.json',
 '2c06efe5efba8e35bf12849f9771264181dc6a8ec2636641fd354c1766b7371d':
     'results/2026-11-10/projection1-search-validation.json',
 '1bfefdc9d55724884c637907f804716cd74958cfe939dd2e71e818487b1d7dc5':
     'results/2026-11-10/lazy-search-validation.json',
 '653786497cbae98a32c301e78dcccb85dc49130023dfca06bfaf6421d10df6d0':
     'results/2026-11-11/economized-cached-search-validation.json',
}
CERTIFYING_MANIFESTS=set(CERTIFYING_VALIDATIONS)
def bits(x):return struct.unpack('<Q',struct.pack('<d',x))[0]
def merge(intervals):
    out=[]
    for a,b in sorted(intervals):
        if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(out[-1][1],b))
        else:out.append((a,b))
    return out
def publish(path,value):
    # Different readers may finish audits together; they must not share a
    # temporary pathname. Each published result is still a coherent snapshot.
    fd,name=tempfile.mkstemp(prefix=path.name+'.',suffix='.tmp',dir=path.parent)
    temp=Path(name)
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as stream:
            stream.write(json.dumps(value,indent=2)+'\n');stream.flush();os.fsync(stream.fileno())
        for attempt in range(100):
            try:temp.replace(path);break
            except PermissionError:
                if attempt==99:raise
                time.sleep(.005)
    finally:temp.unlink(missing_ok=True)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--replay-tail-endpoints',action='store_true')
    ap.add_argument('--require-complete',action='store_true')
    ap.add_argument('--run-date',default='2026-11-03')
    ap.add_argument('--output',type=Path,help='Write this invocation to a private snapshot, avoiding concurrent publisher races.')
    ap.add_argument('--certifying',action='store_true',help='Count only bounded-counter source builds; keep historical coverage separate.')
    args=ap.parse_args()
    assert re.fullmatch(r'\d{4}-\d{2}-\d{2}',args.run_date)
    latest=json.loads((ROOT/'results/2026-11-02/normal-domain-search/latest.json').read_text())
    basepath=ROOT/latest['coverage_file'];base=json.loads(basepath.read_text())
    search.verify_build((ROOT/latest['build_manifest']).parent)
    basefound=search.verify_baseline(base,basepath.parent,180)
    if args.certifying:basefound={}
    jobs,required=search.inventory();leaves=[];campaigns=[];candidate_inputs=set()
    by_id={j['id']:j for j in jobs}
    for name,values in basefound.items():
        for x in values:candidate_inputs.add((-float.fromhex(x) if by_id[name]['sign']=='negative' else float.fromhex(x)).hex())
    for checkpoint in sorted((ROOT/'results').glob('*/normal-domain-chunks/*/checkpoint.sqlite')):
        folder=checkpoint.parent;db=search.connect(checkpoint)
        config=json.loads(db.execute("SELECT value FROM meta WHERE key='config'").fetchone()[0])
        assert config['target_m']<=180
        digest,manifest=search.verify_build(ROOT/config['build_directory']);assert digest==config['build_manifest_sha256']
        if args.certifying and (digest not in CERTIFYING_MANIFESTS or manifest.get('proof_counter_width_bits')!=64 or config.get('baseline_policy')!='disabled'):
            db.close();continue
        if args.certifying and manifest.get('economized_degree9'):
            from normal_economization_evidence import validate
            validate(digest,ROOT/CERTIFYING_VALIDATIONS[digest])
        # Read a coherent SQLite snapshot, even if a writer is running.
        db.execute('BEGIN');chunk=search.audit(db,folder,config,jobs)
        accepted=[dict(c) for c in db.execute("SELECT * FROM cells WHERE state='search_completed'")]
        if args.certifying:
            for c in accepted:
                assert c['b']-c['a']<=2**48,'counter proof requires chunks of at most 2^48 inputs'
                record=json.loads(db.execute('SELECT record FROM attempts WHERE cell=? ORDER BY id DESC LIMIT 1',(c['id'],)).fetchone()[0])
                argv=record['command']
                assert (int(search.option(argv,'-d')),int(search.option(argv,'-alpha'))) in {(1,1),(2,2),(3,2),(9,4)}
                assert 0<=int(search.option(argv,'-t'))<=48 and search.option(argv,'-prec')=='384'
                assert search.option(argv,'-m')=='180' and 1<=int(search.option(argv,'-nthreads'))<=512
        leaves.extend(accepted);db.commit();db.close()
        candidate_inputs.update(chunk['candidate_inputs'])
        campaigns.append({'directory':folder.relative_to(ROOT).as_posix(),'configuration':config,
                          'completed_chunk_leaves':chunk['completed_chunk_leaves']})
    cert=ROOT/'results/2026-11-02/normal-tail-certificate.json';data=json.loads(cert.read_text())
    validation=ROOT/'results/2026-11-02/normal-tail-validation.json';attestation=json.loads(validation.read_text())
    assert search.sha(cert)==attestation['certificate_sha256']
    assert search.sha(ROOT/'src/normal_tail_table.hpp')==attestation['runtime_header_sha256']
    for name,h in attestation['source_sha256'].items():assert search.sha(ROOT/name)==h,name
    lines,stats=validate_structure(data)
    if args.replay_tail_endpoints:
        exe=ROOT/'build/normal-tail-certificate.exe';assert search.sha(exe)==attestation['tool_sha256']
        result=subprocess.run([str(exe),'verify'],input=lines,capture_output=True,text=True,cwd=ROOT,check=True)
        assert result.stdout.strip()==f'verified_endpoints={stats["retained_endpoints"]}'
    details=[];total=0;search_total=0;by_id={j['id']:j for j in jobs}
    for j in jobs:
        searched=[]
        if j['id'] in basefound:searched.append((j['t0'],j['t1']))
        searched.extend((c['a'],c['b']) for c in leaves if c['job']==j['id'])
        searched=merge(searched);search_count=sum(b-a for a,b in searched)
        certified=[];origin=bits(__import__('math').ldexp(float(j['t0']),j['e_in']-53))
        for r in data['regions']:
            if r['negative_input']!=(j['sign']=='negative'):continue
            a=max(origin,int(r['first_bits'],16));b=min(origin+j['input_count'],int(r['end_bits'],16))
            if a<b:certified.append((j['t0']+a-origin,j['t0']+b-origin))
        combined=merge(searched+certified);count=sum(b-a for a,b in combined)
        assert 0<=search_count<=count<=j['input_count']
        total+=count;search_total+=search_count
        details.append({'job':j['id'],'required_inputs':j['input_count'],'searched_inputs':search_count,
                        'certified_or_searched_inputs':count,'complete':count==j['input_count'],
                        'covered_mantissa_intervals':combined})
    result={'required_active_inputs':required,'unique_searched_inputs':search_total,
       'unique_certified_or_searched_inputs':total,'additional_inputs_from_constant_certificates':total-search_total,
       'complete_jobs':sum(j['complete'] for j in details),'required_jobs':len(jobs),
       'pending_jobs':[j['job'] for j in details if not j['complete']],
       'domain_coverage_complete':total==required,'target_hardness_bits_on_searched_domain':180,
       'constant_certificate':{'sha256':search.sha(cert),**stats,'attestation_hash_verified':True,
          'endpoint_replay_performed':args.replay_tail_endpoints},
       'baseline_coverage_sha256':search.sha(basepath),'chunk_campaigns':campaigns,'candidate_inputs':sorted(candidate_inputs),
       'search_algorithm_formally_verified':False,'all_input_successful_totality_proved':False,
       'certifying_source_builds_only':args.certifying,
       'per_job':details,'auditor_sha256':search.sha(Path(__file__))}
    filename='normal-certifying-coverage.json' if args.certifying else 'normal-combined-coverage.json'
    target=(ROOT/args.output).resolve() if args.output else ROOT/'results'/args.run_date/filename
    target.parent.mkdir(parents=True,exist_ok=True)
    publish(target,result)
    print('Complete input regions:',result['complete_jobs'],'/',len(jobs))
    print('Unique searched or directly certified inputs:',total,'/',required)
    print('Additional coverage from constant certificates:',total-search_total)
    print('Global successful totality: NOT PROVED')
    return 2 if args.require_complete and total!=required else 0
if __name__=='__main__':raise SystemExit(main())
