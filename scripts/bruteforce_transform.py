"""Search high-sensitivity tails after pre-screening near-maximal transform error."""
import json
import subprocess
import bruteforce_normal as base

def main():
    root=base.ROOT;build=root/'build/normal-bruteforce'
    reports=root/'results/2026-11-02/bruteforce-transform';reports.mkdir(parents=True,exist_ok=True)
    rawdir=root/'results/raw/normal-transform';rawdir.mkdir(parents=True,exist_ok=True)
    sources=[*base.SOURCES,'src/normal_transform_scan.cpp','scripts/bruteforce_transform.py']
    hashes={name:base.digest(root/name) for name in sources}
    command=['g++','-std=c++17','-O2','-fopenmp','-fno-fast-math','-ffp-contract=off',
             '-Wall','-Wextra','-Werror','-pedantic','src/normal_transform_scan.cpp',
             'src/sqrt2_rounding.cpp','-o',str(build/'normal-transform-scan.exe')]
    subprocess.run(command,cwd=root,check=True)
    inputs=rawdir/'inputs.bin'
    subprocess.run([str(build/'normal-transform-scan.exe'),str(2**27),str(inputs),str(reports/'filter.json')],
                   cwd=root,check=True)
    exe=build/'normal-bruteforce.exe'
    def run(name,mode,path):
        cmd=[str(exe),str(path),str(reports/(name+'.json')),mode,'4','1000']
        with (reports/(name+'.log')).open('w',encoding='utf-8') as log:
            p=subprocess.Popen(cmd,cwd=root,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                               text=True,encoding='utf-8',errors='replace')
            for line in p.stdout:log.write(line);log.flush();print(line,end='',flush=True)
            code=p.wait()
        if code:raise RuntimeError(f'{name} failed with {code}; report retained')
        return json.loads((reports/(name+'.json')).read_text())
    screen=run('screen','screen',inputs)
    deep=set()
    for m in screen['methods']:
        if not m['wrong']:continue
        key=base.order(float.fromhex(m['worst']['x']))
        deep.update(base.unorder(key+delta) for delta in range(-4,5))
    for h in screen['hardest_inputs'][:32]:deep.add(base.raw(float.fromhex(h['x'])))
    deep_path=rawdir/'deep-inputs.bin';base.write_inputs(deep_path,[(28,b) for b in sorted(deep)])
    run('deep','deep',deep_path)
    for name,digest in hashes.items():assert base.digest(root/name)==digest,name
    base.save(reports/'manifest.json',{'source_sha256':hashes,'filter_build_command':command,
        'input_sha256':base.digest(inputs),'input_path':inputs.relative_to(root).as_posix(),
        'deep_input_sha256':base.digest(deep_path),'deep_input_path':deep_path.relative_to(root).as_posix(),
        'filter_is_not_a_proved_complete_hardcase_search':True,'all_input_bound_proved':False})
    for m in screen['methods']:print(m['name'],'wrong',m['wrong'],'max steps',m['worst']['rank_distance'],m['worst'],flush=True)

if __name__=='__main__':main()
