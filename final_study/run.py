"""Portable task-parallel runner. Each OpenFOAM solve is strictly serial."""
from pathlib import Path
import argparse,concurrent.futures,hashlib,json,os,re,shutil,subprocess,time
STUDY=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--group',choices=['all','matrix','convergence','shear_control','extra','verification'],default='verification')
parser.add_argument('--case',help='Optional exact case id, e.g. convergence/pipe1D__N250')
parser.add_argument('--workers',type=int,default=2)
parser.add_argument('--solver',type=Path,default=STUDY/'generated/bin/SWEshockFoam-final')
parser.add_argument('--output',type=Path,default=STUDY/'generated/runs')
parser.add_argument('--resume',action='store_true',help='Skip completed End cases; never overwrite incomplete runs')
args=parser.parse_args()
assert args.workers>0
rows=json.loads((STUDY/'manifest.json').read_text())
rows=[r for r in rows if (args.group=='all' or r['group']==args.group) and (not args.case or r['id']==args.case)]
assert rows,'No matching cases'
assert args.solver.is_file(),'Build first: bash final_study/build.sh'
results=[]
def run(row):
    source=STUDY/row['input'];dest=args.output/row['id']
    for name,want in row['input_hashes'].items():
        assert hashlib.sha256((source/name).read_bytes()).hexdigest()==want,'Changed input: '+row['id']+'/'+name
    if dest.exists():
        if args.resume and (dest/'log.SWEshockFoam').is_file() and (dest/'log.SWEshockFoam').read_text().strip().endswith('End'):
            return dict(id=row['id'],status='reused')
        raise RuntimeError('Refuse overwrite: '+str(dest)+'; choose another --output for a fresh run')
    shutil.copytree(source,dest)
    (dest/'constant').mkdir(exist_ok=True)
    for command,log in [('blockMesh','log.blockMesh')]+([('setFields','log.setFields')] if row.get('set_fields') else []):
        with (dest/log).open('x') as out:subprocess.run([command],cwd=dest,stdout=out,stderr=subprocess.STDOUT,check=True)
    started=time.monotonic()
    command=[str(args.solver.resolve())]
    if Path('/usr/bin/time').exists():command=['/usr/bin/time','-v','-o',str((dest/'resources.txt').resolve())]+command
    with (dest/'log.SWEshockFoam').open('x') as out:
        subprocess.run(command,cwd=dest,stdout=out,stderr=subprocess.STDOUT,check=True,env=dict(os.environ,LC_ALL='C'))
    assert (dest/'log.SWEshockFoam').read_text().strip().endswith('End')
    result=dict(id=row['id'],status='End',solver_wall_seconds=time.monotonic()-started,serial_processes=1)
    if (dest/'resources.txt').exists():
        t=(dest/'resources.txt').read_text()
        get=lambda key:float(re.search(re.escape(key)+r':\s*([\d.]+)',t)[1])
        result.update(cpu_hours=(get('User time (seconds)')+get('System time (seconds)'))/3600,
                      peak_rss_MiB=get('Maximum resident set size (kbytes)')/1024)
    print(json.dumps(result),flush=True)
    return result
with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
    for result in pool.map(run,rows):results.append(result)
args.output.mkdir(parents=True,exist_ok=True)
(args.output/('run_'+args.group+'.json')).write_text(json.dumps(results,indent=2))
