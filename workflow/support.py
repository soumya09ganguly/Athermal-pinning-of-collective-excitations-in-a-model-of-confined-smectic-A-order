"""Isolated public build/run helpers; original scientific source bytes stay fixed."""
from __future__ import annotations
import hashlib,importlib.util,json,os,platform,shlex,shutil,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RESEARCH=ROOT/'research'
DEFAULT=ROOT/'generated'
raw=os.environ.get('SMECTIC_OUTPUT')
if raw and not Path(raw).is_absolute():raise RuntimeError('SMECTIC_OUTPUT must be an absolute path.')
GENERATED=Path(raw or DEFAULT).resolve()
if GENERATED==ROOT or GENERATED in ROOT.parents or (ROOT in GENERATED.parents and not (GENERATED==DEFAULT or DEFAULT in GENERATED.parents)):
 raise RuntimeError('SMECTIC_OUTPUT must not overwrite the release or its inputs.')
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def sha(p):
 with Path(p).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def save(p,value):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);q=p.with_name(p.name+'.pending')
 q.write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n');q.replace(p)
def environment():
 env=os.environ.copy()
 for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[name]='1'
 env.update(PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg',MPLCONFIGDIR=str(GENERATED/'matplotlib-cache'))
 if env.get('CC'):
  command=shlex.split(env['CC'])
  executable=shutil.which(command[0]) if command else None
  if not executable:raise RuntimeError('CC does not select an available C compiler.')
  command[0]=str(Path(executable).resolve())
  folder=GENERATED/'compiler';folder.mkdir(parents=True,exist_ok=True);shim=folder/'cc'
  content='#!/bin/sh\nexec '+shlex.join(command)+' "$@"\n'
  if shim.exists() and shim.read_text()!=content:raise RuntimeError('Compiler selection changed; choose fresh SMECTIC_OUTPUT.')
  if not shim.exists():
   temporary=folder/('cc.'+str(os.getpid())+'.pending');temporary.write_text(content);temporary.chmod(0o755);temporary.replace(shim)
  env['PATH']=str(folder)+os.pathsep+env.get('PATH','')
 return env
def run(command,label,*,cwd=None):
 command=list(map(str,command));log=GENERATED/'logs'/(label+'.log');log.parent.mkdir(parents=True,exist_ok=True)
 index=1
 while True:
  try:stream=log.open('x');break
  except FileExistsError:
   index+=1;log=GENERATED/'logs'/(label+'.attempt_'+str(index)+'.log')
 print('Running',label,'→',log,flush=True);started=time.monotonic()
 with stream:p=subprocess.run(command,cwd=cwd or ROOT,env=environment(),stdout=stream,stderr=subprocess.STDOUT)
 receipt=dict(arguments=command,cwd=str(cwd or ROOT),exit_code=p.returncode,seconds=time.monotonic()-started,log=str(log.relative_to(GENERATED)),console_sha256=sha(log))
 path=GENERATED/'execution.jsonl'
 with path.open('a') as stream:stream.write(json.dumps(receipt,sort_keys=True)+'\n')
 if p.returncode:
  print('\n'.join(log.read_text(errors='replace').splitlines()[-35:]),file=sys.stderr)
  raise RuntimeError(f'{label} failed with exit code {p.returncode}; attempt retained at {log}.')
 return receipt
def load(path,name):
 path=Path(path);spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec);sys.modules[name]=module
 sys.path.insert(0,str(path.parent))
 try:spec.loader.exec_module(module)
 finally:sys.path.pop(0)
 return module
def workspace():
 from audit_release import inspect
 audit=inspect(ROOT)
 if audit['errors']:raise RuntimeError('Distributed original source/input integrity failed: '+str(audit['errors']))
 w=GENERATED/'project';marker=w/'.public-workspace.json';binding=sha(ROOT/'provenance/SOURCE_MANIFEST.json')
 if marker.exists():
  if read(marker)['source_manifest_sha256']!=binding:raise RuntimeError('Workspace source binding changed; choose fresh SMECTIC_OUTPUT.')
  return w
 if w.exists() and any(w.iterdir()):raise RuntimeError('Refusing an unrecognized nonempty workspace.')
 shutil.copytree(RESEARCH/'Codes/FK_Chain',w,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.so','*.o','build','runs','development'))
 shutil.copytree(ROOT/'experiments/test_fixtures',w/'tests/fixtures',dirs_exist_ok=True)
 legacy=ROOT/'experiments/test_fixtures/legacy_stage01'
 if legacy.exists():shutil.copytree(legacy,w/'runs/stage01_baseline',dirs_exist_ok=True)
 save(marker,dict(source_manifest_sha256=binding));return w
def build():
 w=workspace();b=w/'build';b.mkdir(exist_ok=True)
 for name,sources in [('fk_validate',['src/fk.c','src/relax.c','tests/validate.c']),('fk_equilibrium',['src/fk.c','src/relax.c','src/equilibrium.c']),('fk_dynamics',['src/fk.c','src/dynamics.c']),('fk_equilibrium_unit',['src/fk.c','src/relax.c','tests/equilibrium_unit.c'])]:
  command=['cc','-O2','-std=c11','-Wall','-Wextra','-Wpedantic','-Werror','-I'+str(w/'include'),*[w/p for p in sources],'-lm','-o',b/name]
  run(command,'build_'+name,cwd=w)
 save(GENERATED/'BUILD.json',dict(status='PASS',workspace=str(w),compiler=os.environ.get('CC','cc'),platform=platform.platform(),python=platform.python_version()))
 return w
def ensure_built():return workspace() if (GENERATED/'BUILD.json').exists() else build()
def fresh(p):
 p=Path(p)
 if p.exists():raise RuntimeError('Existing attempt retained; choose fresh SMECTIC_OUTPUT: '+str(p))
 return p
