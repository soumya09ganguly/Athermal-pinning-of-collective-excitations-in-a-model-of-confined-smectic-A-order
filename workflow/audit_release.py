"""Audit committed source/input identities and the selective release payload."""
from pathlib import Path
import argparse,hashlib,json,os
ROOT=Path(__file__).resolve().parents[1]
SEAL='provenance/RELEASE_MANIFEST.json'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def payload(root=ROOT):
 for directory,dirs,names in os.walk(root,followlinks=False):
  parent=Path(directory);relative=parent.relative_to(root)
  dirs[:]=sorted(name for name in dirs if name not in {'.git','.venv','generated','__pycache__'}
                 and not (parent/name).is_symlink()
                 and not (relative.parts and relative.parts[0]=='research' and name=='build'))
  for name in sorted(names):
   p=parent/name;r=p.relative_to(root)
   if not p.is_file() or p.is_symlink() or p.suffix in {'.pyc','.o','.so','.a'} or r.as_posix()==SEAL:continue
   yield p
def inspect(root=ROOT):
 files=list(payload(root));errors=[];source_manifest=json.loads((root/'provenance/SOURCE_MANIFEST.json').read_text());sources=source_manifest['files']
 for row in source_manifest.get('excluded_files',[]):
  if (root/row['public_path']).exists():errors.append('Excluded source reintroduced: '+row['public_path'])
 for name in ['SOURCE_MANIFEST','INPUT_MANIFEST']:
  for row in json.loads((root/'provenance'/(name+'.json')).read_text())['files']:
   p=root/row['public_path']
   if not p.is_file() or sha(p)!=row['sha256']:errors.append('Identity mismatch: '+row['public_path'])
 for p in files:
  r=p.relative_to(root)
  if p.stat().st_size>=25*2**20:errors.append('Oversized file: '+str(r))
  if p.suffix in {'.zip','.gz','.gif','.bin','.jsonl','.pack','.bundle'}:errors.append('Excluded generated/archive type: '+str(r))
  if p.suffix=='.npz' and r.parts[0] not in {'experiments','reference_data'}:errors.append('Array outside fixed-input/reference selection: '+str(r))
  if any(x in {'.aws','.codex','.agents'} for x in r.parts):errors.append('Private-tool folder: '+str(r))
 total=sum(p.stat().st_size for p in files)
 if total>80*2**20:errors.append('Selection exceeds the 80 MiB review budget.')
 return dict(status='FAIL' if errors else 'PASS',source_paths=len(sources),files=len(files),bytes=total,MiB=round(total/2**20,3),errors=errors)
def verify_seal(root=ROOT):
 data=json.loads((root/SEAL).read_text())['files'];actual={p.relative_to(root).as_posix():p for p in payload(root)};errors=[]
 for n in sorted(set(actual)^set(data)):errors.append('Unlisted or missing: '+n)
 for n,row in data.items():
  if n in actual and (actual[n].stat().st_size!=row['bytes'] or sha(actual[n])!=row['sha256']):errors.append('Changed: '+n)
 return errors
def main():
 p=argparse.ArgumentParser();p.add_argument('--seal',action='store_true');a=p.parse_args();result=inspect()
 if result['errors']:print(json.dumps(result,indent=2));raise SystemExit(1)
 if a.seal:
  data={p.relative_to(ROOT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in payload()}
  (ROOT/SEAL).write_text(json.dumps(dict(files=data,scope='Selected payload excluding this seal, Git state and generated outputs.'),indent=2,sort_keys=True)+'\n')
 elif (ROOT/SEAL).exists():result['errors']+=verify_seal()
 result['status']='FAIL' if result['errors'] else 'PASS';print(json.dumps(result,indent=2))
 if result['errors']:raise SystemExit(1)
if __name__=='__main__':main()
