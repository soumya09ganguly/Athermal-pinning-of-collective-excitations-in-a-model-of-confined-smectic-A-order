#!/usr/bin/env python3
"""Read-only integrity verification for this paused scientific snapshot.

python verify_collection.py [--deep] [--output NEW_REPORT.json]
SHA256SUMS.json excludes itself, its detached digest, and mutable .git metadata.
An optional report refuses overwrite and should be written outside the snapshot.
"""
from pathlib import Path
import argparse,hashlib,json,subprocess,sys,tarfile,datetime
ROOT=Path(__file__).resolve().parent

def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--deep',action='store_true');p.add_argument('--output',type=Path);a=p.parse_args()
 if a.output and a.output.exists():p.error('Output exists; choose a new verification report')
 manifest_path=ROOT/'SHA256SUMS.json';m=json.loads(manifest_path.read_text())
 errors=[]
 if digest(manifest_path)!=(ROOT/'SHA256SUMS.digest').read_text().split()[0]:errors.append('Manifest digest mismatch')
 for name,expected in m['files'].items():
  path=ROOT/name
  if not path.is_file():errors.append('Missing '+name)
  elif digest(path)!=expected['sha256']:errors.append('Changed '+name)
 repo=ROOT/'01_Source_Repository'
 git_status='unavailable'
 try:
  result=subprocess.run(['git','-C',str(repo),'fsck','--full','--no-reflogs'],capture_output=True,text=True)
  head=subprocess.run(['git','-C',str(repo),'rev-parse','HEAD'],capture_output=True,text=True,check=True).stdout.strip()
  if result.returncode or head!=m['git_commit']:errors.append('Git object/commit verification failed')
  git_status='passed' if not result.returncode and head==m['git_commit'] else 'failed'
 except FileNotFoundError:git_status='skipped; git unavailable; source and bundle hashes still checked'
 if a.deep:
  expected=json.loads((ROOT/'05_Verification/ARCHIVE_MEMBER_SHA256.json').read_text())['archives']
  for archive,record in expected.items():
   found={}
   with tarfile.open(ROOT/archive,'r|gz') as tar:
    for member in tar:
     if member.isfile():
      h=hashlib.sha256();f=tar.extractfile(member)
      for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
      if member.name in found:errors.append('Duplicate archive member '+archive+':'+member.name)
      found[member.name]={'sha256':h.hexdigest(),'bytes':member.size}
   if found!=record['members']:errors.append('Archive member mismatch '+archive)
 report={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'passed' if not errors else 'failed','files_verified':len(m['files']),'git':git_status,'deep_archive_check':a.deep,'errors':errors,'note':'Integrity checks only; no new scientific simulations are run.'}
 if a.output:
  a.output.parent.mkdir(parents=True,exist_ok=True)
  with a.output.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
 print(json.dumps(report,indent=2))
 return bool(errors)
if __name__=='__main__':sys.exit(main())
