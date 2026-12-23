#!/usr/bin/env python3
"""Read-only collection integrity check; --deep checks every archived file."""
import argparse,hashlib,json,subprocess,tarfile
from pathlib import Path

def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--deep',action='store_true');a=p.parse_args()
 root=Path(__file__).resolve().parent;fail=[]
 manifest_path=root/'SHA256SUMS.json';manifest=json.loads(manifest_path.read_text())
 expected=(root/'SHA256SUMS.digest').read_text().split()[0]
 if sha(manifest_path)!=expected:fail.append('detached manifest digest')
 for name,record in manifest['files'].items():
  q=root/name
  if not q.is_file() or q.stat().st_size!=record['bytes'] or sha(q)!=record['sha256']:fail.append(name)
 repo=root/'01_Source_Repository'
 for cmd in (['git','-C',str(repo),'fsck','--full'],['git','-C',str(repo),'bundle','verify',str(root/'03_Reproducibility/Source_Repository.bundle')]):
  r=subprocess.run(cmd,capture_output=True,text=True)
  if r.returncode:fail.append(' '.join(cmd))
 head=subprocess.run(['git','-C',str(repo),'rev-parse','HEAD'],capture_output=True,text=True)
 if head.stdout.strip()!=manifest['git_commit']:fail.append('Git HEAD differs')
 archive_count=0
 if a.deep:
  descriptions=json.loads((root/'05_Verification/ARCHIVE_MEMBER_SHA256.json').read_text())['archives']
  for relative,description in descriptions.items():
   observed={}
   with tarfile.open(root/relative,'r:gz') as archive:
    for m in archive:
     if not m.isfile():continue
     if m.name in observed:fail.append('duplicate:'+relative+':'+m.name)
     h=hashlib.sha256();f=archive.extractfile(m)
     for block in iter(lambda:f.read(1048576),b''):h.update(block)
     observed[m.name]={'sha256':h.hexdigest(),'bytes':m.size}
   if observed!=description['members']:fail.append('archive members:'+relative)
   archive_count+=len(observed)
 print(json.dumps({'passed':not fail,'files_checked':len(manifest['files']),'deep_members_checked':archive_count,'failures':fail},indent=2))
 raise SystemExit(bool(fail))

if __name__=='__main__':main()
