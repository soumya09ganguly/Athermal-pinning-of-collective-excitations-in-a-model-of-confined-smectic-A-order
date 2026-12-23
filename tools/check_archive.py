"""Author-only audit/export of selected originals; reproduction needs no archive."""
from pathlib import Path
import argparse,hashlib,json,shutil
ROOT=Path(__file__).resolve().parents[1]
def sha(path):
 with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def inside(base,relative):
 path=(base/relative).resolve();path.relative_to(base);return path
def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('archive',type=Path,help='Original Smectic-A-Soliton directory')
 parser.add_argument('--copy-to',type=Path,help='New empty directory for selected original sources/inputs only')
 args=parser.parse_args();archive=args.archive.resolve();rows=[]
 for name in ['SOURCE_MANIFEST','INPUT_MANIFEST']:
  rows+=json.loads((ROOT/'provenance'/(name+'.json')).read_text())['files']
 originals=[row for row in rows if row['role']!='compact_validation_reference']
 for row in originals:
  path=inside(archive,row['archive_path'])
  if not path.is_file() or sha(path)!=row['sha256']:raise RuntimeError('Original identity mismatch: '+row['archive_path'])
 for row in json.loads((ROOT/'experiments/controls/CONTROL_INPUTS.json').read_text())['files']:
  if sha(inside(archive,row['archive_path']))!=row['sha256']:raise RuntimeError('Immutable control input mismatch: '+row['archive_path'])
 if args.copy_to:
  destination=args.copy_to.resolve()
  if destination==archive or archive in destination.parents:raise RuntimeError('Choose an export destination outside the original archive.')
  if destination.exists():raise RuntimeError('Destination already exists; existing work is retained.')
  destination.mkdir(parents=True)
  for row in originals:
   source=inside(archive,row['archive_path']);target=inside(destination,row['public_path'])
   target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,target)
   target.chmod(0o755 if source.suffix=='.sh' else 0o644)
  (destination/'SELECTION.json').write_text(json.dumps(dict(files=originals,
   scope='Selected original scientific sources and inputs only. Public drivers, derived compact references, receipts and licensing are in the distribution.'),indent=2)+'\n')
 print(json.dumps(dict(status='PASS',original_paths=len(originals),copy_to=str(args.copy_to) if args.copy_to else None)))
if __name__=='__main__':main()
