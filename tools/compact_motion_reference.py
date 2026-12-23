"""Author-only reconstruction of compact comparison arrays from original trajectories."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('motion_run',type=Path)
 parser.add_argument('output',type=Path);args=parser.parse_args()
 if args.output.exists():raise RuntimeError('Output exists; existing reference retained.')
 plan=json.loads((ROOT/'reference_data/motion/TRACKS.json').read_text());arrays={}
 for row in plan['sources']:
  path=args.motion_run/row['source_path']
  with path.open('rb') as stream:digest=hashlib.file_digest(stream,'sha256').hexdigest()
  if digest!=row['source_sha256']:raise RuntimeError('Original trajectory identity mismatch: '+row['case'])
  with np.load(path,allow_pickle=False) as data:
   case=row['case']
   arrays[case+'__time']=data['time']
   arrays[case+'__centers']=data['centers_index_unwrapped']
   for name in ['u','v']:arrays[case+'__'+name]=data[name][plan['snapshot_indices']]
 args.output.parent.mkdir(parents=True,exist_ok=True)
 with args.output.open('xb') as stream:np.savez_compressed(stream,**arrays)
 print('Wrote compact reference; compare array values because NPZ container bytes may vary by library version.')
if __name__=='__main__':main()
