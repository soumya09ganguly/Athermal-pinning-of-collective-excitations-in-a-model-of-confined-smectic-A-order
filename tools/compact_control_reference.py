"""Author-only lossless packaging of the four immutable historical control inputs."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('archive',type=Path);parser.add_argument('output',type=Path);args=parser.parse_args()
 if args.output.exists():raise RuntimeError('Output exists; original reference retained.')
 archive=args.archive.resolve();plan=json.loads((ROOT/'experiments/controls/CONTROL_INPUTS.json').read_text());arrays={}
 for row in plan['files']:
  path=(archive/row['archive_path']).resolve();path.relative_to(archive);content=path.read_bytes()
  if len(content)!=row['bytes'] or hashlib.sha256(content).hexdigest()!=row['sha256']:raise RuntimeError('Historical input identity mismatch: '+row['archive_path'])
  arrays[row['key']]=np.frombuffer(content,dtype=np.uint8)
 args.output.parent.mkdir(parents=True,exist_ok=True)
 with args.output.open('xb') as stream:np.savez_compressed(stream,**arrays)
 print('Packaged four exact input byte arrays; original scientific hash checks remain unchanged.')
if __name__=='__main__':main()
