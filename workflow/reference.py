"""Extract exact historical control inputs without altering their integrity checks."""
from pathlib import Path
import hashlib
import numpy as np
from support import ROOT,GENERATED,read,save,sha,fresh
def original_control_reference():
 base=ROOT/'experiments/controls';plan=read(base/'CONTROL_INPUTS.json')
 identities={row['public_path']:row['sha256'] for row in read(ROOT/'provenance/INPUT_MANIFEST.json')['files']}
 for name in ['CONTROL_INPUTS.json','stage03_reference.npz']:
  if sha(base/name)!=identities['experiments/controls/'+name]:raise RuntimeError('Historical control input changed: '+name)
 out=GENERATED/'historical_control_reference'
 if out.exists():
  for row in plan['files']:
   if sha(out/row['path'])!=row['sha256']:raise RuntimeError('Extracted historical control changed; retain this attempt.')
  return out
 with np.load(base/'stage03_reference.npz',allow_pickle=False) as arrays:
  if set(arrays.files)!={row['key'] for row in plan['files']}:raise RuntimeError('Control input inventory changed.')
  material=[]
  for row in plan['files']:
   path=(out/row['path']).resolve();path.relative_to(out.resolve())
   data=arrays[row['key']]
   if data.dtype!=np.uint8 or data.ndim!=1:raise RuntimeError('Unexpected control input representation.')
   content=data.tobytes()
   if len(content)!=row['bytes'] or hashlib.sha256(content).hexdigest()!=row['sha256']:raise RuntimeError('Historical control byte identity failed.')
   material.append((path,content))
  fresh(out);out.mkdir(parents=True)
  for path,content in material:path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(content)
 save(out/'PUBLIC_EXTRACTION.json',dict(scope=plan['scope'],container_sha256=sha(base/'stage03_reference.npz'),files=plan['files']))
 return out
