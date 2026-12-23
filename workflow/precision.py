"""Run the original precision programme with its sibling imports available."""
from pathlib import Path
import json,sys
project,out,configuration=map(Path,sys.argv[1:])
sys.path.insert(0,str(project/'analysis'))
from stage03_precision_reference import run_reference_campaign
result=run_reference_campaign(json.loads(configuration.read_text())['specifications'],out,
                              stability_backend='sparse_cpu',progress=True)
if not all(row['passed'] for row in result['checks']):
 raise RuntimeError('Original arbitrary-precision checks failed; attempt retained.')
