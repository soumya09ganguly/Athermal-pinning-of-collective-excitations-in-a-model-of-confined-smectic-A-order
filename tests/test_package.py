"""Release integrity and output-isolation controls, separate from original science tests."""
from pathlib import Path
import hashlib,json,os,shutil,subprocess,sys,tempfile,unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'workflow'))
from audit_release import inspect,payload,verify_seal
from support import fresh
class Package(unittest.TestCase):
 def test_selected_original_sources_and_inputs_keep_their_bytes(self):
  result=inspect(ROOT);self.assertEqual(result['errors'],[]);self.assertEqual(result['source_paths'],771)
 def test_output_roots_cannot_replace_sources_inputs_or_ancestors(self):
  for target in [ROOT,ROOT.parent,ROOT/'paper',ROOT/'experiments',ROOT/'research',ROOT/'docs']:
   env=dict(os.environ,SMECTIC_OUTPUT=str(target),PYTHONDONTWRITEBYTECODE='1')
   result=subprocess.run([sys.executable,'-B','-c','import support'],cwd=ROOT/'workflow',env=env,capture_output=True)
   self.assertNotEqual(result.returncode,0,str(target))
 def test_relative_output_is_rejected_and_external_absolute_output_is_accepted(self):
  with tempfile.TemporaryDirectory() as folder:
   for target,ok in [('some_relative_directory',False),(folder,True)]:
    env=dict(os.environ,SMECTIC_OUTPUT=target,PYTHONDONTWRITEBYTECODE='1')
    result=subprocess.run([sys.executable,'-B','-c','import support'],cwd=ROOT/'workflow',env=env,capture_output=True)
    self.assertEqual(result.returncode==0,ok)
 def test_existing_attempt_is_retained(self):
  with tempfile.TemporaryDirectory() as folder:
   path=Path(folder)/'attempt';path.mkdir();evidence=path/'evidence.txt';evidence.write_text('retain this attempt')
   with self.assertRaises(RuntimeError):fresh(path)
   self.assertEqual(evidence.read_text(),'retain this attempt')
 def test_generated_and_installed_environments_are_outside_the_payload(self):
  with tempfile.TemporaryDirectory() as folder:
   root=Path(folder);(root/'README.md').write_text('release')
   for name in ['generated/large.bin','.venv/installed.py','.git/config','research/example/build/program','__pycache__/module.pyc']:
    p=root/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text('local output')
   self.assertEqual({p.relative_to(root).as_posix() for p in payload(root)},{'README.md'})
 def test_seal_detects_changed_and_unlisted_files(self):
  with tempfile.TemporaryDirectory() as folder:
   root=Path(folder);(root/'provenance').mkdir();p=root/'example.txt';p.write_bytes(b'original')
   (root/'provenance/RELEASE_MANIFEST.json').write_text(json.dumps(dict(files={'example.txt':dict(bytes=8,sha256=hashlib.sha256(b'original').hexdigest())})))
   self.assertEqual(verify_seal(root),[])
   p.write_bytes(b'modified');(root/'extra.txt').write_text('unexpected')
   errors=verify_seal(root);self.assertIn('Changed: example.txt',errors);self.assertIn('Unlisted or missing: extra.txt',errors)
 def test_actual_release_seal_when_available(self):
  if not (ROOT/'provenance/RELEASE_MANIFEST.json').exists():self.skipTest('Development payload is not sealed yet')
  self.assertEqual(verify_seal(ROOT),[])
 def test_git_selection_matches_payload_when_in_a_checkout(self):
  git=shutil.which('git')
  if not git or not (ROOT/'.git').exists():self.skipTest('Requires a clean Git checkout')
  actual=set(subprocess.check_output([git,'ls-files','-z'],cwd=ROOT).decode().split('\0'))-{''}
  expected={p.relative_to(ROOT).as_posix() for p in payload(ROOT)}
  if (ROOT/'provenance/RELEASE_MANIFEST.json').exists():expected.add('provenance/RELEASE_MANIFEST.json')
  self.assertEqual(actual,expected);self.assertFalse(any(n.startswith('generated/') for n in actual))
 def test_compact_motion_reference_covers_all_original_cases_and_frames(self):
  try:import numpy as np
  except ImportError:self.skipTest('Scientific Python environment required')
  plan=json.loads((ROOT/'reference_data/motion/TRACKS.json').read_text());self.assertEqual(len(plan['cases']),14)
  with np.load(ROOT/'reference_data/motion/primary_tracks.npz',allow_pickle=False) as arrays:
   for name in plan['cases']:
    self.assertEqual(arrays[name+'__centers'].shape,(801,5));self.assertEqual(arrays[name+'__u'].shape,(3,643))
    self.assertEqual(arrays[name+'__time'][0],0);self.assertEqual(arrays[name+'__time'][-1],4000)
 def test_historical_control_extracts_exact_bytes_and_rejects_changed_output(self):
  try:import numpy
  except ImportError:self.skipTest('Scientific Python environment required')
  with tempfile.TemporaryDirectory() as folder:
   env=dict(os.environ,SMECTIC_OUTPUT=folder,PYTHONDONTWRITEBYTECODE='1')
   command=[sys.executable,'-B','-c','from reference import original_control_reference; original_control_reference()']
   first=subprocess.run(command,cwd=ROOT/'workflow',env=env,capture_output=True)
   self.assertEqual(first.returncode,0,first.stderr.decode())
   source=Path(folder)/'historical_control_reference'
   for row in json.loads((ROOT/'experiments/controls/CONTROL_INPUTS.json').read_text())['files']:
    self.assertEqual(hashlib.sha256((source/row['path']).read_bytes()).hexdigest(),row['sha256'])
   damaged=source/'analysis_summary.json';damaged.write_bytes(b'changed')
   self.assertNotEqual(subprocess.run(command,cwd=ROOT/'workflow',env=env,capture_output=True).returncode,0)
   self.assertEqual(damaged.read_bytes(),b'changed')
if __name__=='__main__':unittest.main()
