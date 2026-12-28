import gzip, json, subprocess, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
import pipeline as p

class TestPipeline(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.d=Path(self.tmp.name); self.a=self.d/'a.fq'; self.b=self.d/'b.fq'; self.ref=self.d/'ref.fa'; self.sheet=self.d/'samples.tsv'; self.out=self.d/'out'
        self.a.write_text('@x/1\nACGT\n+\nIIII\n'); self.b.write_text('@x/2\nACGT\n+\nIIII\n'); self.ref.write_text('>chr1\nACGT\n'); self.sheet.write_text('sample_id\tread1\tread2\nS1\ta.fq\tb.fq\n')
    def tearDown(self): self.tmp.cleanup()
    def args(self): return ['--reference',str(self.ref),'--samples',str(self.sheet),'--out',str(self.out),'--ploidy','2']
    def test_pairs(self): self.assertEqual(p.validate_pair(self.a,self.b),1)
    def test_mismatch(self):
        self.b.write_text('@y/2\nACGT\n+\nIIII\n'); self.assertRaises(ValueError,p.validate_pair,self.a,self.b)
    def test_mate_suffix(self):
        self.b.write_text('@x/1\nACGT\n+\nIIII\n'); self.assertRaises(ValueError,p.validate_pair,self.a,self.b)
    def test_length(self):
        self.b.write_text('@x/2\nACGT\n+\nIII\n'); self.assertRaises(ValueError,p.validate_pair,self.a,self.b)
    def test_empty(self):
        self.a.write_text(''); self.b.write_text(''); self.assertRaises(ValueError,p.validate_pair,self.a,self.b)
    def test_truncated(self):
        self.b.write_text('@x/2\nACGT\n+\n'); self.assertRaises(ValueError,p.validate_pair,self.a,self.b)
    def test_unequal_count(self):
        self.b.write_text(self.b.read_text()+'@y/2\nACGT\n+\nIIII\n'); self.assertRaises(ValueError,p.validate_pair,self.a,self.b)
    def test_gzip(self):
        b=self.d/'b.fq.gz'; b.write_bytes(gzip.compress(self.b.read_bytes())); self.assertEqual(p.validate_pair(self.a,b),1)
    def test_gzip_truncated(self):
        b=self.d/'b.fq.gz'; b.write_bytes(gzip.compress(self.b.read_bytes())[:-5]); self.assertRaises((EOFError,OSError),p.validate_pair,self.a,b)
    def test_ref(self): self.assertEqual(p.validate_reference(self.ref),{'contigs':1,'bases':4})
    def test_duplicate_contig(self):
        self.ref.write_text('>chr1\nACGT\n>chr1\nACGT\n'); self.assertRaises(ValueError,p.validate_reference,self.ref)
    def test_empty_contig(self):
        self.ref.write_text('>chr1\n>chr2\nACGT\n'); self.assertRaises(ValueError,p.validate_reference,self.ref)
    def test_bad_bases(self):
        self.ref.write_text('>chr1\nACGTZ\n'); self.assertRaises(ValueError,p.validate_reference,self.ref)
    def test_sheet_relative(self): self.assertEqual(p.read_samples(self.sheet),[('S1',self.a,self.b)])
    def test_sheet_duplicate(self):
        self.sheet.write_text(self.sheet.read_text()+'S1\ta.fq\tb.fq\n'); self.assertRaises(ValueError,p.read_samples,self.sheet)
    def test_sheet_reuse(self):
        self.sheet.write_text('sample_id\tread1\tread2\nS1\ta.fq\ta.fq\n'); self.assertRaises(ValueError,p.read_samples,self.sheet)
    def test_sheet_unsafe_id(self):
        self.sheet.write_text('sample_id\tread1\tread2\n../x\ta.fq\tb.fq\n'); self.assertRaises(ValueError,p.read_samples,self.sheet)
    def test_sheet_header(self):
        self.sheet.write_text('sample\tread1\tread2\nS1\ta.fq\tb.fq\n'); self.assertRaises(ValueError,p.read_samples,self.sheet)
    def test_hash(self):
        self.a.write_bytes(b'abc'); self.assertEqual(p.sha256(self.a),'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad')
    def test_commands(self):
        a=p.parse_args(self.args()); cmds={n:c for n,c,_ in p.commands(a,p.read_samples(self.sheet),self.out)}; self.assertIn('bwa',cmds['S1_map'][0]); self.assertIn('@RG\\tID:S1\\tSM:S1\\tPL:ILLUMINA\\tLB:S1',cmds['S1_map'][0]); self.assertIn('--ploidy-file',cmds['joint_call'][1]); self.assertIn('FORMAT/DP,FORMAT/AD',cmds['joint_call'][0]); self.assertIn('QUAL<30 || QUAL="."',cmds['filter'][0]); self.assertIn('PASS',cmds['extract_pass'][0])
    def test_plan(self):
        r=subprocess.run([sys.executable,str(Path(p.__file__)),*self.args(),'--plan'],capture_output=True,text=True); self.assertEqual(r.returncode,0,r.stderr); self.assertEqual(json.loads(r.stdout)['mode'],'PLAN_ONLY'); self.assertFalse(self.out.exists())
    def test_existing_output(self):
        self.out.mkdir(); self.assertEqual(p.main(self.args()+['--plan']),2)
    def test_missing_dependency_report(self):
        with patch.object(p,'tool_versions',side_effect=RuntimeError('missing test tool')): self.assertEqual(p.main(self.args()),2)
        self.assertEqual(json.loads((self.out/'summary.json').read_text())['status'],'FAIL'); self.assertTrue((self.out/'report.html').exists())
    def test_pipe_failure(self):
        self.out.mkdir(); (self.out/'logs').mkdir(); (self.out/'provenance').mkdir(); runner=p.Runner(self.out)
        with self.assertRaises(RuntimeError): runner.run('pipe_fail',[[sys.executable,'-c','import sys; sys.exit(7)'],[sys.executable,'-c','import sys; sys.stdin.read()']],None)
        self.assertEqual(json.loads((self.out/'provenance/steps.jsonl').read_text())['returncodes'],[7,0])
    def test_pipe_success(self):
        self.out.mkdir(); (self.out/'logs').mkdir(); (self.out/'provenance').mkdir(); runner=p.Runner(self.out); result=self.out/'answer.txt'
        runner.run('pipe_ok',[[sys.executable,'-c','print("abc")'],[sys.executable,'-c','import sys; print(sys.stdin.read().strip().upper())']],str(result)); self.assertEqual(result.read_text(),'ABC\n')
    def test_demo_generator(self):
        d=self.d/'demo'; subprocess.run([sys.executable,str(Path(p.__file__).parent/'scripts/make_demo.py'),str(d)],check=True,capture_output=True); rows=p.read_samples(d/'samples.tsv'); self.assertEqual(len(rows),2); self.assertEqual([p.validate_pair(x,y) for _,x,y in rows],[431,431]); self.assertEqual(p.validate_reference(d/'reference.fa')['bases'],2400)

    def test_tool_version_non_utf8(self):
        fake=self.d/'bwa'
        fake.write_text("#!/bin/sh\nprintf 'BWA\\253\\n' >&2\nexit 1\n")
        fake.chmod(0o755)
        with patch.object(p,'TOOLS',('bwa',)), patch.dict('os.environ',{'PATH':str(self.d)}):
            self.assertEqual(p.tool_versions()['bwa'],r'BWA\xab')

if __name__=='__main__': unittest.main()
