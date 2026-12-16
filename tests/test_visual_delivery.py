"""Reading views must preserve the calculation directory and its review contract."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / 'toolkit/python'))
import visual_delivery as view


class ReadingView(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=Path(temp.name)
        self.data=self.root/'_data'
        self.data.mkdir()

    def test_dedicated_stage_only(self):
        for d in (self.root,self.root/'config',self.root/'_data'):
            view.publish(d,'01-scrna',dict(exit_status=1,current_files=[]))
        view.publish(self.root,'01-scrna',dict(current_files=[]))
        self.assertEqual(list(self.root.iterdir()),[self.data])

    def test_retained_and_stale(self):
        files=['A/volcano.pdf','B/volcano.pdf','stale.pdf','unverified.pdf','_provenance/test.pdf']
        for name in files:
            f=self.data/name
            f.parent.mkdir(exist_ok=True)
            f.write_bytes(b'synthetic '+name.encode())
        registry=dict(current_files=[files[0],files[-1]],retained_stage_files=[files[1],files[3]],legacy_unverified_files=[files[3]])
        with patch('visual_delivery.shutil.which',return_value=None):
            view.publish(self.data,'11-de',registry)
        self.assertEqual((self.root/'01_Volcano_01.pdf').read_bytes(),b'synthetic A/volcano.pdf')
        self.assertEqual((self.root/'01_Volcano_02.pdf').read_bytes(),b'synthetic B/volcano.pdf')
        self.assertFalse(any(n in (self.root/'RESULTS.md').read_text() for n in files[2:]))
        self.assertTrue(all((self.data/n).read_bytes()==b'synthetic '+n.encode() for n in files))

    def test_protect_unowned_and_edited_files(self):
        md=self.root/'RESULTS.md'
        md.write_text('protected')
        with self.assertRaises(ValueError):view.publish(self.data,'10-score')
        self.assertEqual(md.read_text(),'protected')
        f=self.data/'test.png'
        f.write_bytes(b'png')
        md.rename(self.root/'old.md')
        view.publish(self.data,'10-score')
        p=next(self.root.glob('*.png'))
        p.write_bytes(b'my edits')
        with self.assertRaises(ValueError):view.publish(self.data,'10-score')
        self.assertEqual(p.read_bytes(),b'my edits')

    def test_no_cross_directory_access(self):
        external=self.root/'external.png'
        external.write_bytes(b'outside')
        (self.data/'linked.png').symlink_to(external)
        self.assertEqual(view.gather(self.data,dict(current_files=['../external.png',str(external),'linked.png'])),[])

    def test_task_limitations(self):
        (self.data/'task_status.tsv').write_text('status\tlow_replication_warning\nempty\tTRUE\n')
        view.publish(self.data,'11-de',dict(status='partial',current_files=['task_status.tsv']))
        summary=(self.root/'RESULTS.md').read_text()
        for word in ['偏少','empty','partial','没有可展示']:self.assertIn(word,summary)

    def test_task_counts_and_refresh(self):
        f=self.data/'all_comparisons.tsv'
        f.write_text('population\tcomparison_id\tsignificance\nA\tB\tUp\nA\tB\tNS\n')
        original=hashlib.sha256(f.read_bytes()).hexdigest()
        for _ in range(2):view.publish(self.data,'11-de',dict(current_files=[f.name]))
        self.assertIn('| A | B | 1 | 0 |',(self.root/'RESULTS.md').read_text())
        self.assertEqual(hashlib.sha256(f.read_bytes()).hexdigest(),original)
        self.assertEqual(json.loads((self.root/'.visual.json').read_text())['families'],{})


if __name__=='__main__':unittest.main()
