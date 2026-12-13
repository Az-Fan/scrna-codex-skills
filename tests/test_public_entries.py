"""Check discovery, the legacy CLI, standalone builds and approval boundaries."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'scripts'), str(ROOT / 'toolkit/python')]
import install_skills
import scrna_runtime


class PublicEntries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls.tmp.name) / "installed"
        with contextlib.redirect_stdout(io.StringIO()):
            install_skills.install_skills(cls.root)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_discovery_links_and_legacy_paths(self):
        docs = list(self.root.rglob('SKILL.md'))
        self.assertEqual(len(docs), 12)
        self.assertEqual({f.parent.name for f in docs}, set(install_skills.ENTRIES))
        self.assertEqual(len(install_skills.MODULES), 18)
        for guide in docs + list(self.root.rglob('GUIDE.md')):
            for target in re.findall(r'\]\(([^)]+)\)', guide.read_text()):
                if '://' not in target:
                    self.assertTrue((guide.parent / target.split('#')[0]).exists(), (guide,target))
        for module in install_skills.MODULES:
            old = self.root / module
            self.assertTrue((old / 'references/config.example.json').is_file())
            cli = old / "scripts/run.py"
            subprocess.run([sys.executable, cli, '--help'], check=True, capture_output=True)
            if module in install_skills.ALIASES:
                self.assertEqual(cli.resolve(), self.root / install_skills.ALIASES[module] / "scripts/run.py")

    def test_no_ambiguous_execution(self):
        for name, routes in install_skills.ENTRIES.items():
            if len(routes) > 1:
                cmd = [sys.executable, self.root / name / 'scripts/run.py', '--execute']
                result = subprocess.run(cmd, capture_output=True, text=True)
                self.assertEqual(result.returncode, 2)
                self.assertIn('--stage', result.stderr)

    def test_guided_cannot_filter_or_mix_parents(self):
        d = self.root.parent
        cmd = [sys.executable, self.root / '02-scrna-quality-control/scripts/run.py',
               '--stage', 'guided', '--config', d / 'plan.json', '--execute']
        for k in ('calculate', 'review'):
            (d / k).write_text(json.dumps({'input': {'object': k+'.rds'}}))
        plan = {'calculate':'calculate', 'review':'review'}
        for payload, problem in [(dict(plan, filter='filter'), 'Filtering'), (plan, 'same parent')]:
            (d / 'plan.json').write_text(json.dumps(payload))
            result = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(result.returncode, 2)
            self.assertIn(problem, result.stderr)

    def test_pinned_qc_table(self):
        d = self.root.parent
        table = d / 'decision.tsv'
        table.write_text('id\tkeep\na\tTRUE\nb\tFALSE\n')
        skill = '04-scrna-apply-qc-filter'
        cfg = json.loads((self.root / skill / 'references/config.example.json').read_text())
        cfg['input']['decision_table'] = str(table)
        cfg['approval']['decision_sha256'] = hashlib.sha256(table.read_bytes()).hexdigest()
        def messages():
            return str(scrna_runtime.validate(skill, cfg, d / 'config.json'))
        self.assertNotIn('approval.decision_sha256', messages())
        table.write_text('id\tkeep\na\tFALSE\nb\tTRUE\n')
        self.assertIn('approval.decision_sha256', messages())


if __name__ == '__main__':
    unittest.main()
