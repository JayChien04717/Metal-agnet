"""Repository integrity checks: no shadowed modules, broken links, syntax errors, or stale gdspy imports."""
from __future__ import annotations

import ast
from pathlib import Path
import re
import sys
import unittest
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / 'code' / 'general') not in sys.path:
    sys.path.insert(0, str(ROOT / 'code' / 'general'))

import validate_schemas  # noqa: E402


class TestRepoIntegrity(unittest.TestCase):
    def test_no_shadowed_pattern_design_modules(self):
        pd = ROOT / 'pattern design'
        root_py = {p.name for p in pd.glob('*.py') if p.name != '__init__.py'}
        sub_py = {
            p.name: p.relative_to(pd).as_posix()
            for p in pd.rglob('*.py')
            if p.parent != pd and '__pycache__' not in p.parts and p.name != '__init__.py'
        }
        collisions = sorted(name for name in root_py if name in sub_py)
        self.assertEqual(collisions, [], f'Shadowed duplicate modules in pattern design/: {collisions}')

    def test_no_stale_pattern_design_gds_tools(self):
        self.assertFalse((ROOT / 'pattern design' / 'gds_tools.py').exists())

    def test_no_gdspy_in_shared_code_or_components(self):
        offenders = []
        for base in (ROOT / 'code', ROOT / 'pattern design'):
            for p in base.rglob('*.py'):
                if '__pycache__' in p.parts:
                    continue
                txt = p.read_text(encoding='utf-8', errors='ignore')
                if re.search(r'\b(import gdspy|from gdspy)\b', txt):
                    offenders.append(p.relative_to(ROOT).as_posix())
        self.assertEqual(offenders, [], f'Legacy gdspy imports remain in: {offenders}')

    def test_no_broken_core_markdown_links(self):
        md_files = (
            [ROOT / 'README.md', ROOT / 'AGENTS.md', ROOT / 'code' / 'README.md']
            + list((ROOT / 'skill').rglob('*.md'))
            + list((ROOT / 'note').rglob('*.md'))
        )
        # Strip inline code spans before scanning for markdown links
        code_span = re.compile(r'`[^`]*`')
        link_re = re.compile(r'\]\(([^)#]+)(?:#[^)]*)?\)')
        broken = []
        for mf in sorted(md_files):
            txt = code_span.sub('', mf.read_text(encoding='utf-8', errors='ignore'))
            for m in link_re.finditer(txt):
                target = m.group(1).strip()
                if target.startswith(('http://', 'https://', 'mailto:')):
                    continue
                tp = (mf.parent / unquote(target)).resolve()
                if not tp.exists():
                    broken.append((mf.relative_to(ROOT).as_posix(), target))
        self.assertEqual(broken, [], f'Broken markdown links: {broken}')

    def test_shared_python_syntax(self):
        for base in (ROOT / 'code', ROOT / 'pattern design'):
            for p in sorted(base.rglob('*.py')):
                if '__pycache__' in p.parts:
                    continue
                src = p.read_text(encoding='utf-8')
                ast.parse(src, filename=str(p))

    def test_aedt_messages_not_hardcoded(self):
        txt = (ROOT / 'code' / 'aedt' / 'aedt_messages.py').read_text(encoding='utf-8')
        self.assertNotIn('Design6_TXT', txt)

    def test_all_designs_pass_json_schemas(self):
        reports = [validate_schemas.check_design_dir(d) for d in validate_schemas.all_design_dirs(ROOT)]
        failures = [r for r in reports if not r['passed']]
        self.assertEqual(failures, [], f'Schema failures: {failures}')


if __name__ == '__main__':
    unittest.main()
