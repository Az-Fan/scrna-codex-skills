"""Freeze/compare public deliverables from the synthetic fixture, excluding logs and caches."""
import argparse
import ast
from collections import Counter
import gzip
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / 'release/fixture-deliverables.json'


def inventory(output):
    specs = json.loads((ROOT / 'release/output-baseline.json').read_text())
    report = json.loads((output / 'e2e-report.json').read_text())
    if report['status'] != 'passed' or set(report['skills']) != set(specs['expected']):
        raise ValueError("Require one complete passing 18-module fixture run")
    files = {}
    for module in specs['expected']:
        for file in sorted((output / module).rglob('*')):
            key = file.relative_to(output).as_posix()
            if '_provenance' in file.parts or not file.is_file():
                continue
            item = {}
            if file.name.endswith(('.tsv', '.tsv.gz')):
                opener = gzip.open if file.suffix == '.gz' else open
                with opener(file, 'rt', encoding='utf-8') as stream:
                    item['columns'] = stream.readline().rstrip('\r\n').split('\t')
                    item['rows'] = sum(1 for _ in stream)
            if file.suffix == '.pdf':
                blob = file.read_bytes()
                if not blob.startswith(b'%PDF-') or b'%%EOF' not in blob[-1024:]:
                    raise ValueError("Invalid PDF: " + key)
                # Count page dictionaries produced by the fixture's R and Matplotlib devices.
                count = len(re.findall(rb'/Type\s*/Page\b', blob))
                if count:
                    item['pages'] = count
            files[key] = item
    return files


def table_contents(root, key):
    path = root / key
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8') as f:
        original = f.read()
    content = original.replace(str(root.resolve()) + '/', '<OUTPUT>/')
    if key == '13-scrna-test-cell-abundance/task_status.tsv':
        lines = content.splitlines()
        col = lines[0].split('\t').index('duration_seconds')
        for i in range(1, len(lines)):
            row = lines[i].split('\t')
            if float(row[col]) < 0:
                raise ValueError('Negative runtime')
            row[col] = '<DURATION>'
            lines[i] = '\t'.join(row)
        content = '\n'.join(lines)
    if key == '17-scrna-infer-grn/motif_enrichment.tsv':
        # pySCENIC records an unordered set of context labels as a string.
        content = re.sub(r"frozenset\((\{[^{}]*\})\)",
                         lambda m: repr(sorted(ast.literal_eval(m.group(1)))), content)
    return original, content


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--snapshot',type=Path, help='Write a new fixture snapshot without replacing any existing file')
    parser.add_argument('--reference',type=Path, help='Compare table values with another run in the same environments')
    args = parser.parse_args()
    files = inventory(args.output)
    print(len(files), 'files', Counter(Path(p).suffix for p in files))
    print(sum(d.get('pages', 0) for d in files.values()),'PDF pages detected')
    if args.snapshot:
        with args.snapshot.open('x') as f:
            json.dump(files, f, sort_keys=True, ensure_ascii=False, indent=1)
            f.write('\n')
        return
    expected = json.loads(BASELINE.read_text())
    missing = expected.keys() - files.keys()
    changed = [k for k in files.keys() & expected.keys() if expected[k] != files[k]]
    extra = files.keys() - expected.keys()
    if missing or changed or extra:
        raise SystemExit(f'Missing={sorted(missing)}, changed={sorted(changed)}, extra={sorted(extra)}')
    if args.reference:
        identical, normalized, changed = [], [], []
        for key, item in files.items():
            if 'columns' not in item:
                continue
            a, x = table_contents(args.reference, key)
            b, y = table_contents(args.output, key)
            (identical if a == b else normalized if x == y else changed).append(key)
        print(f'TSV identical={len(identical)}, equivalent={len(normalized)}, changed={len(changed)}')
        for key in normalized:
            print('Equivalent:', key)
        if changed:
            raise SystemExit(f'Different values in {changed}')
    print('PASS: paths, TSV headers and line counts, detected PDF pages')


if __name__ == '__main__':
    main()
