"""Offline checks of the public collection. Python 3.10+, standard library only."""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
SECTIONS = {'papers': '英文阶段稿 · Manuscripts', 'research': '证明与笔记 · Proofs',
            'audits': '内部审读 · Reviews', 'verification': '有限核验 · Computations'}


def require(ok, message):
    if not ok:
        raise SystemExit(message)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def result_path(script):
    name = script.with_suffix('.json')
    return name if name.exists() else script.with_name('results.json')


def derived(path, text, refresh):
    block = (text.rstrip() + '\n').encode('utf8')
    if refresh:
        path.write_bytes(block)
    require(path.is_file() and path.read_bytes() == block,
            f'Index or digest mismatch in {path.relative_to(ROOT)}')


def contents(topic, paths):
    lines = ['# ' + topic[:2] + ' · 全部材料 / File index', '',
             '[方向导读](README.md) · [项目首页](../../README.md)', '',
             '按文件的主要用途归类。跨方向的引用保留原路径。', '']
    files = set(paths)
    for kind, title in SECTIONS.items():
        subset = sorted(p for p in files if p.startswith(kind + '/'))
        if not subset:
            continue
        lines += ['## ' + title, '']
        for rel in subset:
            p = ROOT / rel
            key = p.parent.name
            if kind == 'papers' and p.suffix == '.pdf':
                tex = str(Path(rel).with_name('main.tex').as_posix())
                require(tex in files, f'No TeX source for {rel}')
                lines.append(f'- [{key}](../../{rel}) · [TeX](../../{tex})')
            elif kind == 'verification' and p.suffix == '.py':
                out = result_path(p).relative_to(ROOT).as_posix()
                require(out in files, f'No paired result for {rel}')
                lines.append(f'- [{key}/{p.name}](../../{rel}) · [JSON](../../{out})')
            elif kind in ('research', 'audits'):
                first = p.read_text(encoding='utf-8-sig').splitlines()[0].strip('# ')
                label = first if kind == 'research' and first and len(first) < 98 else key + '/' + p.name
                label = label.replace('[', '［').replace(']', '］')
                lines.append(f'- [{label}](../../{rel})')
        lines.append('')
    return '\n'.join(lines)


def check_links():
    count = 0
    for md in ROOT.rglob('*.md'):
        if '.git' in md.parts:
            continue
        for target in re.findall(r'\]\(([^)\n]*)\)', md.read_text(encoding='utf-8-sig')):
            url = urlsplit(target)
            if url.scheme or not url.path:
                continue
            path = (md.parent / unquote(url.path)).resolve()
            require(path.is_relative_to(ROOT) and path.exists(),
                    f'Broken reference: {md.relative_to(ROOT)} -> {target}')
            count += 1
    return count


def replay(scripts):
    # Some older scripts rewrite JSON. Run only in an isolated copy of the data.
    with TemporaryDirectory(prefix='mq-check-') as folder:
        tmp = Path(folder)
        shutil.copytree(ROOT / 'verification', tmp / 'verification')
        for script in scripts:
            saved = result_path(script)
            local = tmp / script.relative_to(ROOT)
            result = tmp / saved.relative_to(ROOT)
            result.unlink()
            subprocess.run([sys.executable, '-B', str(local)], cwd=tmp, check=True,
                           stdout=subprocess.DEVNULL)
            require(result.read_bytes() == saved.read_bytes(), 'Replay mismatch: ' + script.name)
    print(f'Regenerated {len(scripts)} JSON results byte for byte.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refresh', action='store_true', help='Regenerate indexes and digests after editing')
    parser.add_argument('--rerun', action='store_true', help='Execute all verification scripts in a temporary copy')
    args = parser.parse_args()
    topics = json.loads((ROOT / 'catalog.json').read_bytes())
    require(len(topics) == 5, 'Expected five topics')
    paths = [p for group in topics.values() for p in group]
    actual = {f.relative_to(ROOT).as_posix() for directory in SECTIONS
              for f in (ROOT / directory).rglob('*') if f.is_file() and '__pycache__' not in f.parts}
    require(len(paths) == len(set(paths)) and actual == set(paths),
            f'Duplicate or uncatalogued paths: {sorted(actual ^ set(paths))}')
    for topic, items in topics.items():
        require(re.fullmatch(r'0[1-5]-[a-z-]+', topic), 'Invalid topic')
        derived(ROOT / 'directions' / topic / 'files.md', contents(topic, items), args.refresh)
    scripts = sorted(ROOT / p for p in paths if p.endswith('.py'))
    for script in scripts:
        ast.parse(script.read_bytes(), filename=script.name, feature_version=(3, 10))
        record = json.loads(result_path(script).read_bytes())
        require(digest(script) in json.dumps(record), f'Script hash mismatch: {script.name}')
    require(len(scripts) == sum(p.endswith('.json') for p in paths), 'Unexpected JSON count')
    block = '\n'.join(f'{digest(ROOT / p)}  {p}' for p in sorted(paths + ['catalog.json', 'HISTORY.md']))
    derived(ROOT / 'SHA256SUMS', block, args.refresh)
    print(f'PASS: {len(topics)} topics, {len(paths)} files, {len(scripts)} scripts, {check_links()} local links.')
    if args.rerun:
        replay(scripts)


if __name__ == '__main__':
    main()
