"""Compare a plain-text Description with this release, paragraph by paragraph.

Pass a UTF-8 file containing just the Description to check a pasted copy.
Without a filename this checks ZENODO.md and the five release digests.
Line wrapping, repeated whitespace and extra blank lines are ignored.
"""
import argparse
import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = [
    "ac4fcac498cc90cf4b983dc9b622365ae35c5a68e16712c3bfeb978027f9446c",
    "a8e91820e04423bbd0169795fabdda582d9970499a83532309d52f937ec00156",
    "6580d5c0fd7744ac0c03df4ef2b8791c7d6fa669ba8f6887c7444018297f885d",
    "db0c0ace2c833480702f238ed3697c8329173e46d32b9043285a859e64282219",
    "5a18a704a25e1511af759e84a1f90c5d562612d10cc9a5cd61e88ddac11849ce"
]


def paragraphs(text):
    lines = text.replace('\r\n', '\n').replace('\r', '\n').replace('\u00a0', ' ')
    return [' '.join(x.split()) for x in re.split(r'\n(?:[^\S\n]*\n)+', lines.strip()) if x.strip()]


def verify(text):
    items = paragraphs(text)
    if len(items) != len(EXPECTED):
        raise SystemExit(f'Expected {len(EXPECTED)} paragraphs, found {len(items)}')
    bad = [i for i, (p, h) in enumerate(zip(items, EXPECTED), 1)
           if hashlib.sha256(p.encode('utf-8')).hexdigest() != h]
    if bad:
        raise SystemExit(f'Description differs in paragraphs {bad}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('copy', nargs='?', type=Path, help='Description only, as UTF-8 text')
    args = parser.parse_args()
    source = (ROOT / 'ZENODO.md').read_text(encoding='utf-8')
    verify(source.split('## Description\n', 1)[1].split('## Keywords\n', 1)[0])
    print('PASS v3.24 Description, all five release paragraphs')
    if args.copy is not None:
        verify(args.copy.read_text(encoding='utf-8-sig'))
        print('PASS supplied text, all five paragraphs match')


if __name__ == '__main__':
    main()
