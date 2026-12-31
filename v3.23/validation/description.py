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
    "10de6ae793e099fec97868dab4d21b06036912c2dad0e0f86c040254924c79a1",
    "ea007829f0f926f882d5429a71671ea010392e4c7fe383a060daeac942250a49",
    "d76d2af302238ea6a64c0ed9badbf0683c8dd72e02a1bcefd12f7b858b5f63b2",
    "4c003afb593447397eb1ff4616ca1eff99144b6b8c6a5a9be2780ae3e89837c5",
    "f2499c1e7f0c734d15d547ff75fbd1447a41745b4794218043ecab97054c47d6"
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
    print('PASS v3.23 Description, all five release paragraphs')
    if args.copy is not None:
        verify(args.copy.read_text(encoding='utf-8-sig'))
        print('PASS supplied text, all five paragraphs match')


if __name__ == '__main__':
    main()
