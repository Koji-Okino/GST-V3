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
    "4db3360bc52c0d6c62b1f1e7197d98be089ce13737d1d01c525ec0a67f233f23",
    "a2fc2482b244d8eb776de73561f8a1bbeffc3d59da139b2efc9c432e22fa353f",
    "dc5a934846182ba3405d45ba9eb3aef2ba70eaf1f4f52be6551c735d942dfb64",
    "dfc954a45625b2b9a1af6d17debcc62b9f37db7338360a96b73ea6f840caabc2",
    "59134efe1d165b5a32b19db307e2d94e8021e4018003ca25895f88ec2c184dd2"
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
    print('PASS v3.22 Description, all five release paragraphs')
    if args.copy is not None:
        verify(args.copy.read_text(encoding='utf-8-sig'))
        print('PASS supplied text, all five paragraphs match')


if __name__ == '__main__':
    main()
