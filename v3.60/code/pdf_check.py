"""Compare distributed and typeset PDFs using the same rendering engine."""
import hashlib, json, sys, resource
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS, (min(v for v in (soft, hard, 27_500_000_000) if v>=0),hard))
from pathlib import Path
import fitz

def digest(data):
    return hashlib.sha256(data).hexdigest()

def pages(path):
    with fitz.open(path) as pdf:
        return [dict(page=p.number+1, text=digest(p.get_text().encode()),
                     rgb100=digest(p.get_pixmap(dpi=100, alpha=False).samples)) for p in pdf]

first, second = map(pages, sys.argv[1:])
if len(first)!=6 or first!=second:
    raise SystemExit("PDF comparison failed")
print(json.dumps(dict(pymupdf=fitz.VersionBind, mupdf=fitz.VersionFitz, equal=True,
                      sha256=[digest(Path(f).read_bytes()) for f in sys.argv[1:]],
                      pages=first),indent=2))
