"""Compare page contents of two PDF builds with PyMuPDF."""
import hashlib, json, sys
import fitz

def digest(data):
    return hashlib.sha256(data).hexdigest()

def pages(path):
    with fitz.open(path) as pdf:
        return [dict(page=p.number+1, text=digest(p.get_text().encode()),
                     rgb100=digest(p.get_pixmap(dpi=100, alpha=False).samples)) for p in pdf]

first, second = map(pages, sys.argv[1:])
if len(first) != 9 or first != second:
    raise SystemExit('PDF comparison failed')
print(json.dumps(dict(pymupdf=fitz.VersionBind, mupdf=fitz.VersionFitz, equal=True, sha256=[digest(open(path,'rb').read()) for path in sys.argv[1:]], pages=first), indent=2))
