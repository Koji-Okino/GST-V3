"""Write the two step curves as exact integer TikZ coordinates."""
from forecast import count
from pathlib import Path
def points(new):
    pts=[];prev=None
    for t in range(30,104):
        y=count(120,20,t if new else 30,t)
        if prev!=y:
            if prev is not None:pts.append((t,prev))
            pts.append((t,y))
        prev=y
    pts.append((103,y))
    return ' -- '.join('(%d,%d)'%a for a in pts)
s=''.join('\\draw[%s,line width=1.4pt] %s;\n'%(style,points(new))
          for new,style in [(False,'sea'),(True,'rust,dashed')])
Path('curves.tex').write_text(s,encoding='ascii')
