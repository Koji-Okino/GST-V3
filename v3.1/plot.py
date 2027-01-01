"""Generate exact integer step curves for the worked example."""
from pathlib import Path
from forecast import future_count


def points(same):
    out = []
    previous = None
    for t in range(31, 101):
        value = future_count(120, 44, same, t)
        if value != previous:
            if previous is not None:
                out.append((t, previous))
            out.append((t, value))
        previous = value
    out.append((100, previous))
    return ' -- '.join('(%d,%d)' % p for p in out)


if __name__ == '__main__':
    Path('curves.tex').write_text(''.join(
        '\\draw[%s,line width=1.4pt] %s;\n' % (style, points(same))
        for same, style in [(True, 'sea'), (False, 'rust,dashed')]), encoding='ascii')
