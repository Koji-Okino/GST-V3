from poles126 import BLOCKS as blocks
def reflection(word, doubles):
    """Reverse the half turn starting at old B, relabel and normalize A."""
    swap = {a:b for a,b in zip('12345','21435')}
    names = {''.join(sorted(swap[s] for s in b)):a for a,b in blocks.items()}
    new = {a:names[b] for a,b in blocks.items()}
    k = word.upper().index('B')
    letters = ''
    for j in range(k,k-len(word),-1):
        a = word[j]
        b = new[a.upper()]
        letters += b.lower() if a.islower() != (j<0) else b
    if letters[0] == 'a':
        letters = letters.swapcase()
    assert letters.startswith('A')
    return letters, ''.join(sorted(new[c] for c in doubles))
