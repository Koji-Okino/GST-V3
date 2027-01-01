"""Generate manuscript tables from checked finite evidence; default compares."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
from pathlib import Path
import json,sys
from collections import Counter
from family import family
ROOT=Path(__file__).resolve().parent

def mathname(s):
 if s=='T_8,0':return '$X$'
 a,b=s.split('_');return '$'+a+'_{'+b+'}$'

def generate():
 states,cells,names=family();core=json.loads((ROOT/'evidence/optimal_core.json').read_text())['core'];m=json.loads((ROOT/'evidence/mandatory.json').read_text());I=m['ids'];A=sorted(set(core)-set(I))
 def table(ids):
  out=['\\begin{center}\\small','\\begin{tabular}{cp{13.2cm}}\\toprule','$\\beta_C$ & Cells\\\\\\midrule']
  for k in range(1,7):
   group=[i for i in ids if (len(cells[i])-1).bit_length()==k]
   if group:out.append(str(k)+' & '+', '.join(mathname(names[i]) for i in group)+r'\\')
  return '\n'.join(out+[r'\bottomrule\end{tabular}\end{center}',''])
 labels=m['labels'];idx={x:i for i,x in enumerate(states)}
 t=[r'\begin{center}\small',r'\begin{tabular}{rl}\toprule',r'$b$ & Labels of $(\bot,a,b)$, $a=0,\ldots,b$\\\midrule']
 for b in range(9):t.append(str(b)+' & '+r'\quad '.join(str(labels[idx[None,a,b]]) for a in range(b+1))+r'\\')
 t += [r'\bottomrule\end{tabular}\end{center}','']
 f=json.loads((ROOT/'finite_results.json').read_text());u=json.loads((ROOT/'upper_results.json').read_text());g=json.loads((ROOT/'graph_results.json').read_text())
 vals={'CoreSize':38,'LowerNodes':f['lower_bound']['nodes'],'UpperLemmas':u['lemmas'],'UpperHints':u['hints'],'InputComparisons':sum(r['all_input_time_comparisons'] for r in g['rings']),'ProjectedOccurrences':sum(r['projected_cell_occurrences'] for r in g['rings']),'GraphRecoveries':sum(r['total_recoveries'] for r in g['rings']),'RequiredChecks':sum(r['required_optimum_checks'] for r in g['rings'])}
 metrics=''.join(chr(92)+'newcommand{'+chr(92)+k+'}{'+format(v,',')+'}\n' for k,v in vals.items())
 return {'mandatory_table.tex':table(I),'additional_table.tex':table(A),'compatible_table.tex':'\n'.join(t),'metrics.tex':metrics}

def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled')
 if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
 for n,s in generate().items():
  p=ROOT/n
  if sys.argv[1:]:p.write_text(s)
  else:assert p.read_text()==s,n
 print(('WROTE' if sys.argv[1:] else 'PASS'),'four manuscript tables/metrics')
if __name__=='__main__':main()
