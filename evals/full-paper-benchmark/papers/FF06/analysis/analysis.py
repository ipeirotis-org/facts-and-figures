"""Offline reconstruction of study-level diagnostic statistics from the authors' extracted counts.
Uses the Python standard library only. See SOURCE.txt for the origin and table group.
Run: python analysis.py  (writes derived.csv, overview.json and two editable SVG forest displays to results/).
Study-level confidence intervals in these optional displays are Wilson intervals; software in the paper may use another interval convention. The four cell counts, point estimates and sample counts do not depend on this choice. No pooled random-effects estimate is reconstructed.
"""
from pathlib import Path
import csv,json,math,html,sys
ROOT=Path(__file__).resolve().parent

def compute(rows):
 out=[]
 for raw in rows:
  a,b,c,d=[int(raw[k]) for k in ('tp','fp','fn','tn')];A,B,C,D=([v+.5 for v in (a,b,c,d)] if min(a,b,c,d)==0 else [a,b,c,d]);safe=lambda k,n:k/n if n else None
  out.append({'row':int(raw['row']),'study':raw['study'],'sensitivity':safe(a,a+c),'specificity':safe(d,b+d),'ppv':safe(a,a+b),'npv':safe(d,c+d),'odds_ratio':A*D/(B*C),'positive_lr':(A/(A+C))/(B/(B+D)),'negative_lr':(C/(A+C))/(D/(B+D)),'sample':a+b+c+d,'cases':a+c,'controls':b+d,'tp':a,'fp':b,'fn':c,'tn':d})
 return out,{'row_count':len(out),'total_sample':sum(x['sample'] for x in out),'total_cases':sum(x['cases'] for x in out),'total_controls':sum(x['controls'] for x in out),'min_sample':min(x['sample'] for x in out),'max_sample':max(x['sample'] for x in out)}

def forest(o,k):
 h=80+len(o)*25; span=360; left=300;svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="850" height="{h}" viewBox="0 0 850 {h}"><rect width="100%" height="100%" fill="white"/><g font-family="sans-serif" font-size="12" fill="#222"><text x="12" y="22">{k.title()} by study (Wilson 95% interval)</text>'];
 for i,r in enumerate(o):
  y=51+i*25;v=r[k];
  if v is None:continue
  den=(r['tp']+r['fn']) if k=='sensitivity' else (r['tn']+r['fp']);z=1.95996398454; mid=(v+z*z/(2*den))/(1+z*z/den); wd=z*(v*(1-v)/den+z*z/(4*den*den))**.5/(1+z*z/den);l=max(0,mid-wd);u=min(1,mid+wd);x=left+span*v;svg.append(f'<text x="10" y="{y+4}">{html.escape(r["study"][:39])}</text><line x1="{left+span*l:.2f}" x2="{left+span*u:.2f}" y1="{y}" y2="{y}" stroke="#64748b"/><circle cx="{x:.2f}" cy="{y}" r="3.5" fill="#215678"/><text x="680" y="{y+4}">{v:.3f} [{l:.3f}, {u:.3f}]</text>');
 return ''.join(svg)+'</g></svg>'
if __name__=='__main__':
 d=ROOT/'results';d.mkdir(exist_ok=True);o,v=compute(list(csv.DictReader((ROOT/'data.csv').open())));p=d/'derived.csv';
 with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(o[0]));w.writeheader();w.writerows(o)
 (d/'overview.json').write_text(json.dumps(v,indent=2));
 for k in ('sensitivity','specificity'):(d/(k+'.svg')).write_text(forest(o,k))
 print(f'Wrote study-level results and figures for {len(o)} rows to results/')
