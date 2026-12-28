#!/usr/bin/env python3
"""Final portfolio integration on independent synthetic inputs only."""
import argparse,csv,hashlib,itertools,json,os,random,re,shutil,subprocess,sys,tempfile,time,zipfile
from pathlib import Path
from xml.sax.saxutils import escape
AA='ACDEFGHIKLMNPQRSTVWY'; DNA='ACGT'; TAXA=['TAXON_A','TAXON_B','TAXON_C','TAXON_D']
NAMES=['comparative-phylogenomics','genome-architecture-and-synteny','reproducible-genomics-workflows']
def table(p,headers,rows):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(headers);w.writerows(rows)
def fasta(p,records):
 p.parent.mkdir(parents=True,exist_ok=True);p.write_text(''.join('>'+k+'\n'+ '\n'.join(v[i:i+80] for i in range(0,len(v),80))+'\n' for k,v in records.items()))
def readfa(p):
 d={};k=None
 for l in p.read_text().splitlines():
  if l.startswith('>'):k=l[1:].split()[0];assert k not in d;d[k]=''
  elif l.strip():assert k is not None;d[k]+=l.strip()
 return d
def mutate(s,rate,r,alphabet=AA):return ''.join(r.choice(alphabet.replace(c,'')) if r.random()<rate else c for c in s)
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def randomseq(r,n,a):return ''.join(r.choices(a,k=n))
def generate_phylo(p):
 r=random.Random(682071);d={t:{} for t in TAXA}
 for i in range(1,25):
  a=randomseq(r,220,AA); left=mutate(a,.15,r); right=mutate(a,.15,r)
  for t,s in zip(TAXA,[left,left,right,right]):d[t][f'{t}_G{i:03d}']=mutate(s,.04,r)
 for t in TAXA:fasta(p/'proteomes'/f'{t}.faa',d[t])
 return d
def generate_arch(p):
 r=random.Random(682072);ref=randomseq(r,120000,DNA); ins=randomseq(r,320,DNA); q=ref[:25000]+ins+ref[25000:60000]+ref[60400:85000]+rc(ref[85000:105000])+ref[105000:]
 fasta(p/'reference.fa',{'chr01':ref});fasta(p/'query.fa',{'chr01_query':q});table(p/'truth.tsv',['type','ref_start_0','ref_end_0','length'],[('INS',25000,25000,320),('DEL',60000,60400,400),('INV',85000,105000,20000)])
 # Contact graph is a deliberately simplified end-to-end contact-count model, not real Hi-C/Pore-C reads.
 order=['ctg_03','ctg_01','ctg_04','ctg_02']; counts={tuple(sorted((a,b))):r.randint(1,5) for a,b in itertools.combinations(order,2)}
 for a,b in zip(order,order[1:]):counts[tuple(sorted((a,b)))]=r.randint(80,120)
 table(p/'contact_counts.tsv',['contig_A','contig_B','count'],[(a,b,n) for (a,b),n in sorted(counts.items())]);return order,counts
def infer_order(counts):
 nodes=sorted(set(itertools.chain.from_iterable(counts)));return max(itertools.permutations(nodes),key=lambda a:sum(counts[tuple(sorted((x,y)))] for x,y in zip(a,a[1:])))
def calls_from_paf(lines):
 out=[]
 for l in lines:
  x=l.rstrip().split('\t');
  if len(x)<12 or int(x[11])<20 or 'tp:A:S' in x[12:]:continue
  t=x[5];pos=int(x[7]);end=int(x[8]);strand=x[4];cg=next((z[5:] for z in x[12:] if z.startswith('cg:Z:')),'')
  if strand=='-' and end-pos>=1000:out.append(('INV_CANDIDATE',t,pos,end,end-pos))
  for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cg):
   n=int(n)
   if n>=50 and op in 'ID':out.append(('INS' if op=='I' else 'DEL',t,pos,pos+(n if op=='D' else 0),n))
   if op in 'MDN=X':pos+=n
 return sorted(set(out))
def match_truth(rows):
 truth=[('INS',25000,320),('DEL',60000,400),('INV_CANDIDATE',85000,20000)];return [(typ,pos,n,any(t==typ and abs(a-pos)<=100 and abs(k-n)<=max(100,n*.1) for t,c,a,b,k in rows)) for typ,pos,n in truth]
def svg(p,title,labels,vals,maxv=None):
 maxv=maxv or max(vals+[1]);h=60+35*len(vals);parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="700" height="{h}" viewBox="0 0 700 {h}"><rect width="100%" height="100%" fill="white"/><text x="18" y="25" font-family="sans-serif" font-size="17">{escape(title)}</text>']
 for i,(lab,v) in enumerate(zip(labels,vals)):
  y=45+35*i;parts.append(f'<text x="18" y="{y+15}" font-family="sans-serif" font-size="13">{escape(str(lab))}</text><rect x="230" y="{y}" width="{380*v/maxv:.2f}" height="20" fill="#477e8d"/><text x="620" y="{y+15}" font-family="sans-serif" font-size="13">{v}</text>')
 p.parent.mkdir(parents=True,exist_ok=True);p.write_text(''.join(parts)+'</svg>')
def dotplot(p,lines):
 q=119920;t=120000;parts=['<svg xmlns="http://www.w3.org/2000/svg" width="560" height="520" viewBox="0 0 560 520"><rect width="100%" height="100%" fill="white"/><text x="20" y="25" font-family="sans-serif" font-size="18">Synthetic assembly synteny (PAF)</text><path d="M60 50 V450 H500" stroke="black" fill="none"/>']
 for l in lines:
  x=l.split('\t');
  if len(x)<12 or int(x[11])<20 or 'tp:A:S' in x[12:]:continue
  a,b=int(x[7]),int(x[8]);u,v=int(x[2]),int(x[3]);u,v=(u,v) if x[4]=='+' else (v,u);parts.append(f'<path d="M{60+440*a/t:.2f} {450-400*u/q:.2f} L{60+440*b/t:.2f} {450-400*v/q:.2f}" stroke="'+('#397e92' if x[4]=='+' else '#b76d32')+'" stroke-width="2"/>')
 parts.append('<text x="240" y="485" font-family="sans-serif">Reference position</text><text x="15" y="250" transform="rotate(-90 15 250)" font-family="sans-serif">Query position</text></svg>');p.parent.mkdir(parents=True,exist_ok=True);p.write_text(''.join(parts))
def run(args,cwd,log,stdout=None,timeout=1800):
 try:
  with log.open('wb') as err:
   if stdout:
    with stdout.open('wb') as f:r=subprocess.run([str(x) for x in args],cwd=cwd,stdout=f,stderr=err,timeout=timeout)
   else:r=subprocess.run([str(x) for x in args],cwd=cwd,stdout=err,stderr=subprocess.STDOUT,timeout=timeout)
  return r.returncode==0
 except (OSError,subprocess.TimeoutExpired):return False
def prefix(e,env,exe):
 path=e/env/'bin'/exe
 if path.is_file() and shutil.which('conda'):return ['conda','run','--no-capture-output','-p',str(e/env),exe]
 found=shutil.which(exe);return [found] if found else []
def selftest():
 with tempfile.TemporaryDirectory() as tmp:
  p=Path(tmp); d=generate_phylo(p);assert all(len(x)==24 for x in d.values());assert all(readfa(p/'proteomes'/f'{t}.faa')==d[t] for t in TAXA)
  o,c=generate_arch(p);assert infer_order(c) in (tuple(o),tuple(o[::-1]));assert len(readfa(p/'query.fa')['chr01_query'])==119920
  row='q\t1200\t0\t1200\t+\tr\t1300\t0\t1300\t1000\t1300\t60\tcg:Z:300M100I300M200D500M';assert calls_from_paf([row])==[('DEL','r',600,800,200),('INS','r',300,300,100)]
 print('PASS: deterministic FASTA, contact order up to reversal, structural edit parser')
def main():
 a=argparse.ArgumentParser();a.add_argument('--env-root',type=Path);a.add_argument('--out',type=Path,default=Path('run'));a.add_argument('--threads',type=int,default=4);a.add_argument('--self-test',action='store_true');x=a.parse_args();selftest()
 if x.self_test:return
 if x.env_root is None or not 1<=x.threads<=8:a.error('provide --env-root; threads 1-8')
 e=x.env_root.resolve();w=x.out.resolve();w.mkdir(parents=True,exist_ok=False);logs=w/'logs_PRIVATE';logs.mkdir();repos=w/'repositorios';status=[]
 for n in NAMES:
  (repos/n/'evidence').mkdir(parents=True);(repos/n/'figures').mkdir()
 def note(project,stage,state,detail):status.append((project,stage,state,detail));print(project,stage,state,detail,flush=True)
 # P12. Assembly-to-assembly evidence and synthetic contact-order control.
 p=w/'P12';p.mkdir();repo=repos/NAMES[1];ev=repo/'evidence';fig=repo/'figures';order,counts=generate_arch(p);shutil.copyfile(p/'truth.tsv',ev/'truth.tsv');shutil.copyfile(p/'contact_counts.tsv',ev/'contact_counts.tsv');pred=infer_order(counts);ok=pred in (tuple(order),tuple(order[::-1]));table(ev/'contact_order.tsv',['truth','inferred','correct_up_to_reversal'],[(','.join(order),','.join(pred),ok)]);svg(fig/'contact_counts.svg','Synthetic contact-count graph',[a+' / '+b for a,b in sorted(counts)],[counts[k] for k in sorted(counts)]);note('P12','contact_graph','PASS' if ok else 'FAIL','Toy adjacency/order control only; not Hi-C/Pore-C sequencing or scaffolder validation')
 mm=prefix(e,'minimap','minimap2');paf=p/'alignment.paf'
 if mm and run(mm+['-x','asm5','-c','--cs','-t',x.threads,p/'reference.fa',p/'query.fa'],p,logs/'minimap2.log',paf) and paf.stat().st_size:
  lines=paf.read_text().splitlines();shutil.copyfile(paf,ev/'alignment.paf');dotplot(fig/'synteny.svg',lines);calls=calls_from_paf(lines);matches=match_truth(calls);table(ev/'sv_candidates.tsv',['type','reference','start0','end0','length'],calls);table(ev/'sv_recovery.tsv',['type','truth_start0','truth_length','recovered_with_tolerance'],matches);n=sum(r[-1] for r in matches);svg(fig/'sv_recovery.svg','Structural edit candidate recovery',['Planted edits','Recovered candidates'],[3,n],3);note('P12','minimap2','PASS',f'{len(lines)} alignment records');note('P12','structural_edits','PASS' if n==3 else 'PARTIAL',f'{n}/3 planted edits recovered; not a general SV caller')
 else:note('P12','minimap2','FAIL' if mm else 'SKIP','No alignment evidence');note('P12','structural_edits','SKIP','No PAF')
 table(w/'stage_status.tsv',['project','stage','status','scope'],status)
if __name__=='__main__':main()
