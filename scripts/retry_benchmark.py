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

def parse_groups(path, proteomes):
    groups=[]
    with path.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            ids=[]
            for t in TAXA:
                v=next((v for k,v in row.items() if k and (k[:-4] if k.endswith('.faa') else k)==t), '')
                genes=[g.strip() for g in (v or '').split(',') if g.strip()]
                if len(genes)!=1 or genes[0] not in proteomes[t]: break
                ids+=genes
            if len(ids)==4: groups.append(ids)
    return groups

def rbh_groups(lines,proteomes):
    owner={g:t for t,genes in proteomes.items() for g in genes}
    best={}
    for l in lines:
        q,s,p,n,ql,sl,b,e=l.split('\t')
        if q not in owner or s not in owner or owner[q]==owner[s]:continue
        if float(n)/min(int(ql),int(sl))<.8 or float(e)>1e-8:continue
        key=q,owner[s]; score=float(b)
        if key not in best or score>best[key][0]:best[key]=(score,{s})
        elif score==best[key][0]:best[key][1].add(s)
    def one(q,t):
        v=best.get((q,t),(0,set()))[1]
        return next(iter(v)) if len(v)==1 else None
    groups=[]
    for q in sorted(proteomes[TAXA[0]]):
        g=[q]+[one(q,t) for t in TAXA[1:]]
        if None not in g and all(one(g[i],TAXA[j])==g[j] for i in range(4) for j in range(4) if i!=j):
            groups.append(g)
    return groups

def correct_groups(groups):
    return sum(len({g.split('_G')[1] for g in row})==1 for row in groups)

def missing_intervals(lines,length):
    intervals=[]
    for l in lines:
        x=l.split('\t')
        if len(x)>=12 and int(x[11])>=20 and 'tp:A:S' not in x[12:]:
            intervals.append((int(x[2]),int(x[3])))
    gaps=[];end=0
    for a,b in sorted(intervals):
        if a-end>=1000:gaps.append((end,a))
        end=max(end,b)
    if length-end>=1000:gaps.append((end,length))
    return gaps

def recover_gap(lines, coords, qlen):
    recovered=[]
    for l in lines:
        x=l.split('\t')
        if len(x)<12 or x[0] not in coords or x[4]!='-' or int(x[11])<20:continue
        a,b=coords[x[0]]
        if (int(x[3])-int(x[2]))/(b-a)<.9 or int(x[9])/max(1,int(x[10]))<.95:continue
        x[0]='chr01_query'; x[1]=str(qlen)
        x[2]=str(a+int(x[2]));x[3]=str(a+int(x[3]))
        recovered.append('\t'.join(x))
    return recovered

def extra_test():
    selftest()
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp); d=generate_phylo(p)
        rows=[]
        for i in range(1,25):
            for a,b in itertools.permutations(TAXA,2):
                rows.append(f'{a}_G{i:03d}\t{b}_G{i:03d}\t90\t220\t220\t220\t300\t1e-50')
        assert len(rbh_groups(rows,d))==24
        p1=p/'groups.tsv'
        table(p1,['Orthogroup']+TAXA,[['OG1']+[f'{t}_G001' for t in TAXA]])
        assert correct_groups(parse_groups(p1,d))==1
        assert missing_intervals(['q\t10000\t0\t3000\t+\tr\t10000\t0\t3000\t3000\t3000\t60','q\t10000\t7000\t10000\t+\tr\t10000\t7000\t10000\t3000\t3000\t60'],10000)==[(3000,7000)]
        rr=recover_gap(['gap1\t4000\t0\t4000\t-\tr\t10000\t3000\t7000\t4000\t4000\t60'],{'gap1':(3000,7000)},10000)
        assert rr[0].split('\t')[2:5]==['3000','7000','-']
    print('PASS: orthogroup parser, reciprocal-best-hit graph, gap remapping')

def retry_phylo(e,w,repo,threads,logs):
    p=w/'P11';p.mkdir();d=generate_phylo(p);ev=repo/'evidence';fig=repo/'figures'
    status=[]
    def note(stage,state,scope):
        status.append(('P11',stage,state,scope));print(*status[-1],flush=True)
    # Retain actual first attempt separately; never fabricate inferred groups.
    for n in ['orthogroups.tsv','orthology_accuracy.tsv','stage_status.tsv']:
        if (ev/n).is_file():shutil.copyfile(ev/n,ev/('initial_'+n))
    o=prefix(e,'orthofinder','orthofinder');m=prefix(e,'mafft','mafft');iq=prefix(e,'iqtree','iqtree2') or prefix(e,'iqtree','iqtree')
    groups=[]; method='none'
    if o and run(o+['-f',p/'proteomes','-og','-S','blast','-t',threads,'-a',1,'-o',p/'orthofinder_blast'],p,logs/'orthofinder_blast.log',timeout=1200):
        candidates=sorted((p/'orthofinder_blast').rglob('Orthogroups.tsv'))+sorted((p/'orthofinder_blast').rglob('MCL_Orthogroups.tsv'))
        parsed=[(parse_groups(f,d),f) for f in candidates]
        if parsed:
            groups,f=max(parsed,key=lambda x:len(x[0]))
            shutil.copyfile(f,ev/'orthogroups.tsv')
            table(ev/'orthofinder_blast_accuracy.tsv',['expected','inferred_single_copy','correct_membership'],[(24,len(groups),correct_groups(groups))])
            method='OrthoFinder with BLAST'
    note('OrthoFinder_BLAST','PASS' if len(groups)==24 and correct_groups(groups)==24 else 'PARTIAL' if groups else 'FAIL' if o else 'SKIP',f'{correct_groups(groups)}/24 expected single-copy families; alternative search backend')
    if len(groups)<24:
        bl=prefix(e,'orthofinder','blastp') or prefix(e,'busco','blastp')
        if bl:
            allfa=p/'all_proteins.faa';fasta(allfa,{g:s for t in TAXA for g,s in d[t].items()})
            hits=p/'blast.tsv'
            if run(bl+['-query',allfa,'-subject',allfa,'-outfmt','6 qseqid sseqid pident length qlen slen bitscore evalue','-evalue','1e-8'],p,logs/'blastp_rbh.log',hits,300):
                alt=rbh_groups(hits.read_text().splitlines(),d)
                table(ev/'rbh_groups.tsv',['group']+TAXA,[(f'RBH{i:03d}',*g) for i,g in enumerate(alt,1)])
                note('BLASTP_RBH','PASS' if len(alt)==24 and correct_groups(alt)==24 else 'PARTIAL',f'{correct_groups(alt)}/24; reciprocal best-hit cliques, not OrthoFinder')
                if len(alt)>len(groups):groups=alt;method='BLASTP reciprocal best-hit cliques'
            else:note('BLASTP_RBH','FAIL','BLASTP execution failed')
        else:note('BLASTP_RBH','SKIP','BLASTP unavailable')
    else:note('BLASTP_RBH','SKIP','OrthoFinder returned 24 single-copy groups')
    table(ev/'orthology_accuracy.tsv',['method','expected_families','inferred_single_copy','correct_single_copy'],[(method,24,len(groups),correct_groups(groups))])
    table(ev/'groups_used.tsv',['group']+TAXA,[(i,*g) for i,g in enumerate(groups,1)])
    svg(fig/'orthology.svg','Synthetic single-copy family recovery',['Expected','Inferred','Correct membership'],[24,len(groups),correct_groups(groups)],max(24,len(groups)))
    concat={t:'' for t in TAXA};ng=0;trees=[]
    for j,g in enumerate(groups,1):
        if not m:break
        f=p/f'group_{j:03d}.faa';al=p/f'group_{j:03d}.aln';fasta(f,{a[:7]:d[a[:7]][a] for a in g})
        if run(m+['--auto','--thread',1,f],p,logs/f'mafft_{j}.log',al,300):
            aln=readfa(al)
            if set(aln)!=set(TAXA) or len(set(map(len,aln.values())))!=1:continue
            ng+=1
            for t in TAXA:concat[t]+=aln[t]
            if iq and run(iq+['-s',al,'-m','LG','-nt',1,'-seed',682073+j,'-pre',p/f'gene_{j:03d}'],p,logs/f'gene_{j}.log',timeout=180):
                tree=p/f'gene_{j:03d}.treefile'
                if tree.is_file():trees.append((j,tree.read_text().strip()))
    note('MAFFT','PASS' if ng==24 else 'PARTIAL' if ng else 'SKIP',f'{ng} groups aligned using {method}')
    table(ev/'gene_trees.tsv',['group','newick'],trees)
    def split_ok(tr):
        return bool(re.search(r'\(TAXON_A:[^,()]+,TAXON_B:[^,()]+\)|\(TAXON_B:[^,()]+,TAXON_A:[^,()]+\)|\(TAXON_C:[^,()]+,TAXON_D:[^,()]+\)|\(TAXON_D:[^,()]+,TAXON_C:[^,()]+\)',tr))
    if trees:
        agree=sum(split_ok(t) for _,t in trees)
        table(ev/'gene_tree_concordance.tsv',['trees','AB_CD_split_detected'],[(len(trees),agree)])
        svg(fig/'gene_tree_concordance.svg','Gene-tree agreement',['Inferred trees','Expected split'],[len(trees),agree],len(trees))
    note('gene_trees','PASS' if len(trees)==24 else 'PARTIAL' if trees else 'SKIP',f'{len(trees)} inferred gene trees')
    if ng and iq:
        f=p/'concat.faa';fasta(f,concat)
        ok=run(iq+['-s',f,'-m','LG','-B',1000,'-nt',threads,'-seed',682073,'-pre',p/'species'],p,logs/'iqtree.log',timeout=1200)
        tree=p/'species.treefile'
        if ok and tree.is_file():
            tr=tree.read_text().strip();shutil.copyfile(tree,ev/'species_tree.nwk')
            table(ev/'phylogeny.tsv',['aligned_groups','alignment_sites','expected_unrooted_split','observed_newick','expected_split_detected'],[(ng,len(concat[TAXA[0]]),'AB|CD',tr,split_ok(tr))])
            note('IQ-TREE','PASS' if split_ok(tr) and ng==24 else 'PARTIAL','Concatenated ML tree, 1000 ultrafast bootstraps; expected split '+str(split_ok(tr)))
        else:note('IQ-TREE','FAIL','No tree recovered')
    else:note('IQ-TREE','SKIP','No aligned groups or IQ-TREE unavailable')
    return status

def retry_arch(e,w,repo,threads,logs):
    p=w/'P12';p.mkdir();generate_arch(p);ev=repo/'evidence';fig=repo/'figures'
    mm=prefix(e,'minimap','minimap2')
    baseline=ev/'alignment.paf'
    if not baseline.is_file():
        if not mm or not run(mm+['-x','asm5','-c','--cs','-t',threads,p/'reference.fa',p/'query.fa'],p,logs/'minimap2_baseline.log',baseline,300) or not baseline.stat().st_size:
            return [('P12','minimap2','FAIL' if mm else 'SKIP','No baseline alignment'),('P12','structural_edits','SKIP','No alignment evidence'),('P12','Hi-C/Pore-C','PENDING','No external scaffolder tested')]
    original=baseline.read_text().splitlines()
    shutil.copyfile(baseline,ev/'initial_alignment.paf')
    order,counts=generate_arch(p)
    pred=infer_order(counts); contact_ok=pred in (tuple(order),tuple(order[::-1]))
    shutil.copyfile(p/'truth.tsv',ev/'truth.tsv');shutil.copyfile(p/'contact_counts.tsv',ev/'contact_counts.tsv')
    table(ev/'contact_order.tsv',['truth','inferred','correct_up_to_reversal'],[(','.join(order),','.join(pred),contact_ok)])
    svg(fig/'contact_counts.svg','Synthetic contact-count graph',[a+' / '+b for a,b in sorted(counts)],[counts[k] for k in sorted(counts)])
    query=readfa(p/'query.fa')['chr01_query'];gaps=missing_intervals(original,len(query))
    coords={f'gap{i:03d}':v for i,v in enumerate(gaps,1)}
    fasta(p/'gaps.fa',{k:query[a:b] for k,(a,b) in coords.items()})
    table(ev/'unaligned_intervals.tsv',['gap','start0','end0'],[(k,a,b) for k,(a,b) in coords.items()])
    mm=prefix(e,'minimap','minimap2');paf=p/'gap_alignments.paf';added=[]
    if coords and mm and run(mm+['-x','asm5','-c','--cs','-t',threads,p/'reference.fa',p/'gaps.fa'],p,logs/'minimap2_gaps.log',paf,300):
        added=recover_gap(paf.read_text().splitlines(),coords,len(query))
    lines=original+added
    (ev/'alignment.paf').write_text('\n'.join(lines)+'\n')
    table(ev/'gap_remapping.tsv',['unmapped_query_intervals','reverse_high_quality_alignments'],[(len(coords),len(added))])
    calls=calls_from_paf(lines);matches=match_truth(calls);n=sum(r[-1] for r in matches)
    table(ev/'sv_candidates.tsv',['type','reference','start0','end0','length'],calls)
    table(ev/'sv_recovery.tsv',['type','truth_start0','truth_length','recovered_with_tolerance'],matches)
    svg(fig/'sv_recovery.svg','Structural edit candidate recovery',['Planted edits','Recovered candidates'],[3,n],3)
    dotplot(fig/'synteny.svg',lines)
    status=[('P12','contact_graph','PASS' if contact_ok else 'FAIL','Toy contact-order test; not Hi-C/Pore-C'),
            ('P12','minimap2','PASS',f'{len(original)} original alignment records; {len(added)} supplementary reverse gap alignments'),
            ('P12','structural_edits','PASS' if n==3 else 'PARTIAL',f'{n}/3 planted edits recovered; not a general SV caller'),
            ('P12','Hi-C/Pore-C','PENDING','No contact-read library or external scaffolder tested')]
    for r in status:print(*r,flush=True)
    return status

def update_readme(repo,status,extra):
    rd=repo/'README.md'
    txt=rd.read_text().split('\n## Observed integration status')[0]
    txt=txt.replace('External integration results remain pending until the final benchmark is executed.','See the observed integration status below.')
    txt+='\n\n'+extra+'\n\n## Observed integration status\n\n| Stage | Status | Scope |\n|---|---|---|\n'
    txt+=''.join(f'| {r[1]} | {r[2]} | {r[3]} |\n' for r in status)
    txt+='\n'+''.join(f'![{f.stem}](figures/{f.name})\n\n' for f in sorted((repo/'figures').glob('*.svg')))
    rd.write_text(txt)

def main():
    a=argparse.ArgumentParser();a.add_argument('--zip',type=Path);a.add_argument('--project',choices=['P11','P12']);a.add_argument('--env-root',type=Path);a.add_argument('--out',type=Path);a.add_argument('--threads',type=int,default=4);a.add_argument('--self-test',action='store_true');x=a.parse_args()
    extra_test()
    if x.self_test:return
    if not x.env_root or not x.out or not 1<=x.threads<=4:a.error('provide --env-root, --out; threads 1-4')
    if x.project:
        w=x.out.resolve();w.mkdir(parents=True,exist_ok=False)
        logs=w/'logs_PRIVATE';logs.mkdir();repo=w/'benchmark_results';(repo/'evidence').mkdir(parents=True);(repo/'figures').mkdir()
        rows=(retry_phylo if x.project=='P11' else retry_arch)(x.env_root.resolve(),w,repo,x.threads,logs)
        table(repo/'evidence/stage_status.tsv',['project','stage','status','scope'],rows)
        return
    if not x.zip:a.error('provide --zip for the integrated retry or --project for a standalone run')
    source=x.zip.resolve();sha=Path(str(source)+'.sha256')
    if not sha.is_file() or hashlib.sha256(source.read_bytes()).hexdigest()!=sha.read_text().split()[0]:raise SystemExit('Input ZIP SHA256 missing or incorrect')
    out=x.out.resolve();out.mkdir(parents=True,exist_ok=True);w=Path(tempfile.mkdtemp(prefix='BASE_repaired_',dir=out));logs=w/'logs_PRIVATE';logs.mkdir()
    with zipfile.ZipFile(source) as z:
        if z.testzip():raise SystemExit('Corrupt ZIP')
        for n in z.namelist():
            p=Path(n)
            if p.is_absolute() or '..' in p.parts or not p.parts or p.parts[0]!='Alejandro_BASE_portfolio':raise SystemExit('Unexpected ZIP path')
        z.extractall(w)
    pub=w/'Alejandro_BASE_portfolio';repos=pub/'repositorios'
    r11=retry_phylo(x.env_root.resolve(),w,repos/NAMES[0],x.threads,logs)
    r12=retry_arch(x.env_root.resolve(),w,repos/NAMES[1],x.threads,logs)
    old=list(csv.reader((pub/'VALIDACION_FINAL.tsv').open(),delimiter='\t'))
    r13=[tuple(r) for r in old[1:] if r[0]=='P13']
    for repo,rows,extra in [(repos/NAMES[0],r11,'The original OrthoFinder run failed to recover the expected families. The retry uses a BLAST search backend; reciprocal best-hit cliques are a separate fallback, not OrthoFinder results. The family identifiers are used only for evaluation.'),
                            (repos/NAMES[1],r12,'The retry remaps query intervals left unaligned by the original whole-assembly alignment; reverse-strand candidates must meet coverage, identity and mapping-quality criteria. This is a controlled synthetic benchmark.')]:
        table(repo/'evidence/stage_status.tsv',['project','stage','status','scope'],rows)
        update_readme(repo,rows,extra)
        shutil.copyfile(Path(__file__).resolve(),repo/'scripts/retry_benchmark.py')
        rd=repo/'README.md';txt=rd.read_text().replace('python3 scripts/benchmark.py --self-test','python3 scripts/retry_benchmark.py --self-test').replace('python3 scripts/benchmark.py --env-root /path/to/conda/envs --out run --threads 4',f'python3 scripts/retry_benchmark.py --project {rows[0][0]} --env-root /path/to/conda/envs --out run --threads 4')
        rd.write_text(txt)
    table(pub/'VALIDACION_FINAL.tsv',['project','stage','status','scope'],r11+r12+r13)
    # Public retry source and standalone entrypoints are preserved.
    shutil.copyfile(Path(__file__).resolve(),pub/'validar_reintento.py')
    # Replace a private directory label in an installation exclusion list, without exposing its original name.
    f=repos/'evolutionary-genomics/scripts/BASE_P10_ampliacion.py'
    if f.is_file():
        lines=f.read_text().splitlines()
        for i,line in enumerate(lines):
            if 'depth=len(Path(current).relative_to(root).parts)' in line:
                indent=line[:len(line)-len(line.lstrip())]
                lines[i]=indent+"depth=len(Path(current).relative_to(root).parts);dirs[:]=[d for d in dirs if depth<6 and d not in {'.git','pkgs','share','lib','lib64','include','resultados','data','database','databases','__pycache__'}]"
        f.write_text('\n'.join(lines)+'\n')
    rd=pub/'LEEME_PRIMERO.md'
    rd.write_text(rd.read_text().replace('P01–P10 tienen evidencia previa; P11–P13 contienen código y se completan ejecutando validar_final.py. El ZIP de salida de ese comando es el que debe enviarse a Alejandro.','P01–P13 incluyen código y evidencia de las ejecuciones disponibles. Revisar VALIDACION_FINAL.tsv para distinguir pruebas satisfactorias y pendientes. El reintento P11–P12 está documentado en validar_reintento.py; P13 conserva sus resultados previos.'))
    seal(pub);target=out/(w.name+'_PUBLIC.zip');archive(pub,target)
    print('PUBLIC REVIEW ZIP:',target,flush=True);print('PRIVATE LOGS:',logs,flush=True)

def seal(root):
 for p in list((root/'repositorios').iterdir()):
  if not p.is_dir():continue
  existing=[f for f in p.glob('*.sha256') if f.name in ('MANIFEST.sha256','PORTFOLIO_RELEASE.sha256')]; names={f.name for f in existing} or {'MANIFEST.sha256'};[f.unlink() for f in existing]; files=sorted(f for f in p.rglob('*') if f.is_file() and f.name not in ('MANIFEST.sha256','PORTFOLIO_RELEASE.sha256')); content=''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.relative_to(p).as_posix()+'\n' for f in files);[(p/n).write_text(content) for n in names]
 f=root/'MANIFEST.sha256';files=sorted(p for p in root.rglob('*') if p.is_file() and p!=f);f.write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix()+'\n' for p in files))
def archive(root,filename):
 with zipfile.ZipFile(filename,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(root.rglob('*')):
   if p.is_file():z.write(p,str(Path(root.name)/p.relative_to(root)))
 Path(str(filename)+'.sha256').write_text(hashlib.sha256(filename.read_bytes()).hexdigest()+'  '+filename.name+'\n')

if __name__=='__main__':main()
