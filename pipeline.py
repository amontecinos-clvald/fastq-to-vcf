#!/usr/bin/env python3
"""Reference-based diploid paired-end WGS workflow (research use)."""
import argparse, csv, gzip, hashlib, html, itertools, json, math, os, re, shlex, shutil, subprocess, sys, time
from pathlib import Path
VERSION = '0.1.1'
TOOLS = ('fastp', 'bwa', 'samtools', 'bcftools')

def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''): h.update(b)
    return h.hexdigest()

def safe_path(p):
    if any(c in str(p) for c in ('\n','\r','\t')): raise ValueError(f'Control character in path: {p!r}')
    return p

def read_samples(path):
    rows, ids, files = [], set(), set()
    with path.open(newline='', encoding='utf-8-sig') as f:
        rd = csv.DictReader(f, delimiter='\t')
        if rd.fieldnames != ['sample_id','read1','read2']: raise ValueError('Expected exact TSV header: sample_id, read1, read2')
        for row in rd:
            if None in row or any(not row.get(k) for k in rd.fieldnames): raise ValueError('Malformed sample row')
            sid = row['sample_id']
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,79}', sid) or sid in ids: raise ValueError(f'Invalid or duplicate sample ID: {sid}')
            ids.add(sid)
            paths=[]
            for key in ('read1','read2'):
                p = safe_path((path.parent / row[key]).resolve(strict=True))
                if not p.is_file() or not re.search(r'\.(fastq|fq)(\.gz)?$', p.name, re.I): raise ValueError(f'Not a FASTQ file: {p}')
                st=p.stat(); inode=(st.st_dev, st.st_ino)
                if inode in files: raise ValueError(f'Reused FASTQ file: {p}')
                files.add(inode); paths.append(p)
            rows.append((sid,*paths))
    if not rows: raise ValueError('No samples')
    return rows

def open_text(p):
    return (gzip.open if p.name.lower().endswith('.gz') else open)(p,'rt',encoding='ascii',newline='')

def reads(p, mate):
    with open_text(p) as f:
        while True:
            h=f.readline()
            if not h: return
            s, plus, q=(f.readline().rstrip('\r\n') for _ in range(3))
            h=h.rstrip('\r\n'); fields=h[1:].split()
            if not h.startswith('@') or not fields or not plus.startswith('+') or not re.fullmatch(r'[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+',s) or len(s)!=len(q) or any(not 33<=ord(c)<=126 for c in q): raise ValueError(f'Malformed FASTQ record in {p}: {h[:100]}')
            name=fields[0]
            if name.endswith(('/1','/2')):
                if name[-1]!=str(mate): raise ValueError(f'Wrong mate suffix in {p}: {name}')
                name=name[:-2]
            if len(fields)>1 and re.match(r'^[12]:',fields[1]) and fields[1][0]!=str(mate): raise ValueError(f'Wrong CASAVA mate in {p}')
            if plus[1:].strip() and plus[1:].split()[0]!=fields[0]: raise ValueError(f'FASTQ plus identifier mismatch in {p}')
            yield name

def validate_pair(a,b):
    n=0
    for n,(x,y) in enumerate(itertools.zip_longest(reads(a,1),reads(b,2)),1):
        if x is None or y is None or x!=y: raise ValueError(f'FASTQ pair mismatch at record {n}: {a}, {b}')
    if not n: raise ValueError(f'Empty paired FASTQ: {a}, {b}')
    return n

def validate_reference(p):
    if not p.is_file() or p.name.lower().endswith('.gz'): raise ValueError('Reference must be an uncompressed FASTA file')
    names=set(); length=0; total=0
    with open_text(p) as f:
        for line in f:
            line=line.rstrip('\r\n')
            if line.startswith('>'):
                if names and not length: raise ValueError('Empty reference contig')
                parts=line[1:].split(); name=parts[0] if parts else ''
                if not name or name in names or not re.fullmatch(r'[A-Za-z0-9_.-]+',name): raise ValueError('Invalid or duplicate reference contig ID')
                names.add(name); length=0
            elif not names or not re.fullmatch(r'[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+',line): raise ValueError('Invalid FASTA sequence line')
            else: length+=len(line); total+=len(line)
    if not names or not length: raise ValueError('Empty FASTA or contig')
    return {'contigs':len(names),'bases':total}

def write_json(p,obj): p.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')

def parse_args(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version=VERSION)
    p.add_argument('--reference',type=Path,required=True); p.add_argument('--samples',type=Path,required=True); p.add_argument('--out',type=Path,required=True)
    p.add_argument('--ploidy',type=int,choices=[2],required=True,help='Explicit confirmation: all analyzed loci and samples are diploid')
    p.add_argument('--threads',type=int,default=4); p.add_argument('--sort-memory-mb',type=int,default=256,help='Approximate memory per sort thread, not a global RAM limit')
    p.add_argument('--min-mapq',type=int,default=20); p.add_argument('--min-baseq',type=int,default=20); p.add_argument('--max-depth',type=int,default=1000)
    p.add_argument('--min-qual',type=float,default=30); p.add_argument('--min-read-length',type=int,default=50)
    p.add_argument('--plan',action='store_true',help='Validate paths and print planned commands; no execution or output directory')
    a=p.parse_args(argv)
    if not (2<=a.threads<=64 and a.sort_memory_mb>=64 and 0<=a.min_mapq<=255 and 0<=a.min_baseq<=93 and a.max_depth>0 and math.isfinite(a.min_qual) and a.min_qual>=0 and a.min_read_length>0): p.error('Invalid resource or quality threshold')
    return a

def commands(a, rows, out):
    ref=out/'reference'/'reference.fa'; bamlist=out/'provenance'/'bam_paths.txt'; ploidy=out/'provenance'/'ploidy.txt'; var=out/'variants'; t=str(a.threads-1); m=f'{a.sort_memory_mb}M'
    steps=[]
    def add(name,*cmds,stdout=None): steps.append((name,[[str(x) for x in c] for c in cmds],str(stdout) if stdout else None))
    add('reference_bwa',['bwa','index',ref]); add('reference_fai',['samtools','faidx',ref])
    for sid,r1,r2 in rows:
        d=out/'samples'/sid; tmp=d/'work'; c1=tmp/'clean_R1.fastq.gz'; c2=tmp/'clean_R2.fastq.gz'; bam=d/'aligned.bam'
        add(sid+'_fastp',['fastp','-i',r1,'-I',r2,'-o',c1,'-O',c2,'--thread',str(min(a.threads,16)),'--detect_adapter_for_pe','--disable_trim_poly_g','--dont_eval_duplication','--length_required',a.min_read_length,'--html',d/'fastp.html','--json',d/'fastp.json'])
        rg=f'@RG\\tID:{sid}\\tSM:{sid}\\tPL:ILLUMINA\\tLB:{sid}'
        add(sid+'_map',['bwa','mem','-t',t,'-R',rg,ref,c1,c2],['samtools','sort','-n','-m',m,'-T',tmp/'namesort','-o',tmp/'name.bam','-'])
        add(sid+'_fixmate',['samtools','fixmate','-m','-@',t,tmp/'name.bam',tmp/'mate.bam'])
        add(sid+'_sort',['samtools','sort','-@',t,'-m',m,'-T',tmp/'coordsort','-o',tmp/'coord.bam',tmp/'mate.bam'])
        add(sid+'_markdup',['samtools','markdup','-@',t,'-s','-f',d/'duplicate_metrics.txt',tmp/'coord.bam',bam])
        add(sid+'_quickcheck',['samtools','quickcheck','-v',bam]); add(sid+'_index',['samtools','index','-@',t,'-c',bam])
        add(sid+'_flagstat',['samtools','flagstat','-@',t,bam],stdout=d/'flagstat.txt')
        add(sid+'_coverage',['samtools','coverage','-q',a.min_mapq,'-Q',a.min_baseq,'--ff','3844',bam],stdout=d/'coverage.tsv')
        add(sid+'_mapped',['samtools','view','-c','-F','3844','-q',a.min_mapq,bam],stdout=d/'usable_alignments.txt')
    raw=var/'raw.bcf'; norm=var/'normalized.vcf.gz'; tagged=var/'tagged.vcf.gz'; passed=var/'pass.vcf.gz'
    add('joint_call',['bcftools','mpileup','-Ou','-f',ref,'-q',a.min_mapq,'-Q',a.min_baseq,'-d',a.max_depth,'--skip-any-set','3844','-a','FORMAT/DP,FORMAT/AD','-b',bamlist],['bcftools','call','-m','-v','--ploidy-file',ploidy,'-f','GQ','-Ob','-o',raw])
    add('normalize',['bcftools','norm','-f',ref,'-c','e','-Ou',raw],['bcftools','sort','-T',var/'sort_tmp','-Oz','-o',norm])
    add('filter',['bcftools','filter','-s','LowQual','-e',f'QUAL<{a.min_qual:g} || QUAL="."','-Oz','-o',tagged,norm])
    add('extract_pass',['bcftools','view','-f','PASS','-Oz','-o',passed,tagged])
    for label,p in [('normalized',norm),('tagged',tagged),('pass',passed)]:
        add(label+'_index',['bcftools','index','-c',p]); add(label+'_stats',['bcftools','stats',p],stdout=var/f'{label}.stats.txt'); add(label+'_count',['bcftools','index','-n',p],stdout=var/f'{label}.count.txt')
    add('sample_names',['bcftools','query','-l',passed],stdout=var/'sample_names.txt')
    return steps

class Runner:
    def __init__(self,out): self.out=out
    def run(self,name,cmds,target):
        logfile=self.out/'logs'/f'{name}.log'; start=time.monotonic(); codes=[]; procs=[]
        with (self.out/'provenance'/'commands.jsonl').open('a') as f: f.write(json.dumps({'step':name,'argv':cmds,'stdout':target})+'\n')
        with logfile.open('wb') as log:
            output=open(target,'wb') if target else log
            try:
                prev=None
                for i,cmd in enumerate(cmds):
                    proc=subprocess.Popen(cmd,stdin=prev,stdout=output if i==len(cmds)-1 else subprocess.PIPE,stderr=log,cwd=self.out)
                    procs.append(proc)
                    if prev: prev.close()
                    prev=proc.stdout
                codes=[p.wait() for p in reversed(procs)][::-1]
                if any(codes): raise RuntimeError(f'{name} failed: exit codes {codes}; see {logfile}')
            finally:
                for p in procs:
                    if p.poll() is None: p.terminate()
                for p in procs:
                    if p.poll() is None:
                        try: p.wait(timeout=5)
                        except subprocess.TimeoutExpired: p.kill(); p.wait()
                if target: output.close()
                with (self.out/'provenance'/'steps.jsonl').open('a') as f: f.write(json.dumps({'step':name,'returncodes':codes,'seconds':round(time.monotonic()-start,3)})+'\n')

def tool_versions():
    versions={}
    for t in TOOLS:
        if not shutil.which(t): raise RuntimeError(f'Required executable not found: {t}')
        r=subprocess.run([t] if t=='bwa' else [t,'--version'],capture_output=True,encoding='utf-8',errors='backslashreplace',timeout=20)
        if t!='bwa' and r.returncode: raise RuntimeError(f'Cannot query {t} version')
        versions[t]=(r.stdout+'\n'+r.stderr).strip()[:8000]
    return versions

def report(out, summary):
    esc=lambda s:html.escape(str(s))
    rows=''.join('<tr><td>'+esc(s['sample_id'])+'</td><td>'+esc(s.get('raw_pairs','—'))+'</td><td>'+esc(s.get('clean_pairs','—'))+'</td><td>'+esc(s.get('usable_alignments','—'))+'</td></tr>' for s in summary.get('samples',[]))
    counts=summary.get('variants',{})
    (out/'report.html').write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8"><title>FASTQ to VCF | Run report</title><style>body{{font:16px system-ui;max-width:920px;margin:40px auto;padding:20px;color:#19303d}}h1{{font-size:32px}}table{{border-collapse:collapse;width:100%}}td,th{{text-align:left;padding:12px;border-bottom:1px solid #ddd}}.summary{{background:#eef3f5;padding:20px}}small{{color:#52616a}}</style><h1>FASTQ to VCF</h1><p>Reference-based diploid WGS · v{VERSION}</p><div class="summary"><strong>Execution status: {esc(summary['status'])}</strong><p>Normalized records: {esc(counts.get('normalized','—'))} · PASS records: {esc(counts.get('pass','—'))}</p><p>{esc(summary.get('error',''))}</p></div><h2>Sample metrics</h2><table><tr><th>Sample</th><th>Raw pairs</th><th>Clean pairs</th><th>Usable alignments</th></tr>{rows}</table><h2>Interpretation</h2><p>PASS describes execution, not biological validity. The variant filter is site-level QUAL only. No genotype depth, missingness, population or callable-site filtering is performed.</p><p>{esc('; '.join(summary.get('warnings',[])))}</p><small>See summary.json, provenance, per-sample QC and variant statistics for details.</small></html>''',encoding='utf-8')

def main(argv=None):
    a=parse_args(argv); out=None; summary={'version':VERSION,'status':'FAIL','samples':[],'warnings':[]}
    try:
        reference=safe_path(a.reference.resolve(strict=True)); sheet=safe_path(a.samples.resolve(strict=True)); rows=read_samples(sheet); target=safe_path(a.out.resolve())
        if target.exists(): raise ValueError(f'Output must not exist: {target}')
        for p in [reference,sheet]+[p for _,x,y in rows for p in (x,y)]:
            if target==p or target in p.parents: raise ValueError('Output overlaps input')
        steps=commands(a,rows,target)
        if a.plan:
            print(json.dumps({'mode':'PLAN_ONLY','samples':[s for s,*_ in rows],'steps':[{'step':n,'argv':c,'stdout':o} for n,c,o in steps]},indent=2)); return 0
        target.mkdir(parents=True,exist_ok=False); out=target
        for d in ('reference','variants','provenance','logs','samples'): (out/d).mkdir()
        summary['parameters']={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()}
        summary['tools']=tool_versions(); summary['reference']=validate_reference(reference)
        provenance=out/'provenance'; manifest=[]
        for p in [reference,sheet]+[p for _,x,y in rows for p in (x,y)]: manifest.append({'path':str(p),'bytes':p.stat().st_size,'sha256':sha256(p)})
        write_json(provenance/'inputs.json',manifest)
        for sid,r1,r2 in rows:
            summary['samples'].append({'sample_id':sid,'raw_pairs':validate_pair(r1,r2)})
            (out/'samples'/sid/'work').mkdir(parents=True)
        shutil.copyfile(reference,out/'reference'/'reference.fa')
        (provenance/'bam_paths.txt').write_text(''.join(str(out/'samples'/sid/'aligned.bam')+'\n' for sid,*_ in rows))
        (provenance/'ploidy.txt').write_text('* * * F 2\n* * * M 2\n')
        runner=Runner(out); by_sample={s['sample_id']:s for s in summary['samples']}
        for name,cmds,stdout in steps:
            runner.run(name,cmds,stdout)
            if name.endswith('_fastp'):
                sid=name[:-6]; d=out/'samples'/sid/'work'; by_sample[sid]['clean_pairs']=validate_pair(d/'clean_R1.fastq.gz',d/'clean_R2.fastq.gz')
            if name.endswith('_mapped'):
                sid=name[:-7]; d=out/'samples'/sid; n=int((d/'usable_alignments.txt').read_text().strip()); by_sample[sid]['usable_alignments']=n
                if n<=0: raise RuntimeError(f'No usable alignments for {sid}')
                shutil.rmtree(d/'work')
        var=out/'variants'; observed=(var/'sample_names.txt').read_text().splitlines()
        if len(observed)!=len(rows) or set(observed)!=set(by_sample): raise RuntimeError('VCF sample names differ from manifest')
        summary['variants']={k:int((var/f'{k}.count.txt').read_text().strip()) for k in ('normalized','tagged','pass')}
        if summary['variants']['pass']==0: summary['warnings'].append('No PASS variant records; investigate if unexpected.')
        summary['status']='COMPLETE_WITH_WARNINGS' if summary['warnings'] else 'COMPLETE'; return 0
    except (OSError,ValueError,RuntimeError,subprocess.SubprocessError,EOFError,UnicodeError) as e:
        summary['error']=str(e); print(f'ERROR: {e}',file=sys.stderr); return 2
    finally:
        if out:
            write_json(out/'summary.json',summary); report(out,summary); print(f"{summary['status']}: {out}",file=sys.stderr)

if __name__=='__main__': sys.exit(main())
