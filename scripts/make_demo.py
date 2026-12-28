#!/usr/bin/env python3
"""Generate deterministic, error-free toy reads with one known SNP."""
import argparse, csv, json, random
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('out',type=Path); a=p.parse_args(); out=a.out.resolve(); out.mkdir(parents=True,exist_ok=False)
    r=random.Random(42); ref=''.join(r.choices('ACGT',k=2400)); pos=1201; alt=next(b for b in 'ACGT' if b!=ref[pos-1]); mutant=ref[:pos-1]+alt+ref[pos:]; comp=str.maketrans('ACGT','TGCA')
    (out/'reference.fa').write_text('>toy_chr\n'+'\n'.join(ref[i:i+60] for i in range(0,len(ref),60))+'\n')
    with (out/'samples.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['sample_id','read1','read2'])
        for sid,genome in [('REF',ref),('ALT',mutant)]:
            r1=out/f'{sid}_R1.fastq'; r2=out/f'{sid}_R2.fastq'; w.writerow([sid,r1.name,r2.name])
            with r1.open('w') as a1,r2.open('w') as a2:
                for i,start in enumerate(range(0,len(genome)-250+1,5)):
                    s1=genome[start:start+100]; s2=genome[start+150:start+250].translate(comp)[::-1]; name=f'{sid}_{i:05d}'
                    a1.write(f'@{name}/1\n{s1}\n+\n'+ 'I'*100+'\n'); a2.write(f'@{name}/2\n{s2}\n+\n'+'I'*100+'\n')
    (out/'truth.json').write_text(json.dumps({'chrom':'toy_chr','pos':pos,'ref':ref[pos-1],'alt':alt,'genotypes':{'REF':'0/0','ALT':'1/1'}},indent=2)+'\n')
    print(out)
if __name__=='__main__': main()
