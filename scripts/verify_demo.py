#!/usr/bin/env python3
"""Assert recovery of the planted SNP and the expected diploid genotypes."""
import argparse, json, subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__); p.add_argument('data',type=Path); p.add_argument('run',type=Path); a=p.parse_args()
t=json.loads((a.data/'truth.json').read_text()); summary=json.loads((a.run/'summary.json').read_text()); assert summary['status']=='COMPLETE', summary
vcf=a.run/'variants/pass.vcf.gz'; assert Path(str(vcf)+'.csi').is_file(); names=subprocess.check_output(['bcftools','query','-l',str(vcf)],text=True).splitlines(); assert set(names)==set(t['genotypes']) and len(names)==2,names
text=subprocess.check_output(['bcftools','query','-f','%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n',str(vcf)],text=True)
records=[x.split('\t') for x in text.splitlines()]; match=[r for r in records if r[:4]==[t['chrom'],str(t['pos']),t['ref'],t['alt']]]
assert len(match)==1,records
assert dict(zip(names,match[0][4:]))==t['genotypes'],match
assert len(records)==1, f'Unexpected PASS calls: {records}'
print('DEMO PASS: planted SNP recovered, both diploid genotypes correct, no unexpected PASS variants')
