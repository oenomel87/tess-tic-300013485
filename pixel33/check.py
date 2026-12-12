import csv, pathlib, numpy as np
from fetch import out as base, here
def read(n):return list(csv.DictReader(open(base/n)))
def verify():
 events=read('events.csv');summary=read('summary.csv');sectors=read('sectors.csv')
 assert len(sectors)==33 and len(set((r['kind'],r['sector'],r['cycle']) for r in events))==len(events)
 print('max mismatch with SAP',max(abs(float(e['sap'])-float(e['mask'])) for e in events))
 for k in ('sap','fit55','neighbor489','neighbor484','raw3'):
  a=float(next(r for r in summary if r['key']=='sec_'+k)['change'])
  b=float(read('control_phases.csv')[-1][k])
  np.testing.assert_allclose(a,b,atol=1e-8)
 print('profile vs event contrast OK')
 for r in sectors[-8:]:
  print(r['sector'],*[round(float(r[k]),3) for k in ['sec_sap','sec_box3','sec_fit55','sec_neighbor489','sec_neighbor484','ratio_fit55','sec_template']])
 assert len(events)==258 and sum(e['kind']=='sec' for e in events)==129
 assert max(abs(float(e['sap'])-float(e['mask'])) for e in events)<0.00002
 for ref in sorted((here/'results').glob('*.csv')):
  if ref.read_bytes() != (base/ref.name).read_bytes():
   raise ValueError('Inspect numerical differences in '+ref.name)
 print('All five CSVs match the reference files exactly.')
if __name__=='__main__':verify()
