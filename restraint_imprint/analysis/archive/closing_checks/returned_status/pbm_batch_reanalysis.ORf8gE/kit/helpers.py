import hashlib, math

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for c in iter(lambda:f.read(1048576),b''):h.update(c)
 return h.hexdigest()

def classify(status,value,sigma):
 if status not in ('o','f'):return 'excluded_status_'+status
 if not math.isfinite(value) or value<0:return 'invalid_amplitude'
 if not math.isfinite(sigma) or sigma<=0:return 'invalid_sigma'
 return 'keep'

def mapping(statuses,numeric):
 groups={}
 for s,n in zip(statuses,numeric):
  if s in ('o','f'):
   if n in ('.','?'):raise ValueError('Numeric flag missing for o/f reflection')
   groups.setdefault(str(n),set()).add(s)
 if any(len(v)!=1 for v in groups.values()):raise ValueError('Numeric category mixes work/free')
 return {k:next(iter(v)) for k,v in groups.items()}
