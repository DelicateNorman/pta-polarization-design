"""Negative tests for the local angular certificate."""
from dual import bound,need
from pathlib import Path
import json
base=json.loads(Path('dual.json').read_text())
bad=[dict(base,**{k:v}) for k,v in [
    ('scale',True),('scale',999),('scale',-1),('target',[1,2]),
    ('target',[3,0]),('target',[1,True]),('grid',1),('grid',False),
    ('grid',1025),('amplitudes',[]),('amplitudes',[0,1000.]),
    ('amplitudes',[0,1000]+[0]*31),('amplitudes',[3000,1000]),
    ('amplitudes',[0,1000]+[0]*9+[1000]),('extra',12),
    ('grid',10),('amplitudes',[0,1000])]]
for row in bad:
    try:bound(row)
    except ValueError:continue
    raise ArithmeticError('insufficient certificate accepted')
print(len(bad),'invalid or insufficient dual records rejected')
