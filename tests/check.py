"""Regression tests for the independent Astra audit; frozen evidence is read-only."""
from pathlib import Path
from decimal import Decimal
from copy import deepcopy
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'single/checker'))
import check_certificate as c
if not __debug__:
    raise SystemExit('Assertions must remain enabled')
data=json.loads((ROOT/'single/certificate/J0_certificate.json').read_text())
gamma,d=c.consts(data)
left=next(x for x in data['claims'] if x['kind']=='left_compact_series_proof')
critical=next(x for x in data['claims'] if x['kind']=='critical_window_concavity')
count=0

def reject(record, field, value, check):
    global count
    changed=deepcopy(record)
    if '.' in field:
        outer, inner=field.split('.'); changed[outer][inner]=value
    else: changed[field]=value
    result=check(changed)
    if result.ok: raise AssertionError((field,value,result.detail))
    count+=1
    print('REJECT',field,value,flush=True)

for field,value in [('mu','0'),('mu','-1e-12'),('mu','Infinity'),
                    ('j3_abs_bound','-1'),('theta_F4_bound','-1'),
                    ('theta_F4_domain_right','0.4'),('left.s','0.43055'),
                    ('right.s','0.43058'),('theta_N',3)]:
    reject(critical,field,value,lambda z:c.check_critical_window_concavity(z,d))
reject(left,'theta_F4_domain_right','0.4',
       lambda z:c.check_left_compact_series_proof(z,d,gamma))
# Replay the complete original claims, including matching endpoint root boxes.
# Changing s alone would also fail on the old checker because y no longer matches.
left_evidence=json.loads((ROOT/'tests/evidence/left_contract_result.json').read_text())
for name, reason in [('zero_F4','F4 bound not proved'),
                     ('endpoint_outside_B','left-series endpoint must equal B')]:
    result=c.check_claim(left_evidence[name]['claim'],d,gamma,
                         ROOT/'single/certificate')
    if result.ok or reason not in result.detail:
        raise AssertionError((name,result.ok,result.detail))
    count+=1
    print('REJECT original complete claim',name,flush=True)

# Preserve the audit's positive-J counterexample as a direct regression.
e=json.loads((ROOT/'tests/evidence/critical_negative_mu_result.json').read_text())
g=Decimal(e['gamma']); di=c.Interval(c._down(lambda:Decimal(1)/g-1),c._up(lambda:Decimal(1)/g-1))
assert not c.check_critical_window_concavity(e['claim'],di).ok
v=c.endpoint_j_bundle(e['claim']['left']['s'],e['claim']['left']['y'],320,Decimal(50),di)['J']
assert v.lo>0
audit_result={'rejected_mutations':count,'audit_counterexample_rejected':True,'J_left':v.to_json()}

# Small checks of the new parameter-cover orchestration.
sys.path.insert(0,str(ROOT/'two'))
from verify_lower import cover_parameters, distance
from fractions import Fraction as Q
for values in ([Q(1,5),Q(7,2)], [Q(1,10),Q(1,10),Q(7,2)]):
    try: cover_parameters(values)
    except ValueError: pass
    else: raise AssertionError('invalid parameter cover accepted')
a=dict(rank_knots=['0','1'],t0_curve=['1','1'],t1_curve=['1','1'],special_crossing='1')
b=dict(rank_knots=['0','1'],t0_curve=['1','1/2'],t1_curve=['1','1/4'],special_crossing='1/2')
assert distance(a,b)==Q(7,4)
import subprocess
p=subprocess.run([sys.executable,'-B','-O',str(ROOT/'verify.py'),'upper'],capture_output=True,text=True)
assert p.returncode!=0 and 'assertions' in p.stderr
print(json.dumps(dict(passed=True,scope='regression tests only, not full certification',**audit_result)))
