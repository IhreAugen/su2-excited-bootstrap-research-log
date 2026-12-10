"""Independent floating cross-check of the two-variable restricted SDP, including solver diagnostics."""
from pathlib import Path
import json, resource, time
from fractions import Fraction as F
from scipy.optimize import linprog
from scipy import __version__
root=Path(__file__).resolve().parents[1]
rows=json.loads((root/'data'/'certificates.json').read_text())['finite']
logs=[]
for row in rows:
    tau,ell,zeta,delta=[float(F(row[k])) for k in ['tau','ell_A','zeta','delta']]
    A=[[1,0],[zeta-1,1]]
    b=[tau,ell-delta]
    start=time.perf_counter()
    sol=linprog([1,-2],A_ub=A,b_ub=b,bounds=[(0,None),(None,None)],method='highs')
    if not sol.success: raise RuntimeError(sol.message)
    v,y=map(float,sol.x)
    primal=max(0.0,v-tau,y-(1-zeta)*v-ell+delta,-v)
    expected=max(float(F(row['s_A'])),2*(ell-delta)) # a valid but nonoptimal fixed-v row is retained.
    if abs(-sol.fun-expected)>1e-8: raise ValueError("LP discrepancy")
    logs.append(dict(L=row['L'],r=row['r'],improved=row['improved'],variables=2,scalar_conic_inequalities=3,
                     solver="scipy.optimize.linprog/HiGHS "+__version__,status=sol.status,message=sol.message,
                     elapsed_seconds=time.perf_counter()-start,peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     tau_opt=v, y_opt=y, sA_opt=-sol.fun, sA_archived=float(F(row['s_A'])),
                     solver_slacks=list(map(float,sol.ineqlin.residual)), primal_residual=primal))
(root/'logs'/'restricted_lp.json').write_text(json.dumps(logs,indent=2)+'\n')
print("HiGHS: all",len(logs),"restricted LPs optimal; max primal residual",max(x['primal_residual'] for x in logs))
