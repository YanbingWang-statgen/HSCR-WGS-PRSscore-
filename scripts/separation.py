import sys
import numpy as np
from scipy.optimize import linprog
data=np.loadtxt(sys.argv[1],delimiter='\t',skiprows=1)
x=np.column_stack([np.ones(len(data)),data[:,1:]])
a=(2*data[:,0]-1)[:,None]*x
fit=linprog(-a.sum(axis=0),A_ub=-a,b_ub=np.zeros(len(a)),bounds=[(-1,1)]*x.shape[1],method='highs')
assert fit.success
if -fit.fun < 1e-7:
    print('none')
else:
    full=linprog(np.zeros(x.shape[1]),A_ub=-a,b_ub=-np.ones(len(a)),bounds=[(None,None)]*x.shape[1],method='highs')
    print('complete' if full.success else 'quasi')
