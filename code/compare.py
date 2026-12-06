"""Compare verification records with portable numeric tolerances; exact integer/string fields remain exact."""
import json, math, sys
x,y=[json.load(open(p)) for p in sys.argv[1:3]]
def compare(a,b,path='root'):
    if isinstance(a,dict):
        if not isinstance(b,dict) or a.keys()!=b.keys():raise ValueError(path+' keys')
        for k in a:compare(a[k],b[k],path+'/'+k)
    elif isinstance(a,list):
        if not isinstance(b,list) or len(a)!=len(b):raise ValueError(path+' length')
        for i,(v,w) in enumerate(zip(a,b)):compare(v,w,path+'/'+str(i))
    elif isinstance(a,float):
        if not isinstance(b,(int,float)) or not math.isclose(a,b,rel_tol=1e-6,abs_tol=2e-5):raise ValueError((path,a,b))
    elif a!=b:raise ValueError((path,a,b))
compare(x,y)
print('PASS: structural and numerical receipt comparison')
