import time, sys
import op_common as C, op_tables as T
cen=T.census()
g=sys.argv[1]; n=int(sys.argv[2])
t0=time.time()
chunks=[]
for p in T.PAIRS45:
    t1=time.time()
    c=T.run_chunk(g,n,p,cen,orderings=1)
    chunks.append(c)
    print(p, len(c['rows']), round(time.time()-t1,1), flush=True)
print('total', round(time.time()-t0,1), 'rss', C.maxrss_mb())
import json; print(json.dumps(T.summarize(g,chunks),indent=0)[:3000])
