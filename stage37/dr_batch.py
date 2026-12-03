"""Run the same bounded worker pool across the BMHV external channels."""
import argparse
from multiprocessing import Pool
from pathlib import Path
import dr_exact as ex
channels={'cff':'cff','cff:cL':'cL','cff:Lc':'Lc','lff':'lff','dff':'dff',
    'dff:cL':'dcL','dff:Lc':'dLc','vff':'vff','vff:cL':'vcL','vff:Lc':'vLc'}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);p.add_argument('--workers',type=int,default=4);a=p.parse_args()
    jobs=[]
    for w,id_ in channels.items():
        d=a.work/('exact-'+id_);d.mkdir(exist_ok=True,parents=True);ls=list(ex.dr.jobs(w))
        for i in range(0,len(ls),16):
            if not (d/f'{i//16:04d}.jsonl.gz').exists():jobs.append((ls[i:i+16],i//16,d))
    print(len(jobs),'chunks',flush=True)
    with Pool(a.workers,maxtasksperchild=4) as pool:
        for _ in pool.imap_unordered(ex.chunk,jobs,chunksize=1):pass
