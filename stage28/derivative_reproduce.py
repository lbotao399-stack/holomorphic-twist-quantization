#!/usr/bin/env python3
"""Regenerate the exact derivative lane in isolation and compare every byte.

No checked-in output or private cache is input to the calculation.  Only
the Python sources are copied into a temporary stage28; the original
stage25/stage26 code is available through read-only-by-convention links.
All outputs are regenerated there before --check compares the complete
manifest.  Without --check the successful outputs replace the originals.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
CHANNELS=(
    ("f","f","L",1),("f","lb0","V",1),("f","lb1","V",1),
    ("lb0","lb0","L",1),("lb0","lb1","L",1),("lb1","lb1","L",1),
    ("f","f","LV",2),("f","lb0","LL",2),("f","lb0","VV",2),
    ("f","lb1","LL",2),("f","lb1","VV",2),
    ("lb0","lb0","LV",2),("lb0","lb1","LV",2),("lb1","lb1","LV",2))
SOURCES=("exact_fp_engine.py","derivative_q1.py","derivative_density.py",
         "derivative_taylor_replay.py","derivative_checks.py","derivative_words.py")
DEPENDENCIES=("stage25/bmhv.py","stage25/model.py","stage25/conventions.py",
              "stage26/fp.py","stage26/dr_g3_engine.py",
              "stage26/dr_g3_f_vertices.py","stage26/dr_g3_tensors.py")
OUTPUTS=tuple("derivative_raw_"+left+"_"+right+"_"+channel+"_g"+str(order)+".json"
              for left,right,channel,order in CHANNELS)+tuple(
    "derivative_words_"+name+".json" for name in ("f_f_LV_g2","f_lb0_LL_g2","f_lb1_LL_g2"))+(
    "derivative_density.json","derivative_taylor_replay.json","derivative_checks.json")
MANIFEST="derivative_reproduce.json"


def sha256(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def execute(arguments,stage):
    env=os.environ.copy()
    env.update(PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    command=[sys.executable,str(stage/arguments[0]),*arguments[1:]]
    process=subprocess.run(command,cwd=stage.parent,env=env,text=True,
                           stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if process.returncode:
        raise RuntimeError("Failed "+" ".join(arguments)+"\n"+process.stdout[-16000:])
    return process.stdout


def parallel(commands,stage,jobs):
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures=[pool.submit(execute,command,stage) for command in commands]
        for future in as_completed(futures):future.result()


def manifest(stage):
    checks={}
    for name in ("derivative_density.json","derivative_taylor_replay.json","derivative_checks.json"):
        data=json.loads((stage/name).read_text())
        assert data["all_pass"],name
        checks[name]={"check_count":data["check_count"],"all_pass":data["all_pass"]}
    channels=[]
    for left,right,channel,order in CHANNELS:
        name=f"derivative_raw_{left}_{right}_{channel}_g{order}.json"
        data=json.loads((stage/name).read_text())
        degrees=data["raw_barred_degrees_in_evanescent_branches"]
        assert all(degree<=2 for degree in degrees),(name,degrees)
        channels.append({"file":name,"order":order,
                         "raw_barred_degrees_in_evanescent_branches":degrees,
                         "nonzero_record_counts":{part:len(rows) for part,rows in data["results"].items()}})
    return {"scope":"Complete exact original-field 1PI tensors for all declared order-g and order-g^2 two-letter gauge sources; every ordered derivative is determined by the exact finite generator and simplex moments.",
            "finite_normalization":"b=r_V=0 in the full restored action, zero finite original-source and classical-partner changes; see finite_normalization.md.",
            "all_pass":True,"raw_channel_count":len(CHANNELS),"generated_file_count":len(OUTPUTS),
            "no_private_cache_inputs":True,"exact_tensor_field":"QQ(i)[d-4]",
            "checks":checks,"channels":channels,
            "inputs":{name:sha256(stage/name.split('/',1)[1]) if name.startswith('stage28/') else sha256(ROOT/name)
                      for name in sorted(["stage28/"+s for s in SOURCES]+list(DEPENDENCIES))},
            "sha256":{name:sha256(stage/name) for name in sorted(OUTPUTS)}}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",help="Regenerate in isolation and compare every output byte.")
    parser.add_argument("--jobs",type=int,default=3,help="Number of independent raw-channel workers (default 3).")
    args=parser.parse_args()
    if args.jobs<1:parser.error("--jobs must be positive")
    with tempfile.TemporaryDirectory(prefix="dr28-derivatives-") as temporary:
        temp=Path(temporary);stage=temp/"stage28";stage.mkdir()
        for name in ("stage25","stage26"):(temp/name).symlink_to(ROOT/name,target_is_directory=True)
        for name in SOURCES:shutil.copyfile(HERE/name,stage/name)
        print(f"derivative lane: rebuilding {len(CHANNELS)} exact original-field channels",flush=True)
        parallel([["derivative_q1.py",left,right,channel,"--order",str(order)]
                  for left,right,channel,order in CHANNELS],stage,args.jobs)
        print("derivative lane: raw channels complete; rebuilding density, Taylor replay, and word fixtures",flush=True)
        parallel([["derivative_density.py"],["derivative_taylor_replay.py"],["derivative_words.py"]],stage,args.jobs)
        print("derivative lane: checking local Fierz identities, ordered words, and output census",flush=True)
        execute(["derivative_checks.py"],stage)
        certificate=manifest(stage)
        (stage/MANIFEST).write_text(json.dumps(certificate,indent=2)+"\n")
        names=(*OUTPUTS,MANIFEST)
        if args.check:
            mismatches=[name for name in names if not (HERE/name).is_file()
                        or (HERE/name).read_bytes()!=(stage/name).read_bytes()]
            if mismatches:raise AssertionError("Derivative reproduction differs: "+", ".join(mismatches))
            print(f"derivative lane: all {len(names)} regenerated files match byte for byte",flush=True)
        else:
            for name in names:shutil.copyfile(stage/name,HERE/name)
            print(f"derivative lane: wrote {len(names)} deterministic certificates",flush=True)


if __name__=="__main__":main()
