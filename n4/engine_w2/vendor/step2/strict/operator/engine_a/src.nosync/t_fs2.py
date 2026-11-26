import json
import op_common as C
import cq_fsl2 as FS
r = FS.run(1, kinds=('L','M0'), log=print)
print(json.dumps(r, default=str)[:1500])
