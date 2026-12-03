"""Export the Stage 36 colour-network amplitudes without pickle dependencies."""
from pathlib import Path
import json,pickle

HERE=Path(__file__).resolve().parent
def main():
    data={}
    for n in (2,3):
        p=HERE.parent/'stage36/ch3_1_4/out'/f'g3_A_O1_{n}.pkl'
        src=pickle.loads(p.read_bytes())['store']
        data[str(n)]={name:[[list(k[0]),list(k[1]),str(v)] for k,v in terms.items()] for name,terms in src.items()}
    (HERE/'mixed_ring_input.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':main()
