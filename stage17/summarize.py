"""Stage 17: rewrite the two-loop paragraph of the note from the logs of the runs (complete or still running)."""
import os, re, json, glob
D = os.path.dirname(os.path.abspath(__file__))
rd = lambda f: open(os.path.join(D, f)).read() if os.path.exists(os.path.join(D, f)) else ""
done = lambda f: "exit 0" in rd(f) or os.path.exists(os.path.join(D, f.replace(".log", ".json")))

s2 = [l for l in rd("fan_original_n2.log").splitlines() if "split = holomorphic" in l]
nz = [l.split(" |")[0] for l in s2 if "outputs: []" not in l]
fin2 = "n = 2: original theory" in rd("fan_original_n2.log")
a = (f"- Fan, closed letters ({'complete' if fin2 else 'run in progress'}): {len(s2)} of 64 words contracted, 5 positions each; "
     f"$W_c[G_{{\\rm split}}]=W_c[\\iota\\bar\\partial^*p]$ for {sum('positions: True' in l for l in s2)} of them, "
     f"{len(nz)} non-zero ({', '.join('`' + w + '`' for w in nz)}).")
lines = []
for f in sorted(glob.glob(os.path.join(D, "fan_original_letters_n2_part*.log"))):
    lines += [l for l in open(f).read().splitlines() if "cohomology-only:" in l]
finL = all("n = 2: W_c" in open(f).read() for f in glob.glob(os.path.join(D, "fan_original_letters_n2_part*.log")))
hasA = [l for l in lines if re.search(r"\bA[12]\b", l.split("|")[0])]
lb = [l for l in lines if not re.search(r"\bA[12]\b", l.split("|")[0])]
b = (f"- Fan, one letter a gaugino field or a gauge field, the others closed letters ({'complete' if finL else 'run in progress'}): {len(lines)} of 192 words; "
     f"equality for {sum('cohomology-only: True' in l for l in lines)}; of the {len(hasA)} words with $A_a$, {sum('non-zero: True' in l for l in hasA)} are non-zero; "
     f"of the {len(lb)} words with a gaugino field, {sum('non-zero: True' in l for l in lb)} are non-zero.")
k = [l for l in rd("kite_original.log").splitlines() if "'e0'" in l]
zero = "{'e0': 0, 'e1': 0, 'f': 0, 'h0': 0, 'h1': 0} {'e0': 0, 'e1': 0, 'f': 0, 'h0': 0, 'h1': 0}"
fink = "kite in the original theory" in rd("kite_original.log")
c = (f"- Kite (two letters to one letter), closed letters ({'complete' if fink else 'run in progress'}): {len(k)} of 16 words, 5 positions, "
     f"with every field on every line and with the cohomology components only: zero in {sum(zero in l for l in k)} of them.")
cf = os.path.join(D, "fan_original_coeff.json")
if os.path.exists(cf):
    j = json.load(open(cf))
    g = lambda k: j.get(k)
    d = ("- Comparison with $B_2$ (`fan_original_coeff.py`, complete): on 13 words (9 with $B_2\\ne0$, 4 with $B_2=0$), at general momenta, "
         f"$W_c/N_c$ is the same for the 5 positions: {g('n = 2: W_c / N_c is the same for all 5 positions (two momentum configurations, off the cone)')}; "
         f"independent of the momenta: {g('n = 2: the coefficients do not depend on the momenta')}; "
         f"same support as $B_2$: {g('n = 2: support equals that of B_2 on these words')}; "
         f"$C=g_2\\cdot B_2$ with one constant $g_2$ after the rescaling of the letters fixed at one loop: {g('n = 2: C = g_2 * (rescaled B_2) with one constant g_2')}.")
else:
    d = "- Comparison of the two-loop numerators with $B_2\\cdot N_c$ on 13 words (`fan_original_coeff.py`): run in progress, no result yet."
text = "\n" + "\n".join([a, b, c, d]) + "\n"
p = os.path.join(D, "Graphs of the original theory.md")
s = open(p).read()
if "STATUS_TWO_LOOPS" in s:
    s = s.replace("STATUS_TWO_LOOPS", "<!--TWO_LOOPS_BEGIN-->" + text + "<!--TWO_LOOPS_END-->")
else:
    s = re.sub(r"<!--TWO_LOOPS_BEGIN-->.*?<!--TWO_LOOPS_END-->", lambda m_: "<!--TWO_LOOPS_BEGIN-->" + text + "<!--TWO_LOOPS_END-->", s, flags=re.S)
open(p, "w").write(s)
print(text)
