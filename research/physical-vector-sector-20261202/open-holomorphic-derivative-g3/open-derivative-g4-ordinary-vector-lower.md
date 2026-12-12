# Intrinsic lower-topology ordinary vector source at fourth order

The operator is the same open-color relative derivative of the two BV-completed (b)'s as in the ordinary vector pentagon packet. This computation uses the pure-vector upper sewing: the first exterior polarization is the barred linear supersymmetry variation of the physical dotted gluino, and the other three are the original physical vector polarizations. It keeps the original nonexceptional transfer and the same open SU(2) component. It uses the signed curvature units (g^4/(4pi)^2); multiply by (-1/4) for the literal two-(b) normalization.

We compute the ordinary one-loop cycle terms with two, three, or four distinct denominators. The actual source is expanded both in the partial derivative and in the gauge connection. The ordinary vertices are the cubic and quartic Yang–Mills interactions. The source and interaction powers are required to sum to four. The new terms include graphs with a quartic Yang–Mills vertex and higher-valence source graphs. The previously computed pentagon terms with a two-slot source and four cubic vertices are separate. The pure-vector result does not include the other exterior BV replacements, nonlinear exterior sewing, outgoing amplitudes, bulk Ward terms, or counterterms.

The Wick driver keeps the entire barred numerator and the first evanescent coefficient before loop integration. For each oriented topology, the leading UV contribution has total loop degree (2n-4), with (n) the number of distinct routes. Terms of degree (2n-3) contribute only through the shift by the simplex centroid. No higher degree is present. This gives an exact comparison against the independent Cartesian Wick–Taylor projection. The scalar reduction uses the original shifted propagators. The cut of every four-route numerator is separately compared with its box master coefficient. The two-quartic subset also has a direct, independent Yang–Mills fourth-variation numerator calculation, which retains both open source colors.

## Exact projected amplitudes

| Distinct routes per cycle | Grouped momentum routes | Barred UV pole | Explicit evanescent finite |
| --- | ---: | --- | --- |
| Bubble | 7 | `23/4 + 75i/4` | `0` |
| Triangle | 42 | `-47/24 - 113i/8` | `25/12 - i/4` |
| Box | 42 | `19/8 + 23i/8` | `13/48 - 47i/48` |
| Lower vector sum | 91 | `37/6 + 15i/2` | `113/48 - 59i/48` |

The two UV methods agree for each source/vertex word and route. There are 270 exact oriented raw/UV reversal checks before grouping routes, 42 independent maximal box checks, and six independently derived two-quartic triangle numerators. The [amplitude sums](out/open-relative-g4-ordinary-vector-lower-sums.json) retain each exact partial scalar combination.

Adding the earlier vector pentagons gives a pure-vector pole `14/3+25i/3` and explicit evanescent finite term `299/120-53i/40` at this point. After incorporating all earlier five-distinct-route incoming partners, the [working partial sum](open-derivative-g4-ordinary-vector-levels.json) has pole `9/4+43i/4` and retains 21 box and 24 triangle coefficients. These are not expected to characterize the full Ward sum without the missing lower-topology partner and nonlinear terms. The surviving scalar coefficients are only statements at this fixed projection.

## Reproduce

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g4-ordinary-vector-lower.py 4 out/vector-lower-raw.json --journal out/vector-lower-raw.jsonl
python check-open-derivative-g4-ordinary-vector-lower-reversal.py out/vector-lower-raw.json
python check-open-derivative-g4-ordinary-vector-two-quartics.py out/vector-lower-raw.json
python check-open-derivative-g4-ordinary-vector-lower.py out/vector-lower-raw.json out/vector-lower-amplitudes.json
python combine-open-derivative-g4-ordinary-vector-levels.py open-derivative-g4-ordinary-upper-pentagons-sum.json out/vector-lower-amplitudes.json out/vector-levels.json
```
