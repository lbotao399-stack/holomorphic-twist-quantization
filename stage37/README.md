# Graph calculations in Appendix D

The field and vertex conventions are those of Chapters 3, 5, 6 and 10 of the rewritten article. In the heat-kernel tables one loop carries $1/(16\pi^2)$. The table variable `unused` carries the gauge parameter $t$ on segment 1 and $t'$ on segment 2. The two segments run from the standard gauge to the intermediate gauge and then to the split gauge. The BMHV word tables give the coefficient per planar colour face with the common coupling and loop factors removed.

| Calculation | Individual amplitudes | Sums and comparisons |
|---|---|---|
| Order-$g^3$ matter in mixed bases | [Wick contractions and spin polynomials](data/mixed_spin_wick.jsonl.gz), [11-dimensional](data/mixed_colour_11.jsonl.gz) and [14-dimensional colour tensors](data/mixed_colour_14.jsonl.gz) | [Block, fixed-pairing and transported-pairing results](mixed_tensor_checks.json), [the component with scalar colour 9 and both adjoint colours 6](mixed_exact.json) |
| Curvature pair in the covariant gauges | [Marked operator](data/covariant_marked_O.json.gz), [marked classical variation](data/covariant_marked_B.json.gz), [external contractions](data/covariant_external_contacts.jsonl.gz) | [Marked representative](covariant_marked_match.json), [ordinary-cut representative](covariant_transport.json) |
| Eight two-loop fans | [Wick numerators](fan_numerators.json), [Gaussian and proper-time densities](fan_faces.json), [bare finite parts and logarithms](fan_window.json) | [Short triangles, outer bubble densities and finite subtracted values](fan_dressings.json) |
| Two-letter transport | [Ordered source and ribbon incidences](two_site_incidence.json), [Wick coefficients at four independent holomorphic momentum components](data/two_site_general_plane.jsonl.gz), [aligned-frame calculation](data/two_site_plane_wick.jsonl.gz), [zero-momentum Wick coefficients](data/two_site_zero_wick.jsonl.gz), [proper one-loop insertions](data/two_site_forest_amplitudes.jsonl.gz) | [All projected two-letter coefficients](data/two_site_finite_words.jsonl.gz), [closed curvature–scalar exchange](two_site_exchange.json) |
| One-loop local action | [Cubic tadpole](bulk_one_point.json), [two- and three-field cuts](data/bulk_field_cuts.jsonl.gz), [heat contacts](data/bulk_heat_contacts.json.gz), higher-field cuts on [segment 1](data/higher_bulk_cuts_1.jsonl.gz) and [segment 2](data/higher_bulk_cuts_2.jsonl.gz) | [Quadratic and cubic action](data/local_action.jsonl.gz), [first-segment](data/higher_local_1.jsonl.gz) and [second-segment equations](data/higher_local_2.jsonl.gz), [external degree of each closed field chain](bulk_degrees.json) |
| Order-$g^4$ in standard gauge | [Two active source sites](data/standard_polygons.jsonl.gz), [one spectator site](data/standard_spectators.jsonl.gz), [external momentum degrees](data/polygon_momentum_degrees.jsonl.gz) | [Sum by input word, boundary order, output word and gluon components](polygon_checks.json) |
| Two-loop BMHV words | [Field incidences and contracted subgraphs](dr_catalogue.json.gz), [individual Wick and forest Laurent coefficients](data/dr_parent_coefficients.jsonl.gz), [finite composite-vertex insertions](data/dr_finite_composite.jsonl.gz) | [Laurent sums](dr_exact_results.json), [ghost, covariant derivative and gaugino at each site](dr_comparison.json) |

## Reading a diagram

The [diagram atlas](../article_rewrite/feynarts/marked_graphs/atlas.pdf) has a bookmark for each graph family. The [plate index](atlas_index.json) gives the page range and panel count. Field assignments sharing the same displayed incidence have individual rows in the amplitude files. The component expansion supplies the ordered Wick contractions, FeynArts 3.12 paints the incidence topologies, and the renderer places the labels, cuts and marks on the recorded edges.

- **Fans.** `L0/L3` means cut edge 0 and mark edge 3. `L3/R` replaces edge 3 with the boundary kernel. The same keys identify the numerator, window integral and lower insertions.
- **Two-site words.** `T01` is graph index 0. The input/output letters `c,b,g,be` are the ghost, completed curvature, barred scalar and hatted matter fermion. A Wick row gives the two inputs, the number of loop half-edges at each input, the cut, the mark, the two outputs and their coefficients. Equal cut and mark indicate the boundary kernel. In the general-plane calculation `c0,c1` are the holomorphic components of the first external momentum and `c2,c3` those of the second. A moment term records three covariance powers, four saddle-momentum powers and the coefficient. Every saddle power vanishes in the finite part and the coefficient is independent of all four external components. The finite word row is `[segment,input1,input2,output1,output2,sectors,proper_insertion]`. Sum its sector coefficients using the [Mellin sector densities](data/two_site_mellin_sectors.jsonl.gz) and the series in Appendix D, then add its signed proper insertion. Sector indices start at zero. The two rationals at the end of a sector row are its first two series terms. The full coefficient uses the convergent series. The finite composite counterterm in $\mathcal C'_t$ remains an independent addend. The derivation from $J^{\rm loc}_{2,t}$ acts at one site.
- **Local action.** The groups between vertical bars give the external legs at successive cubic or quartic vertices. The loop line entering vertex $j$ carries cut index $j$, starting at zero. In the higher-field files, direction 0 gives the momentum-independent part. Directions 1, 2 and 3 give the linear coefficients in the corresponding independent incoming momentum. The last momentum is fixed by conservation. `J` is the marked primitive in the ordered Wick convention. `F` is the accompanying ordinary primitive. `F3,F4,J3,J4` are their attachments to the classical cubic and quartic vertices.
- **BMHV words.** `D0001` and `C001` denote the first field-decorated parent and contracted graph. Each row of the [Laurent ledger](data/dr_parent_coefficients.jsonl.gz) gives a one-based Wick number and parent number. Its terms identify the contracted graph, external momentum degrees, Laurent power, powers of $\zeta(2)$ and the auxiliary-mass logarithm, complex coefficient and two external colour orders at each source placement. The ghost in these files has the opposite sign to the ghost of Chapter 3. Appendix D gives the conversion for each word.

## Reproduction

From the repository root, the following command reassembles the results from the published Wick, forest and sector files. It requires Python and SymPy.

```sh
python3 stage37/verify_graphs.py
```

The following calculations replay individual reductions. The graph generators use Python 3.13, SymPy, NumPy, SciPy, NetworkX and python-flint. Rendering the vector plates also requires ReportLab.

```sh
python3 stage37/mixed_full_tensor.py
python3 stage37/covariant_marked.py O
python3 stage37/covariant_marked.py B
python3 stage37/covariant_match.py
python3 stage37/marked_fan.py
python3 stage37/fan_integrals.py
python3 stage37/fan_periods.py
python3 stage37/fan_window.py
python3 stage37/fan_dressings.py
python3 stage37/two_site_exchange.py
python3 stage37/bulk_one_point.py
python3 stage37/polygon_sums.py
python3 stage37/dr_finite_composite.py
python3 stage37/dr_compare.py
```

To contract the two-letter sources before specializing their holomorphic momenta, run the following commands from the root.

```sh
for segment in 1 2
do
  python3 stage37/two_site_amplitudes.py scratch/two-site "$segment" --general-plane
  for side in left right
  do
    python3 stage37/two_site_amplitudes.py scratch/two-site "$segment" --general-plane --spectator "$side"
  done
done
python3 stage37/two_site_plane.py --general scratch/two-site
```

For a two-loop BMHV replay, `python3 stage37/dr_exact.py cff scratch/cff --workers 1 --chunks 36` computes Wick contractions 7057–7440 from the source-field vertices. The output `scratch/cff/0036.jsonl.gz` has 384 contractions. The 128 with nonzero entries contribute 288 genuine graph coefficients and 160 one-loop counterterm coefficients. Each entry can be compared with the corresponding row of the [Laurent table](data/dr_parent_coefficients.jsonl.gz). To evaluate all ten channels, run `python3 stage37/dr_batch.py scratch --workers 2`.

For the two-site proper-time integrals, [the sector reduction](two_site_schwinger.py) consumes the recorded Gaussian moments, and [the forest reduction](two_site_forests.py) integrates each short loop at fixed remaining loop momentum.

To rebuild the plates from their incidences, run the following commands with a Wolfram kernel that loads FeynCalc and FeynArts 3.12. The painted curves are also stored in the repository, so the last command alone rebuilds the PDFs from those curves.

```sh
python3 stage37/graph_atlas.py prepare
WolframKernel -script stage37/diagram_paths.wl
python3 stage37/graph_atlas.py render
```
