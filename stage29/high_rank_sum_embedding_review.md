# Independent review of the complete raw cubic rank-three coefficient

## Reviewed statement

The claim in `high_rank_sum.py` is justified within its stated scope: for the original two-loop, order-
\(g^3\) families with source
\(f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\) and output
\(\Lambda^C(p)V^D(v)\), the coefficient of the retained rank-three constant-spinor invariant vanishes separately in the `E` and `Delta0` sums. This statement holds for every coefficient of the mass-independent cubic polynomial in the eight barred momentum components, every retained colour tensor, every original output spinor/vector entry, and every Laurent coefficient through \(\epsilon^0\). All four source dotted-index assignments are included.

The invariant is the existing `constant_spinor_rank_3_ordered_contraction` of `recovery_two_chains.py`: the complete ordered contraction of two bilinears
\(s_0^{\mathrm T}\widehat C\widehat\Gamma_{[\hat a\hat b\hat c]}s_0\). Its value or dimensional continuation is never chosen. The reported zero is its coefficient.

**Proper source forests are excluded.** This result does not determine the restored \(Q_2\), the complete nonlocal raw amplitude, lower Taylor degrees accompanied by auxiliary-mass powers, or the rank-four invariant. External hatted momenta are zero in the original external-field prescription; all eight barred momentum components remain independent.

## Why the eight-vector encoding is a polynomial identity

`ExactE2.momvec` and `two_loop_exact_denominator.denominator` attach an independent exponent slot to each entry of `P0`. The choice

```text
P0 = (e0,e1,e2,e3,e0,e1,e2,e3)
```

therefore does not identify the two external momenta. The first four exponent slots represent \(p_0,p_1,p_2,p_3\), and the last four represent \(v_0,v_1,v_2,v_3\). A route with external coefficients \((c_p,c_v)\) is replaced by four copies of each coefficient. Its polynomial momentum is exactly

\[
c_p\sum_{\mu=0}^{3}p_\mu e_\mu+
c_v\sum_{\mu=0}^{3}v_\mu e_\mu=c_p p+c_v v.
\]

The repeated numerical basis vectors are multiplied by distinct formal variables. Numerator multiplication, scalar-denominator multiplication, and tensor contraction add exponent tuples without identifying their entries. Consequently the encoding is the identity on the polynomial ring in the eight barred components. It is not a restricted numerical momentum fixture.

The route change is linear, including the external shift in `theta_basis`. I checked its commutation with this embedding on all 51 retained original graphs. The original loop count, line classes, route type, loop coefficients, and every external route coefficient agree exactly. The separate executable review also evaluates three individually nonzero graphs at three exact rational pairs of momenta and compares all scalar Laurent coefficients and output tensor entries with the direct original two-vector evaluator. Those comparisons are additional checks, not the proof of polynomial coverage.

## Taylor degree, mass power, and Laurent range

The raw proxy permits only `G` and `L1`. Thus all denominator shifts are physical external shifts; the forest shifts by an outer loop momentum are absent. Each nonconstant denominator-shift factor has external degree at least one. The inherited `maximum_order=4` therefore suffices for every cubic coefficient. Truncating products above external degree three is exact because all external degrees are nonnegative.

The final evaluator keeps exactly total external degree three and exactly auxiliary-mass power zero. After Gaussian pairing, the two-loop scalar mass power is

\[
4+\texttt{first}+\texttt{cross}+\texttt{second}
 -\texttt{densities[0]}-\texttt{densities[1]}-\texttt{densities[2]}.
\]

This follows directly from `int2` and `F2`; the binomial shifts of the denominator powers sum to the number of Gaussian pairs. The mass-power test is thus the advertised mass-independent selection, rather than an arbitrary scalar-integral exclusion. The scalar-series backend uses the repository loop measure and retains double poles, simple poles, and finite terms, including the mass logarithms and \(\zeta(2)\). `add_series` asserts that finite Laurent order is available before storing coefficients.

The review concerns precisely this finite Taylor sector. It does not extend the result to an unexpanded nonexceptional integral.

## Complete rank capacity and inherited signs

An ordered word of length \(r\) reduces to antisymmetric ranks \(r,r-2,\ldots\). A rank-three bilinear therefore needs an odd word of length at least three. Two such bilinears are needed for the specified contracted rank-three invariant. In the complete original census, the capable open-word patterns are exactly

\[
(3,3),\qquad(3,5).
\]

The length-five terms are included. Although the rank-five bilinear vanishes under the original transpose condition, a length-five ordered word also has a rank-three part and cannot be omitted. The eight `(4,4)` branches have even antisymmetric ranks and cannot contribute to the rank-three invariant; no conclusion about their rank-four coefficient is made.

`hat_pairs` supplies every Gaussian metric pairing to `many_chains` before the terminal invariant is read. No open subgraph word is scalarized. On every retained terminal contraction the implementation now asserts the stronger identity that the entire result equals the rank-three invariant times its polynomial coefficient in the hatted dimension. Empty hatted cycles and orientation signs remain attached.

The census per source dotted assignment is:

| Item | Exact count |
|---|---:|
| Original `E` Wick contractions | 2448 |
| Original `Delta0` Wick contractions | 3384 |
| Canonical original graphs | 1008 |
| Original massless polynomial self-edge exclusions | 39 |
| Explicit hatted derivative on an external field with zero hatted momentum | 79 |
| Remaining original propagator branches | 9340 |
| Rank-three-capable branches | 94 |
| Capable `E` branches | 14 |
| Capable `Delta0` branches | 80 |
| Retained canonical graphs | 51 |

The 94 capable branches consist of 90 `(3,3)` and four `(3,5)` branches. The other 9246 branches fail the exact rank-capacity condition.

Graph signs, Majorana endpoint orientations, source ordering, colour factors, and canonical multiplicities are inherited from the original checked engine. The new evaluator retains the family sign and the factor

\[
\frac{\texttt{multiplicity}}{\prod_j(\texttt{multiset.count}(j))!}.
\]

I checked that the canonical multiplicities reassemble the original Wick-contraction counts and that all four stored graph/multiplicity/capacity lists equal the regenerated list. This review does not claim a fresh independent derivation of every inherited Wick sign. The independent rational-momentum comparisons also share the original tensor and sign backend; they specifically test the new component encoding against the unmodified route.

## Actual cancellation and replay evidence

The zero statement is not inferred from the length of a serialized list. In particular, each archived `Delta0` total contains 40 stored rows whose tensor entries cancel to zero. `high_rank_sum_review.py` reconstructs every total from the individual graph records, preserving family, colour, momentum exponent, Laurent order, scalar monomial, and both output indices. It compares those reconstructions with the recorded totals and checks that every scalar entry is exactly zero.

The individual graph records are nonzero: the numbers of nonzero scalar entries before summing graphs are respectively 3136, 7552, 7552, and 3136 for source assignments `000`, `001`, `010`, and `011`. Thus the cancellation is not a consequence of an empty evaluator.

The executable review contains 21 passing checks: complete separate-family reaggregation for all four dotted assignments, nonzero individual-graph checks, and nine full-tensor comparisons using the literal Stage 28 witness, an original `Delta_hat` graph, and another original nonzero graph. The three momentum pairs include noninteger rational components. The independent review replay command is:

```bash
python stage29/high_rank_sum_review.py --check
```

I additionally performed 60 exact checks: eight comparisons of the four archived census/graph lists, 51 complete route-embedding comparisons, and one original-multiplicity reconstruction. These are structural checks of coverage and routing; they are not 60 additional loop amplitudes.

The four `high_rank_sum_moments_*_audit.json.gz` packets retain the complete nonzero per-graph scalar-moment tensors before any scalar Laurent coefficient is used. I independently decompressed them, checked their recorded compressed and uncompressed hashes, checked their graph keys and multiplicities against the corresponding full raw polynomial packets, and reaggregated every tensor entry while retaining family, colour, momentum powers, original scalar-integral arguments, hatted-dimension power, and both output indices. All entries cancel exactly:

| Source assignment | Nonzero individual graph moment tensors | Distinct summed moment slots | Nonzero summed entries |
|---|---:|---:|---:|
| `000` | 2240 | 280 | 0 |
| `001` | 6976 | 656 | 0 |
| `010` | 6976 | 656 | 0 |
| `011` | 2240 | 280 | 0 |

This stronger cancellation is already an identity between the retained Gaussian moment tensors, with the hatted dimension still formal. Its scope remains the same cubic, mass-independent raw sector. It does not insert any missing proper forest. Each complete moment packet can also be regenerated with, for example,

```bash
python stage29/high_rank_sum_moments.py --dots 001 --check
```

and the other three displayed dotted assignments.

**Review conclusion:** the complete raw cubic rank-three cancellation is supported. A prepared or physically restored \(Q_2\) conclusion would require the separate source/partner forests and finite restoration terms, and is not established by these files.
