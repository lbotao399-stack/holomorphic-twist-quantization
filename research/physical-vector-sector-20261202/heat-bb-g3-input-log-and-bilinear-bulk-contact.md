# Incoming UV variation and bilinear bulk contact on the physical three-field packet

Use the same historical trace source and physical unsplit standard gauge
as in the [middle-slot computation](heat-bb-g3-middle-input-log.md).
The exterior fields are (V_1(p_1),barred gaugino dotted 2(p_2),V_0(p_3))
with colors (E_{01},E_{10},E_{00}). Set (d_i=i(p_i)_0-(p_i)_3).
The following log coefficients are in
(g³ log(L/t_min)/(4π)^2) units, before counterterm signs.

## Completing the ordinary incoming UV variation on this packet

The free BV matrix has seven predecessors at each side slot (the two
exterior vectors): both left gauginos, each of the four vector
antifields, and the multiplier antifield. The middle exterior field
is not varied in these contributions.

The vector-antifield predecessors cannot occur in a local ordinary
input UV logarithm: the corresponding three fields have dimensions
(3+3/2+1), and ordinary ghost number requires exactly one rigid
source of dimension (-1/2). This leaves dimension five before
derivatives, above the source dimension four. The left gaugino
predecessors have combined field dimension (3/2+3/2+1=4) and no
rigid source; the multiplier antifield requires one rigid source and
has total (2+3/2+1-1/2=4). Their local log coefficients must be
constant in the external momenta. Thus zero external momenta suffice
for their UV calculation, without treating the exceptional integral
as a finite amplitude: the projection is onto the coefficient of
the short-time logarithm at fixed heat upper scale.

Contracting the full gauge-fixed cubic vertices gives zero logarithm
in all 18 box placements of these three candidate inputs. The
four non-box archives have 344 ordinary logarithm entries and no
barred-gaugino output at all. Therefore the side slots give zero.
The free ordinary input variation is the middle term (-12d_1).
Including the [independently checked](heat-bb-g2-factored-input-log.md)
nonlinear lower-source term (+16d_1), the ordinary incoming
variation on this packet is **(+4d_1)**.

## The independently integrated two-field bulk logarithm

Take the ordinary two-field bulk logarithm from the pinned
[Stage 31 export](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/0f0e542c792010743bd8a5d2edaeb68f33a5cbfe/stage31/oneloop/out/step0_bubbles_pure.json)
(key `G_log(L/eps)_coefficient_A`) and use the same physical BV
bracket and sign as in the two-field Ward replay. Place the bulk
bilinear on each leg of the cubic tree source. The contacts on the
first and third legs are zero. The middle contact with the
three-vector portion is (-4d_1+4d_2); the contact with the gaugino
antifield portion is (-4d_2). Their sum is **(-4d_1)**.
The center component of (E_{00}) decouples from the commutator
color of the cubic source.

This is only the bilinear-bulk/cubic-source contact. The independent
cubic-bulk/quadratic-source contact and finite Ward terms have not
been computed here. Using the bilinear result as the entire bulk
side would not pass the ordinary logarithm check.

The compressed evidence preserves the free census, all 18
zero-exterior-momentum box numerators, and the bilinear contact
split. For the side replay, restore the named rows in the
`box_logs` entries and regenerate their sparse logs, or use
`--ordinary-only --zero-exterior-uv` on the corresponding packets.
For the bulk replay, extract the indicated key as
`out/bulk_bilinear_log_pinned.json` and run
`check_box_bulk_bilinear_contact.py` from `stage31/oneloop`.
