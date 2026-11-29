#!/usr/bin/env python3
"""Complete one-loop connection-source contribution for finite ordered words.

Original Leibniz expansion is integrated term by term and compared with
the closed endpoint-dependent formula. Both original Majorana outputs,
the hatted slash, all colour tensors and output exchange signs are kept.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import sympy as sp

import covariant_derivative_connection as ORIGINAL

HERE = Path(__file__).resolve().parent
EPSILON, LOGARITHM = sp.symbols('epsilon log_p2_over_mu2')


@lru_cache(None)
def integrated_mean_ratio(number):
    """Exact normalized Gamma quotient, before the scalar bubble factor."""
    return sp.cancel(sp.rf(1 - EPSILON, number + 1) / sp.rf(2 - 2 * EPSILON, number + 1))


def source_row_identity():
    reports = []
    for count, state_number in product((1, 3), (0, 1)):
        hat = ORIGINAL.hats(count)
        dimension = hat[0].rows
        identity = sp.eye(dimension)
        state = (identity[:, 0] if state_number == 0 else
                 sp.Matrix([sp.Rational(3, 5), sp.Rational(4, 5)] + [0] * (dimension - 2)))
        gamma = [sp.kronecker_product(matrix, identity) for matrix in ORIGINAL.CV.GAMMA]
        rows = [sp.kronecker_product(sp.eye(4)[2 + dot, :], state.T) for dot in range(2)]
        spinor_gamma = {(undotted, dotted): sum(
            (ORIGINAL.CV.SIG[mu][undotted, dotted] * gamma[mu] for mu in range(4)),
            sp.zeros(4 * dimension)) for undotted, dotted in product(range(2), repeat=2)}
        checked = 0
        for source_dot, first_undotted, second_undotted, first_dot, second_dot in product(range(2), repeat=5):
            literal = rows[source_dot] * spinor_gamma[first_undotted, first_dot] * spinor_gamma[second_undotted, second_dot]
            target = (-4 * ORIGINAL.CV.EPS_UP[source_dot, first_dot]
                      * ORIGINAL.CV.EPS_UP[first_undotted, second_undotted] * rows[second_dot])
            assert literal == target
            checked += 1
        hatted_nonzero = 0
        for source_dot, connection_dot, hatted_gamma in product(range(2), range(2), hat):
            literal = rows[source_dot] * sp.kronecker_product(ORIGINAL.CV.G5, hatted_gamma) * spinor_gamma[0, connection_dot]
            hatted_nonzero += literal != sp.zeros(1, 4 * dimension)
        assert hatted_nonzero
        reports.append({'hatted_directions': count, 'source_state': state_number,
                        'general_dotted_identity_row_checks': checked,
                        'nonzero_hatted_slash_connection_rows': hatted_nonzero,
                        'output_columns_closed': False})
    return {'exact_original_identity':
            'e_barlambda_dota^T gamma_{b,dotu} gamma_{c,dotv} = -4 epsilon^{dota,dotu} epsilon^{b,c} e_barlambda_dotv^T',
            'holomorphic_source_consequence': 'b=c=+ gives zero because epsilon^{++}=0',
            'covariance_terms_integrated_before_original_row_identity': True,
            'matrix_controls': reports}


def mean_coefficients():
    independent = json.loads((HERE / 'connection_bubble_moments.json').read_text())
    records = []
    for number in range(13):
        rational = integrated_mean_ratio(number)
        pole = rational.subs(EPSILON, 0)
        finite = sp.expand((2 - LOGARITHM) * pole + sp.diff(rational, EPSILON).subs(EPSILON, 0))
        wanted_finite = (2 * sp.harmonic(number + 2) - sp.harmonic(number + 1) - LOGARITHM) / (number + 2)
        assert pole == sp.Rational(1, number + 2)
        assert sp.expand(finite - wanted_finite) == 0
        old = independent['moment_controls'][number]
        assert sp.sympify(old['mean_pole']) == pole
        assert sp.expand(sp.sympify(old['mean_finite']) - finite) == 0
        records.append({'internal_derivative_count': number, 'exact_ratio_to_scalar_bubble': str(rational),
                        'pole': str(pole), 'finite': str(finite)})
    # Empty word and the linear field-strength source provide separate controls.
    assert integrated_mean_ratio(0) == sp.Rational(1, 2)
    curvature = sp.cancel(integrated_mean_ratio(0) - integrated_mean_ratio(1))
    assert sp.cancel(curvature - (1 - EPSILON) / (2 * (3 - 2 * EPSILON))) == 0
    assert curvature.subs(EPSILON, 0) == sp.Rational(1, 6)
    finite = sp.expand((2 - LOGARITHM) * curvature.subs(EPSILON, 0)
                       + sp.diff(curvature, EPSILON).subs(EPSILON, 0))
    assert finite == sp.Rational(5, 18) - LOGARITHM / 6
    return {'all_length_exact_mean_gamma':
            'exp(EulerGamma*epsilon)*(mu^2/p^2)^epsilon*Gamma(epsilon)*Gamma(n+2-epsilon)*Gamma(1-epsilon)/[16*pi^2*Gamma(n+3-2*epsilon)]',
            'all_length_pole_without_16pi2': '1/[(n+2)*epsilon]',
            'all_length_finite_without_16pi2':
            '[2*sum_{t=1}^{n+2}(1/t)-sum_{t=1}^{n+1}(1/t)-log(p^2/mu^2)]/(n+2)',
            'rank_controls_against_independent_tensor_packet': records,
            'curvature_vector_momentum_ratio': str(curvature),
            'curvature_pole': '1/6', 'curvature_finite': str(finite)}


def tree_factor(term, is_internal, loop_variables, external_variables):
    value = sp.Integer(1)
    for field, _, derivatives in term:
        for index in derivatives:
            if field == 'V':
                value *= external_variables[index] - loop_variables[index]
            else:
                value *= loop_variables[index] if is_internal else -external_variables[index]
    return value


def endpoint_data(left_length, right_length, placement, connection_index, internal_source):
    left = tuple(('u', j) for j in range(1, left_length + 1))
    right = tuple(('v', j) for j in range(1, right_length + 1))
    if placement == 'left' and internal_source == 0:
        internal = left[connection_index:]
        outside = left[:connection_index - 1] + right
        sign = (-1) ** right_length
    elif placement == 'left':
        internal = left[:connection_index - 1] + right
        outside = left[connection_index:]
        sign = (-1) ** (left_length - 1)
    elif internal_source == 0:
        internal = left + right[:connection_index - 1]
        outside = right[connection_index:]
        sign = (-1) ** (right_length - 1)
    else:
        internal = right[connection_index:]
        outside = left + right[:connection_index - 1]
        sign = (-1) ** left_length
    return internal, outside, sign


def ordered_word_replay():
    records = []
    phase_checks = 0
    integrated_checks = 0
    source_exchange_checks = 0
    two_connection_terms = 0
    attachments = ORIGINAL.literal_attachments()
    for left_length, right_length in product(range(5), repeat=2):
        left = tuple(('u', j) for j in range(1, left_length + 1))
        right = tuple(('v', j) for j in range(1, right_length + 1))
        indices = left + right
        external = {index: sp.Symbol('p_' + str(index[0]) + str(index[1])) for index in indices}
        loop = {index: sp.Symbol('k_' + str(index[0]) + str(index[1])) for index in indices}
        expansions = {'left': ORIGINAL.source_expansion(left), 'right': ORIGINAL.source_expansion(right)}
        source_connection_count = lambda term: sum(field == 'V' for field, _, _ in term)
        two_connections = sum(source_connection_count(first) + source_connection_count(second) == 2
                              for first, second in product(expansions['left'], expansions['right']))
        two_connection_terms += two_connections
        rows = []
        for placement, length in (('left', left_length), ('right', right_length)):
            word = left if placement == 'left' else right
            other = right if placement == 'left' else left
            side_number = 0 if placement == 'left' else 1
            for connection_index in range(1, length + 1):
                connection_label = word[connection_index - 1]
                trees = [term for term in expansions[placement] if source_connection_count(term) == 1
                         and any(field == 'V' and vector_index == connection_label for field, vector_index, _ in term)]
                assert len(trees) == 2 ** (connection_index - 1)
                for internal_source in (0, 1):
                    internal, outside, sign = endpoint_data(left_length, right_length, placement, connection_index, internal_source)
                    tree = sum(tree_factor(term, internal_source == side_number, loop, external) for term in trees)
                    for index in other:
                        tree *= loop[index] if internal_source != side_number else -external[index]
                    literal = sp.expand(tree)
                    target = sign * sp.prod(loop[index] for index in internal) * sp.prod(external[index] for index in outside)
                    assert sp.expand(literal - target) == 0
                    # Integrate every expanded original term separately. The only
                    # covariance would end on gamma_connection and has already
                    # been proved zero by the original source-row identity.
                    variables = tuple(loop.values())
                    polynomial = sp.Poly(literal, *variables)
                    integrated = sum(coefficient.subs({p: 1 for p in external.values()})
                                     * integrated_mean_ratio(sum(powers))
                                     for powers, coefficient in polynomial.terms())
                    assert sp.cancel(integrated - sign * integrated_mean_ratio(len(internal))) == 0
                    integrated_checks += 1
                    # The source exchange swaps word lengths and endpoint rows.
                    exchanged_placement = 'right' if placement == 'left' else 'left'
                    exchanged_internal, _, exchanged_sign = endpoint_data(
                        right_length, left_length, exchanged_placement, connection_index, 1 - internal_source)
                    assert len(exchanged_internal) == len(internal) and exchanged_sign == sign
                    source_exchange_checks += 1
                    selected = [row for row in attachments if row['derivative_placement'] == placement
                                and row['internal_source_fermion_slot'] == internal_source]
                    for attachment in selected:
                        momentum_sign = attachment['action_output_momentum_in_units_of_p']
                        phase = (sp.I ** (left_length + right_length)
                                 * sp.Rational(attachment['coefficient_of_i_before_bubble_first_moment'])
                                 * momentum_sign ** (left_length + right_length - 1) * sign)
                        wanted = (sp.I ** (left_length + right_length) * sp.Rational(1 if placement == 'left' else -1, 2)
                                  * sign * (1 if attachment['action_output'] == 'C'
                                            else (-1) ** (left_length + right_length + 1)))
                        assert sp.simplify(phase - wanted) == 0
                        phase_checks += 1
                    rows.append({'connection_placement': placement, 'connection_position': connection_index,
                                 'internal_source_fermion_slot': internal_source,
                                 'original_Leibniz_terms': len(trees),
                                 'internal_derivative_indices': list(internal),
                                 'external_derivative_indices': list(outside),
                                 'derivative_momentum_sign': sign,
                                 'exact_integrated_ratio_to_scalar_bubble': str(sp.cancel(integrated))})
        if not indices:
            assert not rows and two_connections == 0
        records.append({'left_word_length': left_length, 'right_word_length': right_length,
                        'one_connection_endpoints': rows, 'two_connection_source_tadpoles_retained': two_connections,
                        'two_connection_tadpole_vector_numerator': 'sigma^R_{+dotu} sigma_{R,+dotv}=0'})
    assert integrated_checks == 200 and phase_checks == 800
    # Both covariant connection vectors lie in the same original null plane.
    null_checks = []
    for first, second in product(range(2), repeat=2):
        value = sum(ORIGINAL.CV.SIG[mu][0, first] * ORIGINAL.CV.SIG[mu][0, second] for mu in range(4))
        assert sp.expand(value) == 0
        null_checks.append({'dotted_vector_indices': [first, second], 'propagator_numerator': '0'})
    return {'word_pairs': records, 'literal_tree_to_integrated_endpoint_checks': integrated_checks,
            'literal_action_orientation_and_exchange_phase_checks': phase_checks,
            'source_fermion_exchange_checks': source_exchange_checks,
            'original_two_connection_terms_retained': two_connection_terms,
            'two_connection_original_vector_metric_checks': null_checks,
            'all_word_proper_ultraviolet_forests': [[]],
            'first_word_controls': [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]]}


def singlet_total_derivative_control():
    # Keep each of the two open source rows separately. The binomial
    # distribution is the original repeated Leibniz rule on the invariant
    # source; its connection part must vanish at zero total momentum.
    rows = []
    for total in range(1, 10):
        first = sp.Integer(0)
        second = sp.Integer(0)
        for left in range(total + 1):
            right = total - left
            weight = sp.binomial(total, left)
            first += weight * (sp.Integer(-1) ** right * sum((integrated_mean_ratio(left - j) for j in range(1, left + 1)), sp.Integer(0))
                               - sp.Integer(-1) ** (right - 1) * sum((integrated_mean_ratio(j + left - 1) for j in range(1, right + 1)), sp.Integer(0)))
            second += weight * (sp.Integer(-1) ** (left - 1) * sum((integrated_mean_ratio(j + right - 1) for j in range(1, left + 1)), sp.Integer(0))
                                - sp.Integer(-1) ** left * sum((integrated_mean_ratio(right - j) for j in range(1, right + 1)), sp.Integer(0)))
        assert sp.cancel(first) == 0 and sp.cancel(second) == 0
        rows.append({'total_derivative_length': total, 'first_open_row_residual': '0', 'second_open_row_residual': '0'})
    return rows


def displayed_result(kind, side, tag):
    if side == 'left':
        lengths = [('r-j+2', 'r-j+1', 'r-j+3'), ('j+s+1', 'j+s', 'j+s+2')]
    else:
        lengths = [('j+r+1', 'j+r', 'j+r+2'), ('s-j+2', 's-j+1', 's-j+3')]
    coefficients = []
    for pole_denominator, finite_short_sum, exact_denominator in lengths:
        if kind == 'exact':
            coefficients.append(r'\frac{\Gamma(@P@-\epsilon)}{\Gamma(@D@-2\epsilon)}'
                                .replace('@P@', pole_denominator).replace('@D@', exact_denominator))
        elif kind == 'pole':
            coefficients.append(r'\frac{1}{@P@}'.replace('@P@', pole_denominator))
        else:
            coefficients.append(r'\frac{2\displaystyle\sum_{t=1}^{@P@}\frac1t'
                                r'-\displaystyle\sum_{t=1}^{@S@}\frac1t-\log\frac{p^2}{\mu^2}}{@P@}'
                                .replace('@P@', pole_denominator).replace('@S@', finite_short_sum))
    front = (r'\frac{i^{r+s}g^2}{16\pi^2\epsilon}' if kind == 'pole'
             else r'\frac{i^{r+s}g^2}{16\pi^2}')
    if side == 'right':
        front = '-' + front
    if kind == 'exact':
        front += (r'e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon'
                  r'\Gamma(\epsilon)\Gamma(1-\epsilon)')
    if side == 'left':
        formula = r'''\[
\begin{aligned}
&@FRONT@\\
&\quad\times\sum_{j=1}^r
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^r p_{+\dot u_\ell}\right)
\left(\prod_{\ell=1}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^s @FIRST@\Bigl[\\
&\qquad\delta^{BD}\sum_{x,y}F_{Axy}F_{Cxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{BC}\sum_{x,y}F_{Axy}F_{Dxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^{r-1}@SECOND@\Bigl[\\
&\qquad\sum_xF_{AxD}F_{BxC}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{AxC}F_{BxD}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot u_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{@TAG@}
\]
'''
    else:
        formula = r'''\[
\begin{aligned}
&@FRONT@\\
&\quad\times\sum_{j=1}^s
\left(\prod_{\ell=1}^r p_{+\dot u_\ell}\right)
\left(\prod_{\substack{\ell=1\\\ell\ne j}}^s p_{+\dot v_\ell}\right)\Bigg\{\\
&\quad(-1)^{s-1}@FIRST@\Bigl[\\
&\qquad\sum_xF_{BxD}F_{AxC}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\qquad+(-1)^{r+s+1}\sum_xF_{BxC}F_{AxD}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot b}}^T)_c\Bigr]\\
&\quad+(-1)^r@SECOND@\Bigl[\\
&\qquad\delta^{AD}\sum_{x,y}F_{Bxy}F_{Cxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\qquad+(-1)^{r+s+1}\delta^{AC}\sum_{x,y}F_{Bxy}F_{Dxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_{+\dot v_j})_d
(e_{\bar\lambda_{\dot a}}^T)_c\Bigr]\Bigg\}.
\end{aligned}
\tag{@TAG@}
\]
'''
    return (formula.replace('@FRONT@', front).replace('@FIRST@', coefficients[0])
            .replace('@SECOND@', coefficients[1]).replace('@TAG@', str(tag)))


def document():
    start = r'''# Complete connection contribution for arbitrary ordered covariant words

Consider the original ordered source with finite word lengths \(r,s\),
whose derivative indices, in their original order, are
\(+\dot u_1,\ldots,+\dot u_r\) and
\(+\dot v_1,\ldots,+\dot v_s\):

\[
(D_{+\dot u_1}\cdots D_{+\dot u_r}\bar\lambda^A_{\dot a})
(D_{+\dot v_1}\cdots D_{+\dot v_s}\bar\lambda^B_{\dot b}).
\tag{1}
\]

An empty word is the identity; an empty product is one; an empty sum
is zero. The ordered output fields are
\(\Lambda_c^C(p),\Lambda_d^D(-p)\). The total source momentum is zero,
\(p^2\ne0\), and both barred and hatted components of \(p\) are retained.
The source embedding rows and original \(\exp(S/\hbar)\) convention
are those in [the first connection bubble](covariant_derivative_connection.md).

The formulas below give the complete one-loop order-\(g^2\)
**connection contribution** to this output block. They are obtained by
expanding the original source vertices before doing the loop integrals.
The separate ordinary derivative triangle must still be added to obtain
the whole ordinary source block. A complete physical charge also needs
the other output blocks and source Ward identities.

## 1. Exact original source-row identity

For the already fixed original sigma matrices,
\(\gamma_{b\dot u}=\sigma^R_{b\dot u}\bar\gamma_R\).
The tensors \(\epsilon^{bc}\) and \(\epsilon^{\dot a\dot u}\)
have the original Stage 25 convention \(\epsilon^{+-}=1\).
The two original sigma contractions in a barred source row give

\[
e_{\bar\lambda_{\dot a}}^T\gamma_{b\dot u}\gamma_{c\dot v}
=-4\epsilon^{\dot a\dot u}\epsilon^{bc}
e_{\bar\lambda_{\dot v}}^T,
\qquad
e_{\bar\lambda_{\dot a}}^T\gamma_{+\dot u}\gamma_{+\dot v}=0.
\tag{2}
\]

To obtain the first equality, the two sigma contractions use the original
kinetic identity \(C_d\gamma_R=(C_d\gamma_R)^T\). Their coefficients
are \(2i\epsilon^{\dot a\dot u}\) on the first undotted endpoint
and \(2i\epsilon^{bc}\) on the second; multiplication gives the
displayed \(-4\). The second equality uses \(\epsilon^{++}=0\).
This is an identity of the actual source row. Neither output spinor
is contracted with a chosen state.

The full Gaussian moment in
[the independent integral calculation](connection_bubble_moments.md)
contains a shifted-mean term and a covariance between one derivative
momentum and the open slash. The covariance ends on
\(e_{\bar\lambda_{\dot a}}^T\gamma_{+\dot u}\gamma_{+\dot v}\)
and therefore vanishes by (2), after the exact integration. The mean
contains \(\slashed p=\bar\gamma^N\bar p_N+\hat\gamma^N\hat p_N\);
its hatted part is nonzero and remains in every result below.

## 2. All source endpoints and momentum signs

The position \(j\) below is counted from the left of the relevant
ordered word. Exactly one covariant derivative is replaced by its
original connection vertex. All derivatives preceding it act on the
entire connection/fermion product; all derivatives following it act
on that fermion. In the direct output assignment, route the internal
fermion momentum as \(k\), the vector as \(p-k\), and the untouched
source fermion as \(-p\).

| Connection word | Internal source fermion | Derivatives acting on internal \(k\) | Derivatives acting on external \(p\), after signs | Derivative sign |
|---|---|---|---|---|
| First, position \(j\) | First | \(\dot u_{j+1},\ldots,\dot u_r\) | \(\dot u_1,\ldots,\dot u_{j-1};\dot v_1,\ldots,\dot v_s\) | \((-1)^s\) |
| First, position \(j\) | Second | \(\dot u_1,\ldots,\dot u_{j-1};\dot v_1,\ldots,\dot v_s\) | \(\dot u_{j+1},\ldots,\dot u_r\) | \((-1)^{r-1}\) |
| Second, position \(j\) | First | \(\dot u_1,\ldots,\dot u_r;\dot v_1,\ldots,\dot v_{j-1}\) | \(\dot v_{j+1},\ldots,\dot v_s\) | \((-1)^{s-1}\) |
| Second, position \(j\) | Second | \(\dot v_{j+1},\ldots,\dot v_s\) | \(\dot u_1,\ldots,\dot u_r;\dot v_1,\ldots,\dot v_{j-1}\) | \((-1)^r\) |

For the first and fourth rows, the combined connection/fermion momentum
is \((p-k)+k=p\). For the second and third it is
\((p-k)-p=-k\). This difference accounts for the different Gamma
arguments below. In particular, the derivatives preceding a connection
cannot always be assigned the external momentum.

There are \(r+s-1\) ordinary source derivatives in each row. Their
Fourier factors multiply the independently checked original Wick phase
to \(+i^{r+s}\) for the first connection word and
\(-i^{r+s}\) for the second. Full output exchange contributes
\((-1)^{r+s+1}\): one minus sign is fermionic, and
\((-1)^{r+s}\) comes from changing the signs of all external momentum
factors, including the open slash. Every exchanged colour and spinor
term is displayed separately below.

For arbitrary word length, the loop tensors are defined by first giving
the two denominators independent complex powers in a convergence
domain, performing the Gaussian and beta integrals, and meromorphically
continuing those powers to one. This avoids assuming a common absolute
convergence strip for the original ultraviolet integrals at large rank.
No auxiliary mass or momentum rearrangement changes their finite part.

## 3. Complete meromorphic connection contribution

The connection in the first ordered word contributes

'''
    text = start + displayed_result('exact', 'left', 3)
    text += '\nThe connection in the second ordered word contributes\n\n' + displayed_result('exact', 'right', 4)
    text += r'''
Equations (3) and (4) are to be added. All their spinor rows, colour
tensors, derivative positions and continued external momenta are kept.
There is no replacement of a partial derivative in an older loop result.

## 4. Complete strict pole

The pole from the connection in the first word is

'''
    text += displayed_result('pole', 'left', 5)
    text += '\nThe pole from the connection in the second word is\n\n' + displayed_result('pole', 'right', 6)
    text += r'''
Their sum is a polynomial of degree \(r+s\) in the full external
momentum. The strict source counterterm is the negative of that sum.
The original bubble has no proper ultraviolet subgraph for any finite
word, so no lower forest is omitted.

## 5. Complete finite part after strict subtraction

After subtracting (5), the finite contribution from the first word is

'''
    text += displayed_result('finite', 'left', 7)
    text += '\nAfter subtracting (6), the finite contribution from the second word is\n\n' + displayed_result('finite', 'right', 8)
    text += r'''
The finite sums in (7) and (8) include the finite contribution obtained
when the \(-\epsilon\) in the Gaussian shifted mean multiplies its
pole. This term is already present in the upper limit of the second
finite sum; no additional rational term is left implicit.

## 6. Terms with two connections and verification

At the same order \(g^2\), two connections in the original source and
no action vertex leave one vector tadpole when the two gauginos are the
specified external fields. These source terms are retained. Their exact
Feynman-gauge vector numerator is

\[
\sum_R\sigma^R_{+\dot u}\sigma_{R,+\dot v}=0.
\tag{9}
\]

Derivatives on either connection add momentum polynomials and do not
alter this zero. Independently, the associated polynomial-weighted
massless one-propagator tadpoles vanish in dimensional regularization.
Thus (3) and (4) exhaust the connection contribution to this output
block at the stated loop and coupling order.

For \(r=s=0\), both sums are empty. For \((r,s)=(1,0)\) and
\((0,1)\), their Gamma coefficients reduce exactly to the first
connection bubble, their pole is its coefficient
\(1/(2\epsilon)\), and their finite coefficient is
\(1-\tfrac12\log(p^2/\mu^2)\), in units of \(1/(16\pi^2)\).
The two-derivative commutator independently tests the vector momentum
\(p-k\): the exact ratio of its mean to the scalar bubble is
\((1-\epsilon)/[2(3-2\epsilon)]\), with pole residue \(1/6\)
and finite coefficient \(5/18-\log(p^2/\mu^2)/6\).

The certificate integrates every term of the original ordered Leibniz
expansion separately before comparing with (3) and (4). For all word
pairs with each length from zero through four this gives 200 endpoint
integrations, 800 original action-orientation/output-exchange phase
checks, and 996 retained two-connection source terms. The general
dotted identity (2) is checked in 128 full row arrays with one and three
hatted directions and two original source states. The hatted mean rows
are independently verified to be nonzero.

The thirteen exact-rank Gamma controls agree with the independent
full-tensor integral packet. For nine total derivative lengths, the
connection terms also cancel separately for each open source row when
the original Leibniz sum forms a total derivative of the invariant
adjoint pair. That cancellation is a check, not a replacement of the
uncontracted colour result.

```bash
python stage32/covariant_derivative_connection_words.py --check
```

The proof is the original ordered Leibniz identity, the all-length
Gaussian/beta calculation, and the exact dotted source identity (2).
The finite-length controls verify the implementation; they are not an
extrapolation to all words. Higher-loop connection graphs, their
selfenergy/vertex/source forests, the other output fields, and the
physical quantum-charge Ward assembly remain separate calculations.
'''
    return text


def certificate():
    identity = source_row_identity()
    coefficients = mean_coefficients()
    replay = ordered_word_replay()
    print('PASS all ordered-word source endpoints and original source-row Clifford identity', flush=True)
    singlet = singlet_total_derivative_control()
    print('PASS source/output exchanges and invariant-source total-derivative controls', flush=True)
    return {'schema': 'stage32-original-covariant-derivative-connection-words-v1', 'all_checks_passed': True,
            'source_row_identity': identity, 'exact_coefficients': coefficients,
            'original_ordered_word_replay': replay, 'singlet_total_derivative_controls': singlet,
            'full_external_momentum_and_spinor_outputs': True,
            'all_length_proof': 'Original ordered Leibniz expansion fixes each connection position and both endpoint momenta. The independently integrated all-rank Gaussian tensor has only a mean and one covariance. The latter vanishes by the original dotted source identity with epsilon^{++}=0. All remaining Gamma and finite coefficients are printed explicitly for each endpoint in the accompanying document.',
            'scope': 'Complete one-loop order-g^2 connection contribution to two open Majorana outputs of every finite ordered covariant derivative pair at zero total source momentum, in the original massless Feynman-gauge action. Ordinary derivative triangles, other output blocks, higher-loop connection forests and full physical charges are not inferred.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    data = certificate()
    encoded = json.dumps(data, indent=2, sort_keys=True) + '\n'
    destination = Path(__file__).with_suffix('.json')
    if args.check:
        assert destination.read_text() == encoded, 'Ordered connection-word certificate changed'
    else:
        destination.write_text(encoded)
    note = Path(__file__).with_suffix('.md')
    if args.check:
        assert note.read_text() == document(), 'Ordered connection-word document changed'
    else:
        note.write_text(document())
    print(json.dumps({'all_checks_passed': True,
                      'exact_endpoint_integrations': data['original_ordered_word_replay']['literal_tree_to_integrated_endpoint_checks'],
                      'original_attachment_phase_checks': data['original_ordered_word_replay']['literal_action_orientation_and_exchange_phase_checks'],
                      'two_connection_source_terms_retained': data['original_ordered_word_replay']['original_two_connection_terms_retained']}), flush=True)


if __name__ == '__main__':
    main()
