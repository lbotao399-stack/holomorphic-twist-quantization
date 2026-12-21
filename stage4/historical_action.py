"""Coefficients of the action in Stages 1, 4 and 7, for Stages 12 and 21.

This module has no access to a numerical momentum, bracket or linear solver.
The separate audit in Stage 51 expands the uncollected action on fields.
"""
from collections import defaultdict
from fractions import Fraction as Fr
from sym import II, SIG, SIGB, gq


def potential(flavours, barred):
    # Cyclic words in the two potentials before taking either variation.
    if flavours == 1:
        words = {(1, 1, 1): Fr(1, 3)}
    elif flavours == 3:
        words = {(1, 2, 3): 1, (1, 3, 2): -1}
    else:
        raise ValueError(flavours)
    phi, psi, aux = ("phib", "psib", "Fb") if barred else ("phi", "psi", "F")

    def term(a, b, c, word):
        label = (a, b, c)
        if flavours == 1:
            return " ".join(label)
        return ("Wb: " if barred else "W: ") + " ".join(x + str(i) for x, i in zip(label, word))

    out = defaultdict(lambda: gq(0))
    for word, weight in words.items():
        for j in range(len(word)):
            rotated = word[j:] + word[:j]
            # F dW and (1/2) eps psi psi d^2 W. The two ordered
            # differentiations have equal signs after exchanging the two odd legs.
            out[term(aux, phi, phi, rotated)] += weight
            out[term(phi, psi, psi, rotated)] += Fr(1, 2) * (weight + weight)
    return dict(out)


def coefficients(flavours):
    # D = d + ad V, curvature = f + [V,V]. Input kinetic terms are those
    # of Stage 1, with i eps sigmabar already inside both fermion tensors.
    vector = {"f[V,V]": gq(2 * Fr(1, 4)), "lamb[V,lam]": gq(1)}
    matter = {k: gq(1) for k in ("dphib [V,phi]", "[V,phib] dphi", "psib sigb [V,psi]")}
    for fields, out in [(("V", "lam", "lamb", "D"), vector),
                        (("phi", "psi", "F", "phib", "psib", "Fb"), matter)]:
        for x in fields:
            space = "" if out is vector else " "
            out[f"{x}+{space}[{x},c]"] = gq(1)
    vector["c+cc"] = gq(Fr(1, 2) * 2)
    vector["lam+ sig xi [V,V]"] = -II
    vector["D+ xi sig [V,lamb]"] = II
    matter["psib+ (sigb xi) [V,phib]"] = II
    matter["Fb+ (sigb xi) eps [V,psib]"] = -II
    # Auxiliary completion of the covariant matter kinetic action.
    matter["Fb+ [xi lam, phib]"] = matter["Fb+ (sigb xi) eps [V,psib]"]
    matter["phib [lam,psi]"] = -matter["Fb+ [xi lam, phib]"]
    matter["D [phib,phi]"] = -matter["phib [lam,psi]"]
    # The barred Yukawa term cancels the connection term in the fermion
    # kinetic variation. Compute the Pauli contraction rather than assuming 2.
    fierz = sum((SIG[mu][0][0] * SIGB[mu][0][0] for mu in range(4)), gq(0))
    matter["phi [lamb,psib]"] = -II * fierz
    return dict(gauge=vector, matter=matter, chiral=potential(flavours, False),
                antichiral=potential(flavours, True))
