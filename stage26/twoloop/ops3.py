"""tr(f f f) insertions for the two-loop run: O = f^A f^B f^E, E_O = E_f f f + f E_f f + f f E_f (f even)."""
import bmhv as B
import model as MD


def fff():
    f = MD.f_part
    O = MD.product(MD.product(f("A"), f("B"), "x").terms, f("E"), "O")
    Es = []
    for pos in range(3):
        L = [MD.E_f(c) if i == pos else f(c) for i, c in enumerate("ABE")]
        Es += MD.product(MD.product(L[0], L[1], "x").terms, L[2], "y").terms
    return B.Vertex("E_fff", Es, 0), O
