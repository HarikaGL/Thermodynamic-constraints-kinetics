"""find_loops.py -- list every loop of a reaction network from its stoichiometric matrix.

Supporting Information for "Detailed Balance, Wegscheider Loops and Haldane Relations:
How Thermodynamics Constrains Rate Constants" (J. Chem. Educ.), Section S2.

What it does
    A loop is a set of reaction multiples nu (one entry per reaction) with N @ nu = 0:
    running reaction j nu_j times returns every species to where it started.
    For any stoichiometric matrix N (rows = species, columns = reactions) the script
      1. computes rank(N) and the number of independent loops, n_reactions - rank(N);
      2. lists ALL elementary loops, i.e. null vectors whose set of reactions cannot be
         made smaller.  Every loop of the network is a sum of elementary loops;
      3. picks an independent set from that list and writes each remaining (dependent)
         loop as a combination of the independent ones;
      4. prints the Wegscheider condition of each loop, prod_j K_j^nu_j = 1.

    Two optional lists of species change which rows are used to find the loops:
      cofactors : species absorbed into apparent constants (ATP, ADP, Pi, H2O, ...).
                  A loop that exchanges them is a driven loop: prod_j K'_j^nu_j equals the
                  apparent equilibrium constant of its net cofactor reaction (for one ATP
                  hydrolysed this is Gamma = exp(-dG_ATP/RT), main text, Section 4), not 1.
      fixed     : pools held at constant concentration (blood glucose, a pathway end
                  product).  A null vector that converts one fixed pool into another is a
                  PATHWAY through the network, not a loop, and carries no Wegscheider
                  condition.

Method
    A set S of reactions carries an elementary loop exactly when rank(N[:, S]) = |S| - 1
    and the single null vector of N[:, S] has no zero entry.  All subsets of up to
    rank(N) + 1 reactions are tested (a fast floating-point rank screen, confirmed in exact
    rational arithmetic with sympy), so the loops come out as small integers.  The search is exhaustive and meant for textbook-size
    networks (up to about 20 reactions); genome-scale networks need specialised algorithms.

Usage
    python loop_examples.py         # runs the examples of the article
    from find_loops import find_loops, from_reactions
    N, species = from_reactions(["A -> B", "B -> C", "C -> A"])
    find_loops(N, species, ["r1", "r2", "r3"])

    Reactions are reversible; each is entered once, in the direction written, and a
    negative entry in a loop vector means that reaction runs backward around the loop.
    Requires Python 3.9+ and sympy (pip install sympy).  MATLAB twin: matlab/find_loops.m
"""
from itertools import combinations
from math import lcm, gcd
from functools import reduce
import re
import numpy as np
import sympy as sp


# ----------------------------------------------------------------------------- input
def from_reactions(reactions, species=None):
    """Build N from strings such as '2 A + B -> C'.  Returns (N as list of lists, species).
    Species are ordered by first appearance unless a list is given."""
    parsed, order = [], ([] if species is None else list(species))
    for rxn in reactions:
        left, right = re.split(r"\s*(?:<->|<=>|->|=)\s*", rxn.strip(), maxsplit=1)
        coeffs = {}
        for side, sign in ((left, -1), (right, +1)):
            for term in filter(None, (t.strip() for t in side.split(" + "))):
                m = re.match(r"^(\d+)\s+(.+)$", term)
                c, name = (int(m.group(1)), m.group(2).strip()) if m else (1, term)
                coeffs[name] = coeffs.get(name, 0) + sign * c
                if name not in order:
                    order.append(name)
        parsed.append(coeffs)
    return [[p.get(s, 0) for p in parsed] for s in order], order


# ----------------------------------------------------------------------------- core
def _integer_vector(v):
    """Scale a rational vector to coprime integers with the first nonzero entry positive."""
    v = [sp.Rational(x) for x in v]
    w = [int(x * reduce(lcm, [y.q for y in v], 1)) for x in v]
    g = reduce(gcd, [abs(x) for x in w if x])
    w = [x // g for x in w]
    return [-x for x in w] if next(x for x in w if x) < 0 else w


def elementary_loops(N):
    """All minimal-support null vectors of N (each up to sign) as integer lists, and rank(N)."""
    M = sp.Matrix(N)
    Mf = np.array(M.tolist(), dtype=float)    # fast floating-point pre-filter of the rank test
    n, r = M.shape[1], M.rank()
    loops = []
    for k in range(1, r + 2):                 # an elementary loop uses at most rank + 1 reactions
        for S in combinations(range(n), k):
            sub_f = Mf[:, list(S)]
            if np.linalg.matrix_rank(sub_f) != k - 1:
                continue
            v_f = np.linalg.svd(sub_f)[2][-1]  # numerical null vector: skip if it has a zero entry
            if np.min(np.abs(v_f)) < 1e-9 * np.max(np.abs(v_f)):
                continue
            sub = M[:, list(S)]
            if sub.rank() != k - 1:           # confirm in exact arithmetic
                continue
            ns = sub.nullspace()[0]
            if any(x == 0 for x in ns):       # a smaller loop is hiding inside S
                continue
            v = [0] * n
            for j, x in zip(S, _integer_vector(list(ns))):
                v[j] = x
            loops.append(v)
    return loops, r


def independent_set(loops, n_independent):
    """Greedy choice: shortest loops first, keep a loop if it raises the rank.  Returns the
    indices of the chosen loops and, for every other loop, its coefficients on them."""
    order = sorted(range(len(loops)), key=lambda i: (sum(x != 0 for x in loops[i]), i))
    basis = []
    for i in order:
        if len(basis) == n_independent:
            break
        if sp.Matrix([loops[t] for t in basis + [i]]).rank() == len(basis) + 1:
            basis.append(i)
    dependent = {}
    if basis:
        B = sp.Matrix([loops[i] for i in basis]).T
        for i in range(len(loops)):
            if i not in basis:
                dependent[i] = list((B.T * B).LUsolve(B.T * sp.Matrix(loops[i])))
    return basis, dependent


# ----------------------------------------------------------------------------- output
def _product(v, names, prime=""):
    """'K_a K_b = K_c' style: positive exponents left, negative right."""
    def term(j, p):
        return f"K{prime}_{names[j]}" + (f"^{p}" if p != 1 else "")
    left = [term(j, x) for j, x in enumerate(v) if x > 0]
    right = [term(j, -x) for j, x in enumerate(v) if x < 0]
    return " ".join(left) or "1", " ".join(right) or "1"


def _route(v, names):
    out = ""
    for j, x in enumerate(v):
        if x:
            mag = f"{abs(x)}*" if abs(x) != 1 else ""
            out += (" - " if x < 0 else (" + " if out else "")) + mag + names[j]
    return out.strip().lstrip("+ ")


def _net(change, names):
    def side(items):
        return " + ".join((f"{c} " if c != 1 else "") + s for s, c in items) or "nothing"
    left = [(names[i], -int(x)) for i, x in enumerate(change) if x < 0]
    right = [(names[i], int(x)) for i, x in enumerate(change) if x > 0]
    return f"{side(left)} -> {side(right)}"


def find_loops(N, species=None, reactions=None, title=None, cofactors=None, fixed=None,
               quiet=False):
    """Print and return every elementary loop of the network N.

    Returns a dict: rank, n_independent, loops (integer vectors), kind (one of 'closed loop',
    'driven loop', 'pathway' per vector), independent (indices) and dependent
    {index: coefficients on the independent loops}."""
    M = sp.Matrix(N)
    m, n = M.shape
    species = list(species or [f"S{i+1}" for i in range(m)])
    reactions = list(reactions or [f"r{j+1}" for j in range(n)])
    cof = [s for s in (cofactors or []) if s in species]
    fix = [s for s in (fixed or []) if s in species]
    ext = cof + fix
    int_rows = [i for i, s in enumerate(species) if s not in ext]
    Mi = M.extract(int_rows, list(range(n))) if int_rows else sp.zeros(1, n)
    vectors, r = elementary_loops(Mi.tolist())
    n_ind = n - r
    basis, dependent = independent_set(vectors, n_ind)

    kinds, nets = [], []
    for v in vectors:
        change = {s: (M[species.index(s), :] * sp.Matrix(v))[0] for s in ext}
        nets.append(change)
        if any(change[s] != 0 for s in fix):
            kinds.append("pathway")
        elif any(change[s] != 0 for s in cof):
            kinds.append("driven loop")
        else:
            kinds.append("closed loop")

    if not quiet:
        print("=" * 78)
        if title:
            print(title)
        print(f"species ({m}): {', '.join(species)}")
        if cof:
            print(f"cofactors absorbed into apparent constants: {', '.join(cof)}")
        if fix:
            print(f"pools held fixed: {', '.join(fix)}")
        print(f"reactions ({n}): {', '.join(reactions)}")
        used = "rows used" if ext else "N"
        print(f"rank({used}) = {r}  ->  independent null vectors = {n} - {r} = {n_ind}")
        n_loop = sum(k != "pathway" for k in kinds)
        print(f"elementary null vectors found: {len(vectors)}  "
              f"({n_loop} loop(s), {len(vectors) - n_loop} pathway(s))")
        if not vectors:
            print("  none: the network has no loop, so there is no Wegscheider condition")
        for i, v in enumerate(vectors):
            status = "independent" if i in basis else "dependent"
            print(f"  L{i+1:<3} nu = {v}   [{kinds[i]}, {status}]")
            print(f"        route: {_route(v, reactions)}")
            if kinds[i] == "closed loop":
                lhs, rhs = _product(v, reactions, "'" if ext else "")
                print(f"        Wegscheider: {lhs} = {rhs}")
            else:
                vec = [nets[i][s] for s in ext]
                lhs, rhs = _product(v, reactions, "'")
                ratio = lhs if rhs == "1" else f"({lhs})/({rhs})"
                print(f"        net exchange: {_net(vec, ext)}")
                if kinds[i] == "driven loop":
                    print(f"        condition: {ratio} = K'(net exchange) "
                          f"(Haldane relation of a catalytic route; Gamma of an ATP-driven loop)")
                else:
                    print("        converts one fixed pool into another: a pathway, "
                          "no Wegscheider condition")
        for i, c in dependent.items():
            combo = " + ".join(f"{sp.nsimplify(x)}*L{b+1}" for x, b in zip(c, basis) if x != 0)
            print(f"  L{i+1} = {combo.replace('+ -', '- ')}   (dependent)")
    return {"rank": r, "n_independent": n_ind, "loops": vectors, "kind": kinds,
            "independent": basis, "dependent": dependent}
