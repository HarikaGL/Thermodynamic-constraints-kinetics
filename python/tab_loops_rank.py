"""tab_loops_rank.py -- SI Section S2, Tables S1 and S2: loops of the square with a diagonal, and the rank of the
stoichiometric matrix, the number of independent loops (n_reactions - rank) and of conservation relations
(n_species - rank) for the example networks.  A basis of loops is read from rref(N) (sympy, exact arithmetic).
Every elementary loop and its Wegscheider condition: loop_examples.py.  MATLAB twin: matlab/tab_loops_rank.m"""
import numpy as np
import sympy as sp


def mat2str(M):
    """MATLAB-style text of a vector or matrix of integers: [1 1 0] or [1 1 0;0 0 1]."""
    M = np.atleast_2d(np.asarray(M))
    return '[' + ';'.join(' '.join(f'{x:g}' for x in row) for row in M) + ']'


# aconitase (main text Figure 7): rows C, A, I, E, E.C, E.Ac, E.Ai, E.I; columns R1-R7
A = np.array([[-1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1, 1], [0, 0, 0, 0, 1, 0, 0], [-1, 0, 0, 0, 1, 1, 1],
              [1, -1, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, -1, 0], [0, 0, 1, -1, 0, 0, -1], [0, 0, 0, 1, -1, 0, 0]])
nets = [('chain A <-> B <-> C', np.array([[-1, 0], [1, -1], [0, 1]])),
        ('triangle', np.array([[-1, 0, 1], [1, -1, 0], [0, 1, -1]])),
        ('square with a diagonal', np.array([[-1, 0, 0, 1, -1], [1, -1, 0, 0, 0], [0, 1, -1, 0, 1], [0, 0, 1, -1, 0]])),
        ('aconitase, enzyme forms only', A[3:8]),
        ('aconitase, all species', A)]
print('Table S2: rank and independent loops')
for name, N in nets:
    r = np.linalg.matrix_rank(N); n = N.shape[1]
    Rr, piv = sp.Matrix(N).rref()
    fr = [j for j in range(n) if j not in piv]
    Z = np.zeros((n, len(fr)))
    for k, j in enumerate(fr):
        Z[j, k] = 1
        for i, pcol in enumerate(piv):
            Z[pcol, k] = 0.0 - float(Rr[i, j])      # 0.0 - x avoids printing -0
    line = f'  {name:<30s} {N.shape[0]} x {n}  rank {r}  loops {n - r}  conservation relations {N.shape[0] - r}'
    if fr:
        line += f'   loop basis: {mat2str(Z.T)}'
    print(line)
S = nets[2][1]
L = np.array([[1, 1, 0, 0, -1], [0, 0, 1, 1, 1], [1, 1, 1, 1, 0]])
print('\nTable S1: loops of the square with a diagonal (columns r1..r5)')
for row in L:
    print(f'  {mat2str(row)}   N*nu = {mat2str(S @ row)}')
print(f'  outer loop = loop 1 + loop 2: {int(np.array_equal(L[2], L[0] + L[1]))}')
