"""Point-group selection rules for the shear derivative of the polar triplet (theory draft, section 3).

Groups are lists of 3x3 Cartesian orthogonal matrices: ``O_H`` (48 operations, cubic parent at zero field) and
``C4V_Z`` (8 operations, cubic parent with a static field along z). A shear channel is a strain component ``"xy"``
or ``"xz"`` (engineering shear h = 2s; the derivative is per unit h). An operation R maps the strain unit matrix
E_a = e_i e_j^T + e_j e_i^T to R E_a R^T. Operations that map E_a to chi E_a with chi = +1 or -1 form the channel's
stabiliser; only these act on the channel alone, so the allowed form of the derivative block K_a satisfies
R K_a R^T = chi K_a for every stabiliser element. ``project`` returns the average of chi R K R^T over the stabiliser,
the orthogonal projection onto that allowed subspace.

For a polar (vector) triplet under C4v the allowed blocks are k66 [[0,1,0],[1,0,0],[0,0,0]] for xy and
k44 [[0,0,1],[0,0,0],[1,0,0]] for xz; the same forms hold under O_h, where the two channels are related by a
fourfold rotation about x. The forms apply to any triplet whose representation is the vector representation times a
one-dimensional character (T1u, T2u), because that character cancels in R K R^T.
"""

from itertools import permutations, product

import numpy as np

__all__ = [
    "O_H",
    "C4V_Z",
    "CHANNELS",
    "strain_unit",
    "stabiliser",
    "project",
    "allowed_form",
    "forbidden_fraction",
    "star",
]

CHANNELS = {"xy": (0, 1), "xz": (0, 2), "yz": (1, 2)}


def _signed_permutations():
    ops = []
    for perm in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            m = np.zeros((3, 3))
            for row, (col, sign) in enumerate(zip(perm, signs)):
                m[row, col] = sign
            ops.append(m)
    return ops


#: The 48 operations of O_h (all signed permutation matrices).
O_H = _signed_permutations()
#: The 8 operations of C4v with the fourfold axis along z: elements of O_h that leave the z axis and its sign fixed.
C4V_Z = [m for m in O_H if np.allclose(m @ np.array([0.0, 0.0, 1.0]), [0.0, 0.0, 1.0])]


def strain_unit(channel):
    """Symmetric unit matrix of engineering shear ``channel``: E_ij = E_ji = 1."""
    i, j = CHANNELS[channel]
    e = np.zeros((3, 3))
    e[i, j] = e[j, i] = 1.0
    return e


def stabiliser(group, channel):
    """Operations of ``group`` that map the strain of ``channel`` onto itself, with their sign chi."""
    e = strain_unit(channel)
    out = []
    for r in group:
        image = r @ e @ r.T
        if np.allclose(image, e):
            out.append((r, 1.0))
        elif np.allclose(image, -e):
            out.append((r, -1.0))
    return out


def project(block, group, channel):
    """Average of chi R K R^T over the stabiliser of ``channel`` in ``group``: the symmetry-allowed part of K."""
    block = np.asarray(block, dtype=float)
    if block.shape != (3, 3) or not np.allclose(block, block.T):
        raise ValueError("block must be a symmetric 3x3 matrix")
    ops = stabiliser(group, channel)
    return sum(chi * r @ block @ r.T for r, chi in ops) / len(ops)


def allowed_form(group, channel):
    """Orthonormal basis (list of symmetric 3x3 matrices, Frobenius norm) of the allowed subspace."""
    basis = []
    for i in range(3):
        for j in range(i, 3):
            e = np.zeros((3, 3))
            e[i, j] = e[j, i] = 1.0
            basis.append(e / np.linalg.norm(e))
    images = np.array([project(b, group, channel).ravel() for b in basis])
    u, s, vt = np.linalg.svd(images)
    rank = int(np.sum(s > 1e-10))
    return [v.reshape(3, 3) for v in vt[:rank]]


def forbidden_fraction(block, group, channel):
    """|K - P(K)| / |K| (Frobenius): the symmetry-forbidden remainder of a computed block."""
    block = np.asarray(block, dtype=float)
    return float(np.linalg.norm(block - project(block, group, channel)) / np.linalg.norm(block))


def star(q, ops):
    """Distinct images R q of a reduced wave vector under ``ops`` (list of matrices or (matrix, chi) pairs)."""
    out = []
    for op in ops:
        r = op[0] if isinstance(op, tuple) else op
        image = r @ np.asarray(q, dtype=float)
        if not any(np.allclose(image, other) for other in out):
            out.append(image)
    return out
