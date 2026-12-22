"""Shear selection rules of the polar triplet under C4v (field along z) and O_h (zero field)."""

import numpy as np
import pytest

from efshear.symmetry import (C4V_Z, O_H, allowed_form, forbidden_fraction, project, stabiliser, star,
                              strain_unit)

RNG = np.random.default_rng(20261222)
XY = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], float)
XZ = np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], float)
MIRROR_X = np.diag([-1.0, 1.0, 1.0])


def random_symmetric():
    a = RNG.normal(size=(3, 3))
    return a + a.T


def test_group_orders_and_closure():
    assert len(O_H) == 48 and len(C4V_Z) == 8
    for group in (O_H, C4V_Z):
        for a in group:
            assert any(np.allclose(a @ b, c) for b in group for c in group)
            assert np.allclose(a @ a.T, np.eye(3))
    assert not any(np.allclose(m, -np.eye(3)) for m in C4V_Z)  # no inversion under bias


def test_stabiliser_sizes():
    assert len(stabiliser(C4V_Z, "xy")) == 8
    assert len(stabiliser(C4V_Z, "xz")) == 4
    assert len(stabiliser(O_H, "xy")) == 16 and len(stabiliser(O_H, "xz")) == 16


@pytest.mark.parametrize("group", [C4V_Z, O_H], ids=["C4v", "Oh"])
@pytest.mark.parametrize("channel, form", [("xy", XY), ("xz", XZ)])
def test_allowed_blocks_have_one_parameter(group, channel, form):
    basis = allowed_form(group, channel)
    assert len(basis) == 1
    assert np.allclose(np.abs(basis[0]), form / np.sqrt(2))
    for _ in range(20):
        p = project(random_symmetric(), group, channel)
        k = p[np.nonzero(form)][0]
        assert np.allclose(p, k * form)


@pytest.mark.parametrize("group", [C4V_Z, O_H], ids=["C4v", "Oh"])
def test_projection_is_idempotent(group):
    for channel in ("xy", "xz"):
        k = random_symmetric()
        p = project(k, group, channel)
        assert np.allclose(project(p, group, channel), p)
        assert np.isclose(np.sum((k - p) * p), 0.0)


def test_xy_splits_perpendicular_pair_and_leaves_singlet():
    """Field along z: omega_perp (x, y) doubly degenerate, omega_par (z) split off. Slopes of the eigenvalues."""
    d0 = np.diag([1.0, 1.0, 1.7])
    k66 = 0.3
    k = project(random_symmetric(), C4V_Z, "xy")
    k *= k66 / k[0, 1]
    h = 1e-6
    # one-sided: sorted eigenvalues of a degenerate pair cannot be differenced centrally
    lam = (np.linalg.eigvalsh(d0 + h * k) - np.linalg.eigvalsh(d0)) / h
    assert np.allclose(np.sort(lam[:2]), [-k66, k66], atol=1e-6)  # perpendicular pair split by +-k66
    assert abs(lam[2]) < 1e-6  # field-parallel singlet: zero slope


def test_xz_has_no_diagonal_element_on_split_triplet():
    d0 = np.diag([1.0, 1.0, 1.7])
    k = project(random_symmetric(), C4V_Z, "xz")
    assert np.allclose(np.diag(k), 0.0)
    h = 1e-6
    lam = (np.linalg.eigvalsh(d0 + h * k) - np.linalg.eigvalsh(d0)) / h
    assert np.allclose(lam, 0.0, atol=1e-5)  # no first-order diagonal shift; k44 couples perp and parallel


def test_cubic_control_xy_and_xz_equivalent():
    """Under O_h a fourfold rotation about x maps y to z and the xy block onto the xz block."""
    rot = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]], float)
    assert any(np.allclose(rot, m) for m in O_H)
    assert np.allclose(rot @ strain_unit("xy") @ rot.T, strain_unit("xz"))
    for _ in range(10):
        k = random_symmetric()
        assert np.allclose(project(rot @ k @ rot.T, O_H, "xz"), rot @ project(k, O_H, "xy") @ rot.T)
    # Under C4v the fourfold rotation about x is not a symmetry: the two channels are independent.
    assert not any(np.allclose(rot, m) for m in C4V_Z)


def test_mirror_reverses_both_shears():
    for channel in ("xy", "xz"):
        assert np.allclose(MIRROR_X @ strain_unit(channel) @ MIRROR_X.T, -strain_unit(channel))
        assert any(np.allclose(r, MIRROR_X) and c == -1.0 for r, c in stabiliser(C4V_Z, channel))


@pytest.mark.parametrize("channel", ["xy", "xz"])
def test_zero_signed_average_and_energy_projection_on_complete_star(channel):
    """Model: D(Rq) = R D(q) R^T and K_a(Rq) = chi R K_a(q) R^T on the stabiliser. On the complete star the signed
    sum of L = e^T K e and the energy-weighted sum (weights depend on omega only) vanish, while sum L^2 does not."""
    ops = stabiliser(C4V_Z, channel)
    q = np.array([0.13, 0.29, 0.07])
    d_q = random_symmetric() + 6 * np.eye(3)
    k_q = random_symmetric()
    signed, weighted, squared = 0.0, 0.0, 0.0
    images = star(q, ops)
    assert any(np.allclose(r @ q, MIRROR_X @ q) for r, _ in ops)
    for image in images:
        r, chi = next((r, chi) for r, chi in ops if np.allclose(r @ q, image))
        d = r @ d_q @ r.T
        k = chi * r @ k_q @ r.T
        w2, e = np.linalg.eigh(d)
        lam = np.einsum("im,ij,jm->m", e, k, e)
        weight = 1.0 / w2  # any function of omega
        signed += lam.sum()
        weighted += np.sum(weight * lam)
        squared += np.sum(lam**2)
    assert abs(signed) < 1e-10 and abs(weighted) < 1e-10
    assert squared > 1e-3


def test_forbidden_fraction():
    k = 0.5 * XY
    assert forbidden_fraction(k, O_H, "xy") == 0.0
    noisy = k + 0.01 * np.diag([1.0, -1.0, 0.0])
    assert np.isclose(forbidden_fraction(noisy, O_H, "xy"), np.linalg.norm(noisy - k) / np.linalg.norm(noisy))
    with pytest.raises(ValueError):
        project(np.arange(9.0).reshape(3, 3), O_H, "xy")


def test_tetragonal_domain_groups():
    from efshear.symmetry import C2V_CX_EZ, C4V_Z, allowed_form, field_group, strain_unit
    assert len(field_group(c_axis=2)) == 8 and len(C2V_CX_EZ) == 4
    assert all(any(np.allclose(m, n) for n in C4V_Z) for m in field_group(c_axis=2))
    for channel in ("xy", "xz", "yz"):
        basis = allowed_form(C2V_CX_EZ, channel)
        assert len(basis) == 1  # one independent element per channel, the same off-diagonal form as in C4v
        assert np.allclose(np.abs(basis[0]) * np.sqrt(2), strain_unit(channel))


def test_c2v_does_not_relate_xz_and_yz():
    from efshear.symmetry import C2V_CX_EZ, C4V_Z, strain_unit

    def relates(group):
        e_xz, e_yz = strain_unit("xz"), strain_unit("yz")
        return any(np.allclose(np.abs(r @ e_xz @ r.T), e_yz) for r in group)
    assert relates(C4V_Z) and not relates(C2V_CX_EZ)
