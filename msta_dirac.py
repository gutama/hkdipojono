"""
msta_dirac.py — relativistic eigenproblems in the multiparticle spacetime
                algebra, on top of msta_bridge
==========================================================================

Conceptual layer
----------------
Algebra/signature : the same real Cl(n, 3n) built by `msta_bridge`, but used
                    with its full spacetime content rather than only the
                    relative (Pauli) subalgebra.  `msta_bridge` maps n qubits
                    onto the correlated ideal spanned by products of
                    PAULI-EVEN (quaternion) elements {1, i^a sigma^a_k}.  That
                    is the non-relativistic reduction.  The full even
                    subalgebra of each Cl(1,3) copy is 8-real = 4-complex
                    dimensional, so the DIRAC ideal

                        psi = psi^0 psi^1 ... psi^{n-1} E,   psi^a even in Cl(1,3)

                    carries 4^n complex dimensions: exactly n Dirac spinors.
Object/operator   : quantum operators act two-sidedly, gamma-hat^a_mu psi =
                    gamma^a_mu psi gamma^a_0, and the imaginary is right
                    multiplication by the correlated J of `msta_bridge`.
Domain meaning    : Hestenes' real-STA Dirac theory.  The observables are
                    multivectors built from psi rather than sandwiched
                    matrices: the current J = psi gamma_0 ~psi, the spin
                    vector s = psi gamma_3 ~psi.

The point of this module
------------------------
MSTA does NOT produce a new spectrum.  A free Dirac particle has eigenvalues
+/- sqrt(m^2 + p^2) in any formalism.  What MSTA changes is what the
EIGENVECTOR IS, and that is where the relativistic characteristics appear:

    eigenvalue            E = m cosh(alpha)          alpha = boost rapidity
    momentum         |p|   = m sinh(alpha)
    velocity           v   = tanh(alpha) = |p| / E
    eigenvector        psi = L = exp(alpha phat / 2) — the BOOST ROTOR itself
    degeneracy             = right multiplication L -> L R by a spatial
                             rotation rotor, i.e. spin
    sign of E              = which of the two gamma-hat_0 sectors psi sits in
                             (Pauli-even, or Pauli-even times sigma_3)

So the eigenvector of the Dirac Hamiltonian is not an abstract column of four
complex numbers: it is the Lorentz transformation that carries the particle's
rest frame to its momentum, and the eigenvalue is m cosh of that rotor's
rapidity.  Solving the eigenproblem and finding the boost are the same act.

Qubit cost.  One Dirac particle is 4 complex dimensions = 2 QUBITS, against
1 qubit for one Pauli spin.  The extra qubit is the particle/antiparticle
(upper/lower) index.  In the basis fixed below the free Dirac Hamiltonian is
exactly four Pauli words,

    H = alpha . p + beta m = p_x XX + p_y XY + p_z XZ + m ZI,

so a relativistic mode drops straight into the Cl(2n,C) kernel of
`ga_qc_operator_improved` with no new machinery.

Validation invariants (run `python msta_dirac.py`)
--------------------------------------------------
  * bivectors : B^2 classification, boost B^2=+1, spatial rotation B^2=-1,
                null B^2=0; every rotor satisfies R ~R = 1
  * ideal     : the Dirac ideal has real dimension 2^{2n+1} = 2 * 4^n
  * dictionary: gamma-hat_mu obey {gamma_mu, gamma_nu} = 2 eta_{mu nu}, and in
                the chosen basis beta = ZI and alpha_k = X (x) sigma_k, the
                standard Dirac representation
  * Dirac eq. : the STA momentum-space equation p psi = m psi gamma_0 holds for
                psi = L, and p^2 = m^2 follows from L ~L = 1 alone
  * spectrum  : H = alpha.p + beta m has eigenvalues +/- m cosh(alpha), each
                twofold; the boost rotor L is a + eigenvector and L sigma_3 a
                - eigenvector; L R stays an eigenvector for spatial rotors R
  * observabl.: J = psi gamma_0 ~psi = p/m is the 4-velocity, J^2 = rho^2, and
                the spin vector s = psi gamma_3 ~psi satisfies s . J = 0
                (Pauli-Lubanski orthogonality)
  * relativity: the non-relativistic QUBIT ideal of msta_bridge is NOT closed
                under boosts — boosting a spin state mixes in lower (negative
                energy) components — while the Dirac ideal is closed under
                independent Lorentz rotors on every particle
  * two-body  : two free Dirac particles are 4 qubits; the spectrum is
                +/- E_1 +/- E_2 and the correlator is preserved

Transfer note
-------------
Preserved  : the exact Dirac spectrum and the exact Dirac representation; the
             eigenvectors agree with dense linear algebra to floating point.
Approximate: nothing here is approximate; every claim is checked.
Not implied: (i) no new eigenvalues.  The geometry is a reinterpretation of a
             known spectrum, not a new prediction.
             (ii) the free two-particle result is a KINEMATIC statement.  A
             genuinely interacting relativistic two-body equation with one
             common time is a hard open problem (the no-interaction theorem);
             nothing here addresses it.
             (iii) the correlator E is built from sigma^a_3 and therefore
             refers to a frame.  Left rotor action preserves the ideal, but E
             is not a Lorentz scalar and should not be read as one.
"""

from __future__ import annotations

import math

from msta_bridge import (
    MSTA,
    TOL,
    correlator,
    gamma,
    pseudoscalar,
    shared_J,
    sigma,
)

# ----------------------------------------------------------------------
# 1. Bivector classification and rotors
# ----------------------------------------------------------------------


def classify_bivector(B: MSTA, tol: float = 1e-9) -> str:
    """'hyperbolic' (B^2>0, boost), 'elliptic' (B^2<0, rotation), 'null'.

    Exponentiating without branching on B^2 is the standard way to get a
    silently wrong rotor, so every rotor built below goes through here.
    """
    if not B.is_close(B.grade(2), tol):
        raise ValueError("argument is not a pure bivector")
    sq = B * B
    if not sq.is_close(MSTA.scalar(B.n, sq.scalar_part()), tol):
        raise ValueError("bivector does not square to a scalar; not simple")
    val = sq.scalar_part()
    if val > tol:
        return "hyperbolic"
    if val < -tol:
        return "elliptic"
    return "null"


def rotor(B: MSTA, theta: float, tol: float = 1e-9) -> MSTA:
    """exp(theta B / 2) for a simple bivector, branching on B^2."""
    kind = classify_bivector(B, tol)
    one = MSTA.scalar(B.n, 1.0)
    scale = math.sqrt(abs((B * B).scalar_part())) or 1.0
    Bhat = B / scale
    t = theta * scale
    if kind == "hyperbolic":
        return math.cosh(t / 2) * one + math.sinh(t / 2) * Bhat
    if kind == "elliptic":
        return math.cos(t / 2) * one + math.sin(t / 2) * Bhat
    return one + (theta / 2) * B


def relative_vector(n: int, a: int, components) -> MSTA:
    """v = v^k sigma^a_k, a relative (spatial) vector in particle a's frame."""
    out = MSTA(n)
    for k in range(3):
        out = out + float(components[k]) * sigma(n, a, k + 1)
    return out


def boost(n: int, a: int, direction, rapidity: float) -> MSTA:
    """Boost rotor exp(rapidity * dhat / 2); dhat is a unit relative vector,
    so dhat^2 = +1 and the rotor is hyperbolic."""
    norm = math.sqrt(sum(float(c) ** 2 for c in direction))
    if norm < TOL:
        raise ValueError("boost direction must be nonzero")
    dhat = relative_vector(n, a, [float(c) / norm for c in direction])
    return rotor(dhat, rapidity)


def spatial_rotation(n: int, a: int, axis, angle: float) -> MSTA:
    """Rotation rotor about a spatial axis; the generator I^a (axis . sigma^a)
    squares to -1, so the rotor is elliptic."""
    norm = math.sqrt(sum(float(c) ** 2 for c in axis))
    if norm < TOL:
        raise ValueError("rotation axis must be nonzero")
    ahat = relative_vector(n, a, [float(c) / norm for c in axis])
    return rotor(-1.0 * (pseudoscalar(n, a) * ahat), angle)


def four_vector(n: int, a: int, components) -> MSTA:
    """p = p^mu gamma^a_mu from contravariant components (p^0, p^1, p^2, p^3)."""
    out = MSTA(n)
    for mu in range(4):
        out = out + float(components[mu]) * gamma(n, a, mu)
    return out


def minkowski_square(v: MSTA) -> float:
    """v^2 for a vector; positive is timelike in this (+,-,-,-) signature."""
    return (v * v).scalar_part()


# ----------------------------------------------------------------------
# 2. The Dirac ideal: n particles = 2n qubits
# ----------------------------------------------------------------------
# Per particle the even subalgebra of Cl(1,3) is 4-complex dimensional.  The
# basis below is ordered so that particle a supplies two qubits,
#   qubit 2a   = Dirac index   (upper = gamma-hat_0 eigenvalue +1, lower = -1)
#   qubit 2a+1 = spin index
# giving beta = ZI and alpha_k = X (x) sigma_k, the standard Dirac
# representation.  Qubit 0 is the leftmost/most significant index, matching
# ga_qc_operator_improved.


def _particle_basis(n: int, a: int) -> list[MSTA]:
    """(upper spin-up, upper spin-down, lower spin-up, lower spin-down)."""
    one = MSTA.scalar(n, 1.0)
    I = pseudoscalar(n, a)
    s2, s3 = sigma(n, a, 2), sigma(n, a, 3)
    return [one, -1.0 * (I * s2), s3, -1.0 * (I * s2 * s3)]


def dirac_basis_spinor(n: int, index: int) -> MSTA:
    """Basis element of the Dirac ideal; `index` runs over 4^n, particle 0
    supplying the most significant base-4 digit."""
    if not (0 <= index < 4 ** n):
        raise ValueError(f"index out of range for n={n}: {index}")
    psi = MSTA.scalar(n, 1.0)
    for a in range(n):
        digit = (index // (4 ** (n - 1 - a))) % 4
        psi = psi * _particle_basis(n, a)[digit]
    return psi * correlator(n)


def dirac_ideal_basis(n: int) -> list[MSTA]:
    """Real basis {psi_k, psi_k J} of the Dirac ideal, 2 * 4^n elements."""
    J = shared_J(n)
    out = []
    for index in range(4 ** n):
        psi = dirac_basis_spinor(n, index)
        out.append(psi)
        out.append(psi * J)
    return out


def _dirac_matrix(n: int):
    import numpy as np
    basis = dirac_ideal_basis(n)
    masks = sorted({m for b in basis for m in b.terms})
    row_of = {m: r for r, m in enumerate(masks)}
    M = np.zeros((len(masks), len(basis)))
    for c, b in enumerate(basis):
        for m, v in b.terms.items():
            M[row_of[m], c] = v
    return M, row_of


def to_spinor(psi: MSTA):
    """Complex 4^n-component Dirac spinor of an element of the Dirac ideal."""
    import numpy as np
    M, row_of = _dirac_matrix(psi.n)
    rhs = np.zeros(M.shape[0])
    for m, v in psi.terms.items():
        if m not in row_of:
            raise ValueError(f"element has support outside the Dirac ideal: {m:#x}")
        rhs[row_of[m]] = v
    coeffs, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    if np.linalg.norm(M @ coeffs - rhs) > 1e-9:
        raise ValueError("element is not in the Dirac ideal")
    return coeffs[0::2] + 1j * coeffs[1::2]


def from_spinor(n: int, components) -> MSTA:
    """Inverse of `to_spinor`."""
    import numpy as np
    comp = np.asarray(components, dtype=complex).reshape(-1)
    if comp.shape[0] != 4 ** n:
        raise ValueError(f"expected {4 ** n} components, got {comp.shape[0]}")
    J = shared_J(n)
    out = MSTA(n)
    for index, c in enumerate(comp):
        psi = dirac_basis_spinor(n, index)
        out = out + (float(c.real) * psi) + (float(c.imag) * (psi * J))
    return out


def in_dirac_ideal(psi: MSTA, tol: float = 1e-9) -> bool:
    try:
        to_spinor(psi)
        return True
    except ValueError:
        return False


def gamma_hat_matrix(n: int, a: int, mu: int):
    """Dense matrix of the operator psi -> gamma^a_mu psi gamma^a_0."""
    import numpy as np
    g_mu, g_0 = gamma(n, a, mu), gamma(n, a, 0)
    dim = 4 ** n
    cols = []
    for j in range(dim):
        e = np.zeros(dim, dtype=complex)
        e[j] = 1.0
        cols.append(to_spinor(g_mu * from_spinor(n, e) * g_0))
    return np.array(cols).T


# ----------------------------------------------------------------------
# 3. The free Dirac particle
# ----------------------------------------------------------------------


def dirac_hamiltonian(mass: float, momentum, n_particles: int = 1, particle: int = 0):
    """H = alpha . p + beta m for one mode, as a sparse Pauli-word operator of
    ga_qc_operator_improved on 2 * n_particles qubits.

    Four Pauli words: p_x XX + p_y XY + p_z XZ + m ZI on the particle's pair.
    """
    import ga_qc_operator_improved as ga
    nq = 2 * n_particles
    if not (0 <= particle < n_particles):
        raise ValueError(f"particle index out of range: {particle}")
    d, s = 2 * particle, 2 * particle + 1

    def word(letter_d: str, letter_s: str) -> str:
        letters = ["I"] * nq
        letters[d], letters[s] = letter_d, letter_s
        return "".join(letters)

    H = float(mass) * ga.MV.word(nq, word("Z", "I"))
    for k, letter_s in enumerate("XYZ"):
        pk = float(momentum[k])
        if abs(pk) > TOL:
            H = H + pk * ga.MV.word(nq, word("X", letter_s))
    return H


def boost_eigenrotor(n: int, a: int, mass: float, momentum):
    """The rotor L with L gamma_0 ~L = p / m, plus the relativistic data.

    Returns (L, energy, rapidity, speed).  This is the eigenvector of the
    Dirac Hamiltonian for positive energy: solving the eigenproblem and
    finding the boost to the particle's rest frame are the same computation.
    """
    p2 = sum(float(c) ** 2 for c in momentum)
    pmag = math.sqrt(p2)
    energy = math.sqrt(float(mass) ** 2 + p2)
    rapidity = math.asinh(pmag / float(mass)) if float(mass) > 0 else math.inf
    direction = [1.0, 0.0, 0.0] if pmag < TOL else [float(c) / pmag for c in momentum]
    L = boost(n, a, direction, rapidity)
    speed = math.tanh(rapidity)
    return L, energy, rapidity, speed


def current(psi: MSTA, a: int = 0) -> MSTA:
    """Dirac current J = psi gamma^a_0 ~psi; for a unit rotor it is the
    4-velocity p/m."""
    return psi * gamma(psi.n, a, 0) * psi.reverse()


def spin_vector(psi: MSTA, a: int = 0) -> MSTA:
    """Spin vector s = psi gamma^a_3 ~psi, orthogonal to the current."""
    return psi * gamma(psi.n, a, 3) * psi.reverse()


# ----------------------------------------------------------------------
# 4. Verification suite
# ----------------------------------------------------------------------

def _check(name: str, ok: bool) -> bool:
    print(f"  [{'ok' if ok else 'FAIL'}] {name}")
    return ok


def run_verification() -> bool:
    import numpy as np
    import ga_qc_operator_improved as ga
    from msta_bridge import to_statevector as pauli_to_statevector
    from msta_bridge import from_statevector as pauli_from_statevector

    results = []
    one1 = MSTA.scalar(1, 1.0)

    print("Bivector classification and rotors")
    ok = classify_bivector(sigma(1, 0, 3)) == "hyperbolic"
    ok &= classify_bivector(pseudoscalar(1, 0) * sigma(1, 0, 3)) == "elliptic"
    ok &= classify_bivector(sigma(1, 0, 1)
                            + pseudoscalar(1, 0) * sigma(1, 0, 2)) == "null"
    results.append(_check("boost B^2=+1, rotation B^2=-1, null B^2=0", ok))

    ok = True
    for R in (boost(1, 0, [0.3, -0.5, 0.8], 0.9),
              spatial_rotation(1, 0, [1.0, 0.2, -0.4], 1.1),
              boost(1, 0, [1, 0, 0], -0.7) * spatial_rotation(1, 0, [0, 0, 1], 2.0)):
        ok &= (R * R.reverse()).is_close(one1)
    results.append(_check("every rotor satisfies R ~R = 1", ok))

    print("Dirac ideal and representation")
    for n in (1, 2):
        M, _ = _dirac_matrix(n)
        rank = int(np.linalg.matrix_rank(M))
        results.append(_check(f"n={n}: Dirac ideal real dimension {2 * 4 ** n} "
                              f"(rank {rank}) = {2 * n} qubits",
                              rank == 2 * 4 ** n))

    ghat = [gamma_hat_matrix(1, 0, mu) for mu in range(4)]
    eta = np.diag([1.0, -1.0, -1.0, -1.0])
    ok = all(np.allclose(ghat[mu] @ ghat[nu] + ghat[nu] @ ghat[mu],
                         2 * eta[mu, nu] * np.eye(4), atol=1e-9)
             for mu in range(4) for nu in range(4))
    results.append(_check("{gamma_mu, gamma_nu} = 2 eta_{mu nu}", ok))

    pauli = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]], complex),
             "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1.0, -1.0]).astype(complex)}
    ok = np.allclose(ghat[0], np.kron(pauli["Z"], pauli["I"]), atol=1e-9)
    for k, letter in enumerate("XYZ"):
        ok &= np.allclose(-(ghat[0] @ ghat[k + 1]),
                          np.kron(pauli["X"], pauli[letter]), atol=1e-9)
    results.append(_check("standard Dirac representation: beta = ZI, "
                          "alpha_k = X (x) sigma_k", ok))

    print("Free Dirac particle: spectrum and eigenvectors")
    mass, momentum = 1.3, [0.4, -0.9, 0.7]
    pmag = math.sqrt(sum(c * c for c in momentum))
    L, energy, rapidity, speed = boost_eigenrotor(1, 0, mass, momentum)
    H = dirac_hamiltonian(mass, momentum)
    Hm = ga.to_matrix(H)

    p_vec = four_vector(1, 0, [energy] + list(momentum))
    ok = (p_vec * L).is_close(mass * (L * gamma(1, 0, 0)))
    ok &= abs(minkowski_square(p_vec) - mass ** 2) < 1e-9
    results.append(_check("STA momentum-space Dirac equation p psi = m psi gamma_0, "
                          "and p^2 = m^2", ok))

    results.append(_check(f"H is {len(H.terms)} Pauli words on 2 qubits: {H}",
                          len(H.terms) == 4))

    w = np.linalg.eigvalsh(Hm)
    ok = np.allclose(sorted(w), sorted([-energy] * 2 + [energy] * 2), atol=1e-9)
    results.append(_check(f"spectrum +/- m cosh(rapidity) = +/-{energy:.12f}, "
                          f"each twofold", ok))

    u = to_spinor(L)
    results.append(_check("the BOOST ROTOR L is the +E eigenvector",
                          bool(np.allclose(Hm @ u, energy * u, atol=1e-9))))

    R = spatial_rotation(1, 0, [0.2, 0.5, -0.3], 0.9)
    u2 = to_spinor(L * R)
    results.append(_check("degeneracy is right multiplication L -> L R by a "
                          "spatial rotor (spin)",
                          bool(np.allclose(Hm @ u2, energy * u2, atol=1e-9))))

    psi_neg = L.reverse() * sigma(1, 0, 3)
    un = to_spinor(psi_neg)
    results.append(_check("the -E eigenvector is ~L sigma_3: the REVERSED boost",
                          bool(np.allclose(Hm @ un, -energy * un, atol=1e-9))))

    ok = (abs(energy - mass * math.cosh(rapidity)) < 1e-12
          and abs(pmag - mass * math.sinh(rapidity)) < 1e-12
          and abs(speed - math.tanh(rapidity)) < 1e-12
          and abs(speed - pmag / energy) < 1e-12)
    results.append(_check(f"E = m cosh a, |p| = m sinh a, v = tanh a = |p|/E "
                          f"(a = {rapidity:.6f}, v = {speed:.6f})", ok))

    print("Relativistic observables")
    J = current(L)
    ok = J.is_close((1.0 / mass) * p_vec) and abs(minkowski_square(J) - 1.0) < 1e-9
    results.append(_check("current J = psi gamma_0 ~psi = p/m is the 4-velocity, "
                          "J^2 = 1", ok))

    s = spin_vector(L)
    results.append(_check("spin vector is orthogonal to the velocity, s . J = 0",
                          abs((0.5 * (s * J + J * s)).scalar_part()) < 1e-9))

    J_neg = current(psi_neg)
    want = (1.0 / mass) * four_vector(1, 0, [energy] + [-c for c in momentum])
    ok = J_neg.is_close(want) and minkowski_square(J_neg) > 0
    results.append(_check("the -E state has a FUTURE-pointing current with "
                          "reversed momentum (a rotor cannot flip time)", ok))

    print("What is relativistic about the qubit ideal")
    q = pauli_from_statevector(1, [1.0, 0.0])
    rap = 0.6
    bq = boost(1, 0, [0, 0, 1], rap) * q
    left_pauli = False
    try:
        pauli_to_statevector(bq)
    except ValueError:
        left_pauli = True
    results.append(_check("boosting a qubit state leaves the non-relativistic "
                          "Pauli ideal of msta_bridge", left_pauli))
    results.append(_check("but stays inside the Dirac ideal", in_dirac_ideal(bq)))
    comp = to_spinor(bq)
    ok = np.allclose(comp, [math.cosh(rap / 2), 0, math.sinh(rap / 2), 0], atol=1e-9)
    results.append(_check(f"the admixture is exactly sinh(a/2) = "
                          f"{math.sinh(rap / 2):.6f} of antiparticle component", ok))

    print("Two free Dirac particles")
    m1, m2 = 1.0, 0.7
    p1, p2 = [0.3, 0.0, 0.5], [-0.2, 0.4, 0.1]
    H2 = dirac_hamiltonian(m1, p1, 2, 0) + dirac_hamiltonian(m2, p2, 2, 1)
    E1 = math.sqrt(m1 ** 2 + sum(c * c for c in p1))
    E2 = math.sqrt(m2 ** 2 + sum(c * c for c in p2))
    w2 = np.linalg.eigvalsh(ga.to_matrix(H2))
    want2 = sorted([s1 * E1 + s2 * E2 for s1 in (1, -1) for s2 in (1, -1)] * 4)
    results.append(_check("two particles = 4 qubits, spectrum +/-E1 +/-E2 "
                          "(each fourfold)",
                          bool(np.allclose(sorted(w2), want2, atol=1e-9))))

    L1, _, _, _ = boost_eigenrotor(2, 0, m1, p1)
    L2, _, _, _ = boost_eigenrotor(2, 1, m2, p2)
    psi2 = L1 * L2 * correlator(2)
    u2p = to_spinor(psi2)
    results.append(_check("the product of the two boost rotors is the E1+E2 "
                          "eigenvector",
                          bool(np.allclose(ga.to_matrix(H2) @ u2p,
                                           (E1 + E2) * u2p, atol=1e-9))))

    R1 = boost(2, 0, [1, 0, 0], 0.4) * spatial_rotation(2, 0, [0, 1, 0], 0.5)
    R2 = boost(2, 1, [0, 1, 1], -0.3)
    results.append(_check("independent Lorentz rotors on each particle preserve "
                          "the Dirac ideal", in_dirac_ideal(R1 * R2 * psi2)))

    print("\nEigenvalue <-> relativity dictionary (m = 1)")
    print(f"  {'rapidity':>9} {'v = tanh a':>11} {'gamma':>9} "
          f"{'|p| = sinh a':>13} {'E = cosh a':>11} {'check E^2-p^2':>14}")
    for a in (0.0, 0.25, 0.5, 1.0, 2.0):
        L_a = boost(1, 0, [0, 0, 1], a)
        p_a = [0.0, 0.0, math.sinh(a)]
        H_a = ga.to_matrix(dirac_hamiltonian(1.0, p_a))
        u_a = to_spinor(L_a)
        assert np.allclose(H_a @ u_a, math.cosh(a) * u_a, atol=1e-9)
        print(f"  {a:>9.3f} {math.tanh(a):>11.6f} {math.cosh(a):>9.6f} "
              f"{math.sinh(a):>13.6f} {math.cosh(a):>11.6f} "
              f"{math.cosh(a) ** 2 - math.sinh(a) ** 2:>14.9f}")

    passed = sum(bool(r) for r in results)
    print(f"\n{passed}/{len(results)} checks passed")
    return passed == len(results)


if __name__ == "__main__":
    import sys
    sys.exit(0 if run_verification() else 1)
