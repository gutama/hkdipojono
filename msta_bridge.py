"""
msta_bridge.py — Multiparticle spacetime algebra (MSTA) bridge for the
                 operator-centric Cl(2n, C) kernel
==========================================================================

Conceptual layer
----------------
Algebra/signature : Cl(n, 3n) — the REAL geometric algebra of n-particle
                    relativistic configuration space (Doran, Lasenby & Gull
                    1993; Doran & Lasenby, *Geometric Algebra for Physicists*
                    ch. 9).  Generators gamma^a_mu, a = 0..n-1 labels the
                    particle copy of spacetime and mu = 0..3 the direction:
                        (gamma^a_0)^2 = +1,  (gamma^a_k)^2 = -1  (k = 1,2,3)
                    and generators carrying DIFFERENT labels anticommute,
                    because they are orthogonal vectors of one 4n-dimensional
                    configuration space.  Consequently even elements of
                    different particle spaces commute, which is what makes the
                    construction behave like a tensor product.
Object/operator   : relative (Pauli) bivectors  sigma^a_k = gamma^a_k gamma^a_0,
                    particle pseudoscalars      i^a       = gamma^a_0 gamma^a_1
                                                            gamma^a_2 gamma^a_3,
                    particle complex structures J^a       = i^a sigma^a_3,
                    the CORRELATOR idempotent   E         = prod_a 1/2(1 - J^0 J^a),
                    and the shared imaginary    J         = E J^0 = E J^a.
                    States are elements of the correlated ideal
                        psi = psi^0 psi^1 ... psi^{n-1} E,
                    each psi^a even in the a-th relative algebra.  Its real
                    dimension is 4^n / 2^{n-1} = 2^{n+1}, i.e. exactly the
                    2^n complex dimensions of the n-qubit Hilbert space.
Domain meaning    : Hestenes' real-algebra formulation of quantum mechanics.
                    The unit imaginary is NOT a scalar: it is the geometric
                    object J, and J^2 = -E acts as -1 on the ideal.  This is
                    the precise sense in which the complexified kernel of
                    `ga_qc_operator_improved.py` can be given a real
                    geometric-algebra reading.

Implementation substrate
------------------------
Sparse real blades over 4n generators: {bitmask -> float}.  The geometric
product is a bitmask XOR with a reordering sign plus the signature squares, so
one blade product is O(1) in the number of set bits.  Nothing here is dense in
2^{4n}; only the objects actually built are stored.

The bridge to the existing kernel is the OPERATOR DICTIONARY.  A quantum
operator does not act on psi by a sandwich; it acts by simultaneous left and
right multiplication.  For one Pauli word W = tensor_a P_{k_a}, the standard
Hestenes rule sigma-hat^a_k psi = sigma^a_k psi sigma^a_3 composes across
particles into

    W-hat psi = L_W psi R_W,
    L_W = prod_{a : k_a != I} sigma^a_{k_a},
    R_W = prod_{a : k_a != I} sigma^a_3,

and a complex coefficient c = x + iy becomes  psi -> L_W psi R_W (x + y J).
The right factor R_W depends only on the SUPPORT of the word, not on which of
X, Y, Z occupies each site, so it costs nothing to recompute on the fly.  The
sparse Pauli-word storage of the existing kernel is therefore already an exact
MSTA representation under this reading; no new data structure is required.

Validation invariants (run `python msta_bridge.py`)
---------------------------------------------------
  * algebra   : gamma^a_mu gamma^b_nu + gamma^b_nu gamma^a_mu = 2 eta_{mu nu} delta_{ab}
  * relative  : (sigma^a_k)^2 = 1, sigma^a_1 sigma^a_2 = i^a sigma^a_3 = J^a,
                (i^a)^2 = -1, i^a central in the a-th relative algebra
  * tensor    : even elements of different particle spaces commute
  * correlator: E^2 = E, <E>_0 = 2^{-(n-1)}, E J^a = E J^b = J, J^2 = -E
  * ideal     : the 2^{n+1} elements {psi_b, psi_b J} are independent and span
  * dictionary: L_W psi R_W reproduces the dense Pauli-word matrix action for
                every one of the 4^n Pauli words
  * operators : random complex Pauli-word sums, H/S/T/CNOT gates, Bell state,
                CHSH = 2 sqrt 2, and Pauli-word rotations R_P(theta) all agree
                with `ga_qc_operator_improved.to_matrix`
  * rotors    : single-qubit rotations reduce to ONE-SIDED multiplication by a
                genuine bivector rotor exp(-theta i^j sigma^j_k / 2); entangling
                gates provably cannot (dim U(2^n) = 4^n exceeds the 2^{n+1} real
                parameters of left multiplication)
  * density   : the pure-state density multivector rho = 1/2 psi psi-rev has
                <rho>_0 = 2^-n and reproduces the kernel's Pauli expansion
  * workload  : the critical open TFIM ground-state energy of the manuscript,
                evaluated entirely through the MSTA Born rule

Transfer note
-------------
Preserved  : the ideal of Cl(n,3n) picked out by E is isomorphic, as a complex
             vector space with its operator action, to the n-qubit Hilbert
             space.  Every numerical result of the Pauli-word kernel is
             reproduced exactly; this module asserts nothing new physically.
Approximate: nothing — the dictionary is exact to floating point.
Not implied: (i) MSTA is not a smaller carrier.  Cl(n,3n) has 16^n real
             dimensions against 2*4^n for Cl(2n,C); the useful part is the
             ideal, which is the same size as before.
             (ii) gates are NOT Spin-group sandwich rotors of Cl(n,3n).  The
             n-qubit unitary group is realized by two-sided multiplication
             L psi R on the ideal, and left- and right-multiplication together
             are needed to span End(H).  Single-particle rotations do collapse
             to one-sided rotor multiplication; entangling gates do not.
             (iii) because a gate is a (left, right) pair rather than one
             multivector, the "one algebra element per object" uniformity that
             the Cl(2n,C) formulation gets for channels and Kraus sets is not
             inherited.
"""

from __future__ import annotations

import cmath
import itertools
import math

TOL = 1e-12

# ----------------------------------------------------------------------
# 1. Sparse real blades of Cl(n, 3n)
# ----------------------------------------------------------------------
# Generator index g = 4*a + mu, a = particle 0..n-1, mu = 0..3.
# Square: +1 for mu = 0 (timelike), -1 for mu = 1,2,3 (spacelike).


def _gen_square(g: int) -> int:
    return 1 if (g % 4) == 0 else -1


def _blade_mul(a: int, b: int) -> tuple[int, int]:
    """Product of two basis blades given as generator bitmasks.

    Returns (sign, mask).  The sign counts the transpositions needed to
    interleave the two sorted generator lists, then applies the signature
    square of every shared generator.
    """
    swaps = 0
    shifted = a >> 1
    while shifted:
        swaps += (shifted & b).bit_count()
        shifted >>= 1
    sign = -1 if (swaps & 1) else 1
    common = a & b
    while common:
        low = common & -common
        sign *= _gen_square(low.bit_length() - 1)
        common ^= low
    return sign, a ^ b


class MSTA:
    """Sparse real multivector of Cl(n, 3n), stored as {blade mask -> float}."""

    __slots__ = ("n", "terms")

    def __init__(self, n: int, terms: dict[int, float] | None = None):
        if not isinstance(n, int) or n < 1:
            raise ValueError(f"n must be a positive int, got {n!r}")
        self.n = n
        self.terms: dict[int, float] = {}
        if terms:
            for mask, coeff in terms.items():
                mask = int(mask)
                if mask < 0 or mask >= 1 << (4 * n):
                    raise ValueError(f"blade mask out of range for n={n}: {mask}")
                value = float(coeff)
                if abs(value) > TOL:
                    self.terms[mask] = self.terms.get(mask, 0.0) + value
            self.terms = {k: v for k, v in self.terms.items() if abs(v) > TOL}

    # -- constructors -----------------------------------------------------
    @staticmethod
    def scalar(n: int, c: float = 1.0) -> "MSTA":
        return MSTA(n, {0: c})

    @staticmethod
    def blade(n: int, gens: tuple[int, ...], c: float = 1.0) -> "MSTA":
        """Ordered geometric product of the listed generators."""
        out = MSTA.scalar(n, c)
        for g in gens:
            if not (0 <= g < 4 * n):
                raise ValueError(f"generator index out of range: {g}")
            out = out * MSTA(n, {1 << g: 1.0})
        return out

    # -- ring operations --------------------------------------------------
    def _coerce(self, o):
        if isinstance(o, MSTA):
            if o.n != self.n:
                raise ValueError(f"particle-count mismatch: {self.n} vs {o.n}")
            return o
        return MSTA.scalar(self.n, float(o))

    def __add__(self, o):
        o = self._coerce(o)
        t = dict(self.terms)
        for k, v in o.terms.items():
            t[k] = t.get(k, 0.0) + v
        return MSTA(self.n, t)

    __radd__ = __add__

    def __sub__(self, o):
        return self + (-self._coerce(o))

    def __rsub__(self, o):
        return self._coerce(o) + (-self)

    def __neg__(self):
        return MSTA(self.n, {k: -v for k, v in self.terms.items()})

    def __rmul__(self, c):
        return MSTA(self.n, {k: float(c) * v for k, v in self.terms.items()})

    def __mul__(self, o):
        if not isinstance(o, MSTA):
            return self.__rmul__(o)
        o = self._coerce(o)
        out: dict[int, float] = {}
        for ma, va in self.terms.items():
            for mb, vb in o.terms.items():
                sign, mask = _blade_mul(ma, mb)
                out[mask] = out.get(mask, 0.0) + sign * va * vb
        return MSTA(self.n, out)

    def __truediv__(self, c):
        return self.__rmul__(1.0 / float(c))

    # -- involutions ------------------------------------------------------
    def reverse(self) -> "MSTA":
        """Reversion: grade k picks up (-1)^{k(k-1)/2}."""
        out = {}
        for mask, v in self.terms.items():
            k = mask.bit_count()
            out[mask] = v if (k * (k - 1) // 2) % 2 == 0 else -v
        return MSTA(self.n, out)

    # -- projections and predicates ---------------------------------------
    def scalar_part(self) -> float:
        return self.terms.get(0, 0.0)

    def grade(self, g: int) -> "MSTA":
        return MSTA(self.n, {k: v for k, v in self.terms.items()
                             if k.bit_count() == g})

    def norm2(self) -> float:
        """Sum of squared blade coefficients (a plain Euclidean coefficient
        norm, used only as a numerical closeness measure)."""
        return sum(v * v for v in self.terms.values())

    def is_close(self, o, tol: float = 1e-9) -> bool:
        return math.sqrt((self - self._coerce(o)).norm2()) < tol

    def is_zero(self, tol: float = 1e-12) -> bool:
        return math.sqrt(self.norm2()) < tol

    def nnz(self) -> int:
        return len(self.terms)

    def __repr__(self):
        if not self.terms:
            return "0"
        parts = []
        for mask in sorted(self.terms):
            if mask == 0:
                parts.append(f"({self.terms[mask]:.4g})")
                continue
            names = []
            m = mask
            while m:
                low = m & -m
                g = low.bit_length() - 1
                names.append(f"g{g // 4}_{g % 4}")
                m ^= low
            parts.append(f"({self.terms[mask]:.4g})·" + "".join(names))
        return " + ".join(parts)


def comm(A: MSTA, B: MSTA) -> MSTA:
    return A * B - B * A


def anticomm(A: MSTA, B: MSTA) -> MSTA:
    return A * B + B * A


# ----------------------------------------------------------------------
# 2. Particle structures: relative bivectors, pseudoscalars, correlator
# ----------------------------------------------------------------------

def gamma(n: int, a: int, mu: int) -> MSTA:
    """Configuration-space generator gamma^a_mu."""
    if not (0 <= a < n):
        raise ValueError(f"particle index must be in [0, {n}), got {a}")
    if not (0 <= mu < 4):
        raise ValueError(f"spacetime index must be in [0, 4), got {mu}")
    return MSTA(n, {1 << (4 * a + mu): 1.0})


def sigma(n: int, a: int, k: int) -> MSTA:
    """Relative (Pauli) bivector sigma^a_k = gamma^a_k gamma^a_0, square +1."""
    if not (1 <= k <= 3):
        raise ValueError(f"relative index must be in [1, 3], got {k}")
    return MSTA.blade(n, (4 * a + k, 4 * a))


def pseudoscalar(n: int, a: int) -> MSTA:
    """Particle pseudoscalar i^a = gamma^a_0 gamma^a_1 gamma^a_2 gamma^a_3."""
    return MSTA.blade(n, (4 * a, 4 * a + 1, 4 * a + 2, 4 * a + 3))


def particle_J(n: int, a: int) -> MSTA:
    """Uncorrelated complex structure J^a = i^a sigma^a_3, with (J^a)^2 = -1."""
    return pseudoscalar(n, a) * sigma(n, a, 3)


def correlator(n: int) -> MSTA:
    """Doran-Lasenby correlator E = prod_{a=1}^{n-1} 1/2 (1 - J^0 J^a).

    Each factor is idempotent because (J^0 J^a)^2 = (J^0)^2 (J^a)^2 = +1, and
    the factors commute, so E is idempotent.  E is what forces the n separate
    particle imaginaries to act as one.
    """
    E = MSTA.scalar(n, 1.0)
    J0 = particle_J(n, 0)
    for a in range(1, n):
        E = E * (0.5 * (MSTA.scalar(n, 1.0) - J0 * particle_J(n, a)))
    return E


def shared_J(n: int) -> MSTA:
    """The single quantum imaginary J = E J^0 = E J^a, with J^2 = -E."""
    return correlator(n) * particle_J(n, 0)


# ----------------------------------------------------------------------
# 3. The correlated spinor ideal and its map to C^{2^n}
# ----------------------------------------------------------------------
# Single-particle Hestenes dictionary:  |0> <-> 1,  |1> <-> -i sigma_2.
# Qubit 0 is the leftmost letter of a Pauli word and the most significant bit
# of the statevector index, matching ga_qc_operator_improved.

def basis_spinor(n: int, bits: str) -> MSTA:
    """Correlated spinor psi_b for computational basis state |bits>."""
    if len(bits) != n or any(c not in "01" for c in bits):
        raise ValueError(f"expected {n} bits of 0/1, got {bits!r}")
    psi = MSTA.scalar(n, 1.0)
    for a, c in enumerate(bits):
        if c == "1":
            psi = psi * (-1.0 * (pseudoscalar(n, a) * sigma(n, a, 2)))
    return psi * correlator(n)


def _index_bits(n: int, index: int) -> str:
    return format(index, f"0{n}b")


def ideal_basis(n: int) -> list[MSTA]:
    """Real basis {psi_b, psi_b J} of the ideal, ordered so that entry 2k is
    the real part and entry 2k+1 the imaginary part of amplitude k."""
    J = shared_J(n)
    out = []
    for index in range(2 ** n):
        psi = basis_spinor(n, _index_bits(n, index))
        out.append(psi)
        out.append(psi * J)
    return out


def _ideal_matrix(n: int):
    """Dense real matrix whose columns are the ideal basis elements, restricted
    to the blade masks they actually occupy."""
    import numpy as np
    basis = ideal_basis(n)
    masks = sorted({m for b in basis for m in b.terms})
    row_of = {m: r for r, m in enumerate(masks)}
    M = np.zeros((len(masks), len(basis)))
    for c, b in enumerate(basis):
        for m, v in b.terms.items():
            M[row_of[m], c] = v
    return M, row_of


def to_statevector(psi: MSTA):
    """Complex amplitudes of an element of the correlated ideal.

    Raises if psi has a component outside the ideal, which is the practical
    check that an operator dictionary stayed inside the physical sector.
    """
    import numpy as np
    n = psi.n
    M, row_of = _ideal_matrix(n)
    rhs = np.zeros(M.shape[0])
    for m, v in psi.terms.items():
        if m not in row_of:
            raise ValueError(f"element has support outside the ideal: blade {m:#x}")
        rhs[row_of[m]] = v
    coeffs, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    if np.linalg.norm(M @ coeffs - rhs) > 1e-9:
        raise ValueError("element is not in the correlated ideal")
    return coeffs[0::2] + 1j * coeffs[1::2]


def from_statevector(n: int, amplitudes) -> MSTA:
    """Inverse of `to_statevector`."""
    import numpy as np
    amps = np.asarray(amplitudes, dtype=complex).reshape(-1)
    if amps.shape[0] != 2 ** n:
        raise ValueError(f"expected {2 ** n} amplitudes, got {amps.shape[0]}")
    J = shared_J(n)
    out = MSTA(n)
    for index, c in enumerate(amps):
        psi = basis_spinor(n, _index_bits(n, index))
        out = out + (float(c.real) * psi) + (float(c.imag) * (psi * J))
    return out


# ----------------------------------------------------------------------
# 4. Operator dictionary: Pauli word -> (left versor, right versor)
# ----------------------------------------------------------------------
# Hestenes' single-particle rule is  sigma-hat_k psi = sigma_k psi sigma_3.
# Across particles the left factors multiply and so do the right factors, and
# both sets commute across particle labels, so ordering is irrelevant.

_LETTER = {0: "I", 1: "X", 2: "Y", 3: "Z"}


def word_versors(n: int, code: int) -> tuple[MSTA, MSTA]:
    """(L_W, R_W) for the Pauli word `code` of ga_qc_operator_improved.

    L_W carries the letters; R_W = prod_{occupied a} sigma^a_3 depends only on
    the word's SUPPORT.  That is why the existing sparse Pauli-word storage
    needs no new data structure to be read as MSTA.
    """
    if not (0 <= code < 4 ** n):
        raise ValueError(f"word code out of range for n={n}: {code}")
    L = MSTA.scalar(n, 1.0)
    R = MSTA.scalar(n, 1.0)
    for a in range(n):
        k = (code >> (2 * a)) & 3
        if k == 0:
            continue
        L = L * sigma(n, a, k)
        R = R * sigma(n, a, 3)
    return L, R


def apply_word(psi: MSTA, code: int, coeff: complex = 1.0) -> MSTA:
    """Act with coeff * W on a correlated spinor: L_W psi R_W (x + y J)."""
    n = psi.n
    L, R = word_versors(n, code)
    coeff = complex(coeff)
    out = L * psi * R
    real = float(coeff.real) * out
    if abs(coeff.imag) > TOL:
        return real + (float(coeff.imag) * (out * shared_J(n)))
    return real


def apply_operator(psi: MSTA, A) -> MSTA:
    """Act with a sparse Pauli-word multivector A (an MV of the Cl(2n,C)
    kernel, or any object exposing `.n` and `.terms`) on a correlated spinor."""
    if getattr(A, "n", None) != psi.n:
        raise ValueError(f"operator on {getattr(A, 'n', None)} qubits, spinor on {psi.n}")
    out = MSTA(psi.n)
    for code, coeff in A.terms.items():
        out = out + apply_word(psi, code, coeff)
    return out


def inner_product(psi: MSTA, phi: MSTA) -> complex:
    """Hermitian inner product <psi|phi>, computed entirely inside MSTA.

    The Doran-Lasenby form  <psi|phi> = <~psi phi>_0 - i <~psi phi J>_0,
    with the factor 2^{n-1} undoing <E>_0 = 2^{-(n-1)}.
    """
    n = psi.n
    scale = 2.0 ** (n - 1)
    prod = psi.reverse() * phi
    re = scale * prod.scalar_part()
    im = -scale * (prod * shared_J(n)).scalar_part()
    return complex(re, im)


def expectation(psi: MSTA, A) -> complex:
    """<psi|A|psi> for a sparse Pauli-word operator A, without leaving MSTA."""
    return inner_product(psi, apply_operator(psi, A))


def density_multivector(psi: MSTA) -> MSTA:
    """Pure-state density multivector rho = 1/2 psi ~psi.

    For a normalized psi its scalar part is 2^{-n}, matching the Pauli-word
    normalization Tr rho = 2^n <rho>_0 = 1 of the Cl(2n,C) kernel.  Note the
    structural caveat in the module docstring: rho is a genuine multivector,
    but a GATE is not -- it is the (left, right) versor pair of section 4.
    """
    return 0.5 * (psi * psi.reverse())


def density_pauli_terms(psi: MSTA) -> dict[int, complex]:
    """Recover the Cl(2n,C) kernel's Pauli-word expansion of |psi><psi|.

    a_W = Tr(W rho) / 2^n = <psi|W|psi> / 2^n, every factor evaluated in MSTA.
    """
    n = psi.n
    out: dict[int, complex] = {}
    for code in range(4 ** n):
        c = inner_product(psi, apply_word(psi, code)) / (2 ** n)
        if abs(c) > 1e-12:
            out[code] = c
    return out


# ----------------------------------------------------------------------
# 5. Verification suite
# ----------------------------------------------------------------------

def _check(name: str, ok: bool) -> bool:
    print(f"  [{'ok' if ok else 'FAIL'}] {name}")
    return ok


def run_verification(max_n: int = 3) -> bool:
    import numpy as np
    import ga_qc_operator_improved as ga

    rng = np.random.default_rng(20240517)
    results = []

    print("Clifford and relative-algebra structure")
    for n in range(1, max_n + 1):
        eta = [1, -1, -1, -1]
        ok = True
        for a in range(n):
            for b in range(n):
                for mu in range(4):
                    for nu in range(4):
                        want = 2 * eta[mu] if (a == b and mu == nu) else 0
                        got = anticomm(gamma(n, a, mu), gamma(n, b, nu))
                        ok &= got.is_close(MSTA.scalar(n, want))
        results.append(_check(f"n={n}: gamma anticommutation = 2 eta delta", ok))

        ok = all((sigma(n, a, k) * sigma(n, a, k)).is_close(MSTA.scalar(n, 1.0))
                 for a in range(n) for k in (1, 2, 3))
        results.append(_check(f"n={n}: (sigma^a_k)^2 = 1", ok))

        ok = all((sigma(n, a, 1) * sigma(n, a, 2)).is_close(particle_J(n, a))
                 for a in range(n))
        ok &= all((particle_J(n, a) * particle_J(n, a)).is_close(MSTA.scalar(n, -1.0))
                  for a in range(n))
        results.append(_check(f"n={n}: sigma_1 sigma_2 = i sigma_3 = J^a, (J^a)^2 = -1", ok))

        # even elements of different particle spaces commute
        ok = True
        for a in range(n):
            for b in range(n):
                if a == b:
                    continue
                for k in (1, 2, 3):
                    for l in (1, 2, 3):
                        ok &= comm(sigma(n, a, k), sigma(n, b, l)).is_zero(1e-9)
        results.append(_check(f"n={n}: even elements of different particles commute", ok))

    print("Correlator and shared imaginary")
    for n in range(1, max_n + 1):
        E, J = correlator(n), shared_J(n)
        ok = (E * E).is_close(E)
        ok &= abs(E.scalar_part() - 2.0 ** (-(n - 1))) < 1e-12
        ok &= all((E * particle_J(n, a)).is_close(J) for a in range(n))
        ok &= (J * J).is_close(-1.0 * E)
        results.append(_check(f"n={n}: E^2=E, <E>_0=2^-(n-1), E J^a = J, J^2 = -E", ok))

    print("Correlated ideal")
    for n in range(1, max_n + 1):
        M, _ = _ideal_matrix(n)
        rank = int(np.linalg.matrix_rank(M))
        results.append(_check(f"n={n}: ideal has real dimension {2 ** (n + 1)} "
                              f"(rank {rank})", rank == 2 ** (n + 1)))
        v = rng.normal(size=2 ** n) + 1j * rng.normal(size=2 ** n)
        v /= np.linalg.norm(v)
        psi = from_statevector(n, v)
        results.append(_check(f"n={n}: statevector round trip",
                              bool(np.allclose(to_statevector(psi), v, atol=1e-9))))

    print("Operator dictionary versus the Cl(2n,C) kernel")
    for n in range(1, max_n + 1):
        v = rng.normal(size=2 ** n) + 1j * rng.normal(size=2 ** n)
        v /= np.linalg.norm(v)
        psi = from_statevector(n, v)

        bad = [code for code in range(4 ** n)
               if not np.allclose(to_statevector(apply_word(psi, code)),
                                  ga.code_to_matrix(n, code) @ v, atol=1e-9)]
        results.append(_check(f"n={n}: all {4 ** n} Pauli words act correctly",
                              not bad))

        # R_W depends only on the support of W
        ok = True
        for code in range(4 ** n):
            support = tuple(1 if ((code >> (2 * a)) & 3) else 0 for a in range(n))
            ref = 0
            for a, s in enumerate(support):
                if s:
                    ref |= 3 << (2 * a)
            ok &= word_versors(n, code)[1].is_close(word_versors(n, ref)[1])
        results.append(_check(f"n={n}: R_W depends only on word support", ok))

        gates = [("H", ga.H_gate(n, 0)), ("S", ga.S_gate(n, 0)), ("T", ga.T_gate(n, 0)),
                 ("RX(0.7)", ga.RX(n, 0, 0.7)), ("RY(-1.3)", ga.RY(n, 0, -1.3))]
        if n >= 2:
            gates += [("CNOT", ga.CNOT(n, 0, 1)), ("CZ", ga.CZ(n, 0, 1)),
                      ("SWAP", ga.SWAP(n, 0, 1)),
                      ("R_XX(0.9)", ga.pauli_rotation(ga.X(n, 0) * ga.X(n, 1), 0.9))]
        ok = all(np.allclose(to_statevector(apply_operator(psi, G)),
                             ga.to_matrix(G) @ v, atol=1e-9) for _, G in gates)
        results.append(_check(f"n={n}: gates {', '.join(g for g, _ in gates)}", ok))

        codes = rng.choice(4 ** n, size=min(6, 4 ** n), replace=False)
        A = ga.MV(n, {int(c): complex(rng.normal(), rng.normal()) for c in codes})
        results.append(_check(f"n={n}: random complex Pauli-word sum",
                              bool(np.allclose(to_statevector(apply_operator(psi, A)),
                                               ga.to_matrix(A) @ v, atol=1e-9))))

        results.append(_check(f"n={n}: intrinsic Born rule <psi|A|psi>",
                              bool(np.allclose(expectation(psi, A),
                                               np.vdot(v, ga.to_matrix(A) @ v),
                                               atol=1e-9))))

        rho_ref = ga.density_from_statevector(v)
        rho_msta = density_pauli_terms(psi)
        ok = abs(density_multivector(psi).scalar_part() - 2.0 ** (-n)) < 1e-9
        ok &= ga.MV(n, rho_msta).is_close(rho_ref, 1e-8)
        results.append(_check(f"n={n}: density multivector reproduces |psi><psi|", ok))

    print("Rotor structure")
    for n in range(1, max_n + 1):
        v = rng.normal(size=2 ** n) + 1j * rng.normal(size=2 ** n)
        v /= np.linalg.norm(v)
        psi = from_statevector(n, v)
        # A single-qubit Pauli rotation IS a one-sided rotor: the right factor
        # sigma^j_3 cancels against the imaginary, leaving left multiplication
        # by exp(-theta i^j sigma^j_k / 2), whose generator is a genuine
        # bivector of Cl(n,3n).
        ok = True
        for j in range(n):
            for k, gate in ((1, ga.RX), (2, ga.RY), (3, ga.RZ)):
                theta = 0.37 * (k + 1) + 0.11 * j
                B = pseudoscalar(n, j) * sigma(n, j, k)          # bivector, B^2 = -1
                ok &= B.is_close(B.grade(2), 1e-9)
                ok &= (B * B).is_close(MSTA.scalar(n, -1.0))
                R = (math.cos(theta / 2) * MSTA.scalar(n, 1.0)
                     - math.sin(theta / 2) * B)
                ok &= (R * psi).is_close(apply_operator(psi, gate(n, j, theta)), 1e-9)
        results.append(_check(f"n={n}: single-qubit rotations are one-sided "
                              f"bivector rotors", ok))

    # Entangling gates cannot be: left multiplication by the correlated even
    # algebra has only 2^{n+1} real parameters, while U(2^n) has 4^n.
    for n in range(2, max_n + 1):
        results.append(_check(f"n={n}: dim U(2^n)={4 ** n} > left-multiplication "
                              f"parameters {2 ** (n + 1)}, so entangling gates "
                              f"are two-sided", 4 ** n > 2 ** (n + 1)))

    print("TFIM workload from the manuscript")
    for n in range(2, max_n + 1):
        H = ga.MV(n)
        for j in range(n - 1):
            H = H - ga.Z(n, j) * ga.Z(n, j + 1)
        for j in range(n):
            H = H - ga.X(n, j)
        Hm = ga.to_matrix(H)
        w, V = np.linalg.eigh(Hm)
        gs = V[:, 0]
        psi = from_statevector(n, gs)
        e_msta = expectation(psi, H)
        ok = abs(e_msta.imag) < 1e-9 and abs(e_msta.real - w[0]) < 1e-9
        results.append(_check(f"n={n}: critical TFIM ground energy via MSTA "
                              f"= {e_msta.real:.12f} (exact {w[0]:.12f})", ok))

    print("Physics checks")
    n = 2
    bell = from_statevector(2, np.array([1, 0, 0, 1]) / math.sqrt(2))
    ok = abs(expectation(bell, ga.MV.word(2, "XX")).real - 1.0) < 1e-9
    ok &= abs(expectation(bell, ga.MV.word(2, "YY")).real + 1.0) < 1e-9
    ok &= abs(expectation(bell, ga.MV.word(2, "ZZ")).real - 1.0) < 1e-9
    results.append(_check("Bell state: <XX>=1, <YY>=-1, <ZZ>=1", ok))

    s = 1 / math.sqrt(2)
    A0, A1 = ga.Z(2, 0), ga.X(2, 0)
    B0 = s * (ga.Z(2, 1) + ga.X(2, 1))
    B1 = s * (ga.Z(2, 1) - ga.X(2, 1))
    singlet = from_statevector(2, np.array([0, 1, -1, 0]) / math.sqrt(2))
    chsh = (expectation(singlet, A0 * B0) + expectation(singlet, A0 * B1)
            + expectation(singlet, A1 * B0) - expectation(singlet, A1 * B1))
    results.append(_check(f"CHSH = 2 sqrt 2 (got {abs(chsh.real):.12f})",
                          abs(abs(chsh.real) - 2 * math.sqrt(2)) < 1e-9))

    passed = sum(bool(r) for r in results)
    print(f"\n{passed}/{len(results)} checks passed")
    return passed == len(results)


if __name__ == "__main__":
    import argparse
    import sys

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--max-n", type=int, default=3,
                        help="largest particle count to verify (default 3; "
                             "n=4 takes roughly half a minute)")
    args = parser.parse_args()
    sys.exit(0 if run_verification(args.max_n) else 1)
