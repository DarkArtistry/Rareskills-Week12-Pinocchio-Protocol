"""
Pinocchio: Nearly Practical Verifiable Computation
=====================================================
Full implementation of Protocol 1 (GGPR) and Protocol 2 (Pinocchio)
built from scratch — no snarkjs, manual R1CS/QAP/Lagrange interpolation.

Two Lagrange interpolation modes:
  - "manual"  : our own implementation from scratch
  - "library" : using galois.lagrange_poly for comparison

Usage:
  python pinocchio.py
"""

import numpy as np
import secrets
from functools import reduce
from typing import List, Tuple, Optional

from py_ecc.bn128 import (
    G1, G2, multiply, add, pairing, curve_order, neg,
    eq, Z1, Z2,  # Z1, Z2 are the identity (point at infinity)
)

# The prime field we work over — BN128 curve order
p = curve_order


# ============================================================
#  PART 1: FINITE FIELD ARITHMETIC (mod p)
# ============================================================

def f_add(a: int, b: int) -> int:
    return (a + b) % p

def f_sub(a: int, b: int) -> int:
    return (a - b) % p

def f_mul(a: int, b: int) -> int:
    return (a * b) % p

def f_div(a: int, b: int) -> int:
    """Division in the field: a / b = a * b^{-1} mod p"""
    return f_mul(a, f_inv(b))

def f_inv(a: int) -> int:
    """Multiplicative inverse using Fermat's little theorem: a^{-1} = a^{p-2} mod p"""
    assert a % p != 0, "Cannot invert zero"
    return pow(a, p - 2, p)

def f_neg(a: int) -> int:
    return (-a) % p


# ============================================================
#  PART 2: POLYNOMIAL ARITHMETIC (over F_p)
#
#  Representation: ascending order [a0, a1, a2, ...]
#  meaning: a0 + a1*x + a2*x^2 + ...
# ============================================================

def poly_strip(coeffs: List[int]) -> List[int]:
    """Remove trailing zeros (high-degree zero coefficients)."""
    result = list(coeffs)
    while len(result) > 1 and result[-1] % p == 0:
        result.pop()
    return result

def poly_add(a: List[int], b: List[int]) -> List[int]:
    """Add two polynomials."""
    size = max(len(a), len(b))
    result = [0] * size
    for i in range(len(a)):
        result[i] = f_add(result[i], a[i])
    for i in range(len(b)):
        result[i] = f_add(result[i], b[i])
    return poly_strip(result)

def poly_sub(a: List[int], b: List[int]) -> List[int]:
    """Subtract polynomial b from a."""
    size = max(len(a), len(b))
    result = [0] * size
    for i in range(len(a)):
        result[i] = f_add(result[i], a[i])
    for i in range(len(b)):
        result[i] = f_sub(result[i], b[i])
    return poly_strip(result)

def poly_mul(a: List[int], b: List[int]) -> List[int]:
    """
    Multiply two polynomials using schoolbook multiplication.

    When multiplying a_i * x^i  by  b_j * x^j, the result is  (a_i * b_j) * x^{i+j}.
    So the product coefficient lands at index i+j in the result array.

    Example: (a0 + a1*x + a2*x^2) x (b0 + b1*x)
      index 0: a0*b0                   (i=0,j=0 -> 0+0=0)
      index 1: a0*b1 + a1*b0           (i=0,j=1 -> 1) + (i=1,j=0 -> 1)
      index 2: a1*b1 + a2*b0           (i=1,j=1 -> 2) + (i=2,j=0 -> 2)
      index 3: a2*b1                   (i=2,j=1 -> 2+1=3)

    Result length = len(a) + len(b) - 1, because:
      deg(a) + deg(b) = (len(a)-1) + (len(b)-1) = len(a)+len(b)-2
      and a polynomial of degree n needs n+1 coefficients.
    """
    if not a or not b:
        return [0]
    result = [0] * (len(a) + len(b) - 1)
    for i in range(len(a)):
        for j in range(len(b)):
            result[i + j] = f_add(result[i + j], f_mul(a[i], b[j]))
    return poly_strip(result)

def poly_scalar_mul(poly: List[int], scalar: int) -> List[int]:
    """Multiply a polynomial by a scalar."""
    return poly_strip([f_mul(c, scalar) for c in poly])

def poly_eval(poly: List[int], x: int) -> int:
    """Evaluate polynomial at point x using Horner's method."""
    x = x % p
    result = 0
    for i in range(len(poly) - 1, -1, -1):
        result = f_add(f_mul(result, x), poly[i])
    return result

def poly_div(numerator: List[int], denominator: List[int]) -> Tuple[List[int], List[int]]:
    """
    Polynomial long division: numerator / denominator = (quotient, remainder)
    All coefficients in ascending order.
    """
    num = [c % p for c in numerator]
    den = [c % p for c in denominator]
    num = poly_strip(num)
    den = poly_strip(den)

    if len(num) < len(den):
        return [0], num

    # Work in descending order for long division
    num_desc = list(reversed(num))
    den_desc = list(reversed(den))

    quot_len = len(num) - len(den) + 1
    quotient = [0] * quot_len

    for i in range(quot_len):
        coeff = f_div(num_desc[i], den_desc[0])
        quotient[i] = coeff
        for j in range(len(den_desc)):
            num_desc[i + j] = f_sub(num_desc[i + j], f_mul(coeff, den_desc[j]))

    # Convert back to ascending order
    quotient.reverse()
    remainder = list(reversed(num_desc[quot_len:]))
    if not remainder:
        remainder = [0]

    return poly_strip(quotient), poly_strip(remainder)

def poly_degree(poly: List[int]) -> int:
    """Return the degree of the polynomial."""
    stripped = poly_strip(poly)
    return len(stripped) - 1

def poly_to_str(poly: List[int]) -> str:
    """Pretty-print a polynomial."""
    stripped = poly_strip(poly)
    if all(c % p == 0 for c in stripped):
        return "0"
    terms = []
    for i in range(len(stripped) - 1, -1, -1):
        c = stripped[i] % p
        if c == 0:
            continue
        # Display negative-ish values nicely (if close to p, show as negative)
        if c > p // 2:
            c_display = p - c
            sign = "-" if not terms else " - "
        else:
            c_display = c
            sign = "" if not terms else " + "
        if i == 0:
            terms.append(f"{sign}{c_display}")
        elif i == 1:
            coeff_str = "" if c_display == 1 else str(c_display)
            terms.append(f"{sign}{coeff_str}x")
        else:
            coeff_str = "" if c_display == 1 else str(c_display)
            terms.append(f"{sign}{coeff_str}x^{i}")
    return "".join(terms) if terms else "0"


# ============================================================
#  PART 3: LAGRANGE INTERPOLATION
#
#  Two versions: manual (from scratch) and library (galois)
# ============================================================

def lagrange_interpolate_manual(xs: List[int], ys: List[int]) -> List[int]:
    """
    Lagrange interpolation from scratch over F_p.

    Given points (xs[0], ys[0]), (xs[1], ys[1]), ..., (xs[n-1], ys[n-1]),
    returns the unique polynomial of degree <= n-1 passing through all points.

    The polynomial is returned in ascending coefficient order: [a0, a1, a2, ...]

    Algorithm:
      For each point j, build the Lagrange basis polynomial:
        L_j(x) = ∏_{i≠j} (x - xs[i]) / (xs[j] - xs[i])

      Then the interpolating polynomial is:
        P(x) = Σ_j ys[j] · L_j(x)
    """
    n = len(xs)
    assert len(ys) == n, "xs and ys must have same length"

    if n == 0:
        return [0]

    # Check all ys are zero — return zero polynomial
    if all(y % p == 0 for y in ys):
        return [0]

    result = [0]  # accumulator polynomial, starts at 0

    for j in range(n):
        if ys[j] % p == 0:
            continue  # skip if y_j = 0, no contribution

        # Build L_j(x) = ∏_{i≠j} (x - xs[i]) / (xs[j] - xs[i])

        # Numerator: ∏_{i≠j} (x - xs[i])
        # Start with [1] and multiply by (x - xs[i]) = [-xs[i], 1] for each i ≠ j
        numerator_poly = [1]  # constant polynomial = 1
        denominator_scalar = 1  # scalar accumulator

        for i in range(n):
            if i == j:
                continue
            # Multiply numerator by (x - xs[i])
            numerator_poly = poly_mul(numerator_poly, [f_neg(xs[i]), 1])
            # Multiply denominator by (xs[j] - xs[i])
            denominator_scalar = f_mul(denominator_scalar, f_sub(xs[j], xs[i]))

        # L_j(x) = numerator_poly / denominator_scalar
        # Contribution: ys[j] * L_j(x) = ys[j] / denominator_scalar * numerator_poly
        scale = f_mul(ys[j], f_inv(denominator_scalar))
        contribution = poly_scalar_mul(numerator_poly, scale)

        result = poly_add(result, contribution)

    return poly_strip(result)


def lagrange_interpolate_library(xs: List[int], ys: List[int]) -> List[int]:
    """
    Lagrange interpolation using the galois library.
    Returns coefficients in ascending order [a0, a1, a2, ...] for comparison.
    """
    import galois

    GF = galois.GF(p, verify=False)
    xs_gf = GF([x % p for x in xs])
    ys_gf = GF([y % p for y in ys])

    poly = galois.lagrange_poly(xs_gf, ys_gf)

    # galois.Poly.coeffs returns descending order — reverse to ascending
    coeffs_desc = [int(c) for c in poly.coeffs]
    coeffs_asc = list(reversed(coeffs_desc))

    return poly_strip(coeffs_asc)


# ============================================================
#  PART 4: R1CS (Rank-1 Constraint System)
# ============================================================

class R1CS:
    """
    Holds the A, B, C matrices and witness for a Rank-1 Constraint System.

    Constraint: for each row i,  (A_i · w) * (B_i · w) = (C_i · w)

    Matrix dimensions:
      - Rows (d): number of multiplication gates = number of constraints
      - Columns (m+1): number of wires + 1 (column 0 is the constant wire = 1)

    Witness vector w = [1, c_1, c_2, ..., c_m]
    """

    def __init__(self, A: np.ndarray, B: np.ndarray, C: np.ndarray,
                 witness: Optional[np.ndarray] = None):
        """
        Args:
            A, B, C: numpy arrays of shape (d, m+1), integer entries
            witness: numpy array of shape (m+1,), integer entries. w[0] must be 1.
        """
        assert A.shape == B.shape == C.shape, "A, B, C must have same shape"
        assert A.ndim == 2, "Matrices must be 2D"

        self.A = A
        self.B = B
        self.C = C
        self.d = A.shape[0]          # number of constraints (gates)
        self.m_plus_1 = A.shape[1]   # number of columns (wires + constant)
        self.m = A.shape[1] - 1      # number of wires (excluding constant)
        self.witness = witness

    def validate(self) -> bool:
        """Validate that the R1CS constraints are satisfied by the witness."""
        if self.witness is None:
            print("  ERROR: No witness provided")
            return False

        w = self.witness
        assert w[0] == 1, "Witness[0] must be 1 (constant wire)"
        assert len(w) == self.m_plus_1, f"Witness length {len(w)} != {self.m_plus_1}"

        print(f"  Validating R1CS: {self.d} constraints, {self.m} wires")
        print(f"  Witness: {w}")

        all_pass = True
        for i in range(self.d):
            a_dot_w = sum(int(self.A[i][j]) * int(w[j]) for j in range(self.m_plus_1))
            b_dot_w = sum(int(self.B[i][j]) * int(w[j]) for j in range(self.m_plus_1))
            c_dot_w = sum(int(self.C[i][j]) * int(w[j]) for j in range(self.m_plus_1))

            lhs = a_dot_w * b_dot_w
            rhs = c_dot_w
            ok = lhs == rhs
            status = "PASS" if ok else "FAIL"
            print(f"    Gate {i+1}: ({a_dot_w}) * ({b_dot_w}) = {lhs} ?= {rhs}  [{status}]")
            if not ok:
                all_pass = False

        return all_pass

    def print_matrices(self):
        """Print A, B, C matrices."""
        print(f"\n  Matrix A (left inputs), {self.d} x {self.m_plus_1}:")
        for i in range(self.d):
            print(f"    Gate {i+1}: {list(self.A[i])}")
        print(f"\n  Matrix B (right inputs), {self.d} x {self.m_plus_1}:")
        for i in range(self.d):
            print(f"    Gate {i+1}: {list(self.B[i])}")
        print(f"\n  Matrix C (outputs), {self.d} x {self.m_plus_1}:")
        for i in range(self.d):
            print(f"    Gate {i+1}: {list(self.C[i])}")


# ============================================================
#  PART 5: QAP (Quadratic Arithmetic Program)
# ============================================================

class QAP:
    """
    Converts R1CS to QAP polynomials.

    For each column k in A, B, C, we interpolate a polynomial through
    points (1, A[1][k]), (2, A[2][k]), ..., (d, A[d][k]) to get u_k(x), v_k(x), w_k(x).

    Target polynomial: T(x) = (x-1)(x-2)...(x-d)
    """

    def __init__(self, r1cs: R1CS, lagrange_mode: str = "manual"):
        """
        Args:
            r1cs: the R1CS instance
            lagrange_mode: "manual" or "library"
        """
        self.r1cs = r1cs
        self.d = r1cs.d
        self.m = r1cs.m
        self.m_plus_1 = r1cs.m_plus_1
        self.lagrange_mode = lagrange_mode

        # Choose interpolation function
        if lagrange_mode == "manual":
            self.interpolate = lagrange_interpolate_manual
        elif lagrange_mode == "library":
            self.interpolate = lagrange_interpolate_library
        else:
            raise ValueError(f"Unknown lagrange_mode: {lagrange_mode}")

        # Evaluation points: x = 1, 2, ..., d (one per gate)
        self.xs = [i + 1 for i in range(self.d)]  # [1, 2, ..., d]

        # Build QAP polynomials
        self.U_polys = []  # u_k(x) for k = 0, ..., m  (from matrix A columns)
        self.V_polys = []  # v_k(x) for k = 0, ..., m  (from matrix B columns)
        self.W_polys = []  # w_k(x) for k = 0, ..., m  (from matrix C columns)
        self._build_polynomials()

        # Build target polynomial T(x) = (x-1)(x-2)...(x-d)
        self.T = self._build_target_poly()

    def _build_polynomials(self):
        """Interpolate each column of A, B, C into polynomials u_k, v_k, w_k."""
        for k in range(self.m_plus_1):
            # Column k of A → u_k(x), interpolated through (1, A[0][k]), (2, A[1][k]), ...
            ys_a = [int(self.r1cs.A[i][k]) % p for i in range(self.d)]
            self.U_polys.append(self.interpolate(self.xs, ys_a))

            ys_b = [int(self.r1cs.B[i][k]) % p for i in range(self.d)]
            self.V_polys.append(self.interpolate(self.xs, ys_b))

            ys_c = [int(self.r1cs.C[i][k]) % p for i in range(self.d)]
            self.W_polys.append(self.interpolate(self.xs, ys_c))

    def _build_target_poly(self) -> List[int]:
        """Build T(x) = (x - 1)(x - 2) ... (x - d)."""
        T = [1]  # start with constant 1
        for r in self.xs:
            T = poly_mul(T, [f_neg(r), 1])  # multiply by (x - r)
        return T

    def verify_interpolation(self):
        """Verify that each polynomial evaluates correctly at the roots."""
        print(f"\n  Verifying QAP interpolation (mode: {self.lagrange_mode})...")
        all_ok = True
        for k in range(self.m_plus_1):
            for i in range(self.d):
                gate = i + 1  # root = gate number
                expected_u = int(self.r1cs.A[i][k]) % p
                expected_v = int(self.r1cs.B[i][k]) % p
                expected_w = int(self.r1cs.C[i][k]) % p

                got_u = poly_eval(self.U_polys[k], gate)
                got_v = poly_eval(self.V_polys[k], gate)
                got_w = poly_eval(self.W_polys[k], gate)

                if got_u != expected_u or got_v != expected_v or got_w != expected_w:
                    print(f"    FAIL at wire {k}, gate {gate}: "
                          f"u={got_u} (exp {expected_u}), "
                          f"v={got_v} (exp {expected_v}), "
                          f"w={got_w} (exp {expected_w})")
                    all_ok = False

        if all_ok:
            print(f"    All {self.m_plus_1 * self.d * 3} interpolation checks PASSED")
        return all_ok

    def verify_divisibility(self):
        """
        Verify that p(x) = l(x)*r(x) - o(x) is divisible by T(x).

        l(x) = Σ a_i · u_i(x),  r(x) = Σ a_i · v_i(x),  o(x) = Σ a_i · w_i(x)
        """
        w = self.r1cs.witness
        assert w is not None, "Witness required for divisibility check"

        # Combine polynomials with witness: l(x) = Σ w_k * u_k(x)
        l_poly = [0]
        r_poly = [0]
        o_poly = [0]
        for k in range(self.m_plus_1):
            wk = int(w[k]) % p
            if wk != 0:
                l_poly = poly_add(l_poly, poly_scalar_mul(self.U_polys[k], wk))
                r_poly = poly_add(r_poly, poly_scalar_mul(self.V_polys[k], wk))
                o_poly = poly_add(o_poly, poly_scalar_mul(self.W_polys[k], wk))

        # p(x) = l(x) * r(x) - o(x)
        px = poly_sub(poly_mul(l_poly, r_poly), o_poly)

        # h(x) = p(x) / T(x)
        h_poly, remainder = poly_div(px, self.T)

        is_zero_remainder = all(c % p == 0 for c in remainder)
        print(f"\n  QAP Divisibility Check:")
        print(f"    l(x) degree: {poly_degree(l_poly)}")
        print(f"    r(x) degree: {poly_degree(r_poly)}")
        print(f"    o(x) degree: {poly_degree(o_poly)}")
        print(f"    p(x) = l(x)*r(x) - o(x), degree: {poly_degree(px)}")
        print(f"    T(x) degree: {poly_degree(self.T)}")
        print(f"    h(x) = p(x)/T(x), degree: {poly_degree(h_poly)}")
        print(f"    Remainder is zero: {is_zero_remainder}  {'PASS' if is_zero_remainder else 'FAIL'}")

        return h_poly, l_poly, r_poly, o_poly

    def print_stats(self):
        """Print QAP statistics."""
        print(f"\n{'='*60}")
        print(f"  QAP STATISTICS")
        print(f"{'='*60}")
        print(f"  Wires (m):                 {self.m}")
        print(f"  Constraints / gates (d):   {self.d}")
        print(f"  Target poly T(x) degree:   {poly_degree(self.T)}")
        print(f"  Polynomials per set:       {self.m_plus_1}  (u_0..u_{self.m}, v_0..v_{self.m}, w_0..w_{self.m})")
        print(f"  Total polynomials:         {self.m_plus_1 * 3}")
        print(f"  Evaluation points:         {self.xs}")
        print(f"  Lagrange mode:             {self.lagrange_mode}")
        print(f"  T(x) = {poly_to_str(self.T)}")

    def print_polynomials(self):
        """Print all QAP polynomials."""
        print(f"\n  U polynomials (from A — left inputs):")
        for k in range(self.m_plus_1):
            print(f"    u_{k}(x) = {poly_to_str(self.U_polys[k])}")
        print(f"\n  V polynomials (from B — right inputs):")
        for k in range(self.m_plus_1):
            print(f"    v_{k}(x) = {poly_to_str(self.V_polys[k])}")
        print(f"\n  W polynomials (from C — outputs):")
        for k in range(self.m_plus_1):
            print(f"    w_{k}(x) = {poly_to_str(self.W_polys[k])}")


# ============================================================
#  PART 6: ELLIPTIC CURVE HELPERS
# ============================================================

def is_g1_point(point) -> bool:
    """Check if a point is on G1 (not G2)."""
    if point is None or point == Z1:
        return True
    if point == Z2:
        return False
    # G2 points have FQ2 coordinates (tuples), G1 has FQ (plain ints after conversion)
    try:
        return not isinstance(point[0], tuple)
    except:
        return True

def ec_mul(point, scalar: int):
    """Scalar multiplication on the elliptic curve: scalar * point."""
    scalar = scalar % curve_order
    if scalar == 0:
        return Z1 if is_g1_point(point) else Z2
    return multiply(point, scalar)

def ec_add(p1, p2):
    """Point addition on the elliptic curve."""
    return add(p1, p2)

def ec_neg(point):
    """Negate a point on the elliptic curve."""
    return neg(point)

def multi_ec_mul_add(scalars: List[int], points: list):
    """Compute Σ scalar_i * point_i (multi-scalar multiplication)."""
    result = None
    for s, pt in zip(scalars, points):
        s = s % curve_order
        if s == 0:
            continue
        term = multiply(pt, s)
        if result is None:
            result = term
        else:
            result = add(result, term)
    # Return identity if nothing was added
    if result is None:
        # Detect which group based on first point
        if points and points[0] is not None:
            return Z1  # default to G1 identity
        return Z1
    return result

def point_str(pt) -> str:
    """Short string representation of an EC point."""
    if pt is None or pt == Z1 or pt == Z2:
        return "O (infinity)"
    if isinstance(pt[0], tuple):
        # G2 point (has nested tuples)
        return f"G2({str(pt[0][0])[:8]}..., {str(pt[0][1])[:8]}...)"
    else:
        return f"G1({str(pt[0])[:8]}..., {str(pt[1])[:8]}...)"


# ============================================================
#  PART 7: TRUSTED SETUP
# ============================================================

class TrustedSetup:
    """
    Generates the Evaluation Key (EK) and Verification Key (VK)
    from the QAP polynomials.

    Toxic waste: τ, α_u, α_v, α_w, β
    """

    def __init__(self, qap: QAP, tau: Optional[int] = None):
        self.qap = qap

        # Generate toxic waste (or use provided tau for testing)
        print(f"\n{'='*60}")
        print(f"  TRUSTED SETUP")
        print(f"{'='*60}")

        self.tau   = tau if tau is not None else (secrets.randbelow(p - 1) + 1)
        self.alpha_u = secrets.randbelow(p - 1) + 1
        self.alpha_v = secrets.randbelow(p - 1) + 1
        self.alpha_w = secrets.randbelow(p - 1) + 1
        self.beta    = secrets.randbelow(p - 1) + 1

        print(f"\n  Toxic waste (MUST BE DESTROYED after setup):")
        print(f"    τ   = {self.tau}")
        print(f"    α_u = {self.alpha_u}")
        print(f"    α_v = {self.alpha_v}")
        print(f"    α_w = {self.alpha_w}")
        print(f"    β   = {self.beta}")

        # Generate keys (these use the toxic waste to create EC points)
        self.EK = self._generate_ek()
        self.VK = self._generate_vk()

        # === DESTROY TOXIC WASTE ===
        # In a real ceremony, the raw secret values are deleted after
        # key generation. Only the EC points (EK, VK) survive.
        # If anyone recovers τ, α_u, α_v, α_w, or β, they can forge proofs.
        print(f"\n  DESTROYING TOXIC WASTE...")
        print(f"    Deleting τ   = {self.tau}  →  None")
        print(f"    Deleting α_u = {self.alpha_u}  →  None")
        print(f"    Deleting α_v = {self.alpha_v}  →  None")
        print(f"    Deleting α_w = {self.alpha_w}  →  None")
        print(f"    Deleting β   = {self.beta}  →  None")
        self.tau = None
        self.alpha_u = None
        self.alpha_v = None
        self.alpha_w = None
        self.beta = None
        print(f"    Toxic waste destroyed! Only EK and VK remain.")
        print(f"    Neither the prover nor the verifier knows the secret values.")

    def _generate_ek(self) -> dict:
        """Generate the Evaluation Key."""
        print(f"\n  Generating Evaluation Key (EK)...")
        tau = self.tau
        d = self.qap.d
        m1 = self.qap.m_plus_1

        # Powers of τ on G1: [G1, τ·G1, τ²·G1, ..., τ^{d-1}·G1]
        tau_powers_g1 = [ec_mul(G1, pow(tau, i, p)) for i in range(d)]
        # Powers of τ on G2: [G2, τ·G2, τ²·G2, ..., τ^{d-1}·G2]
        tau_powers_g2 = [ec_mul(G2, pow(tau, i, p)) for i in range(d)]

        # Evaluate QAP polynomials at τ
        u_at_tau = [poly_eval(self.qap.U_polys[k], tau) for k in range(m1)]
        v_at_tau = [poly_eval(self.qap.V_polys[k], tau) for k in range(m1)]
        w_at_tau = [poly_eval(self.qap.W_polys[k], tau) for k in range(m1)]

        # u_i(τ)·G1, v_i(τ)·G1, v_i(τ)·G2, w_i(τ)·G1  for each wire i
        u_g1 = [ec_mul(G1, u_at_tau[k]) for k in range(m1)]
        v_g1 = [ec_mul(G1, v_at_tau[k]) for k in range(m1)]
        v_g2 = [ec_mul(G2, v_at_tau[k]) for k in range(m1)]
        w_g1 = [ec_mul(G1, w_at_tau[k]) for k in range(m1)]

        # α-shifted: [α_u · u_i(τ)]·G1, [α_v · v_i(τ)]·G1, [α_w · w_i(τ)]·G1
        alpha_u_g1 = [ec_mul(G1, f_mul(self.alpha_u, u_at_tau[k])) for k in range(m1)]
        alpha_v_g1 = [ec_mul(G1, f_mul(self.alpha_v, v_at_tau[k])) for k in range(m1)]
        alpha_w_g1 = [ec_mul(G1, f_mul(self.alpha_w, w_at_tau[k])) for k in range(m1)]

        # β combined: [β · (u_i(τ) + v_i(τ) + w_i(τ))]·G1
        beta_uvw_g1 = []
        for k in range(m1):
            combined = f_add(f_add(u_at_tau[k], v_at_tau[k]), w_at_tau[k])
            beta_uvw_g1.append(ec_mul(G1, f_mul(self.beta, combined)))

        # T(τ)·G1 powers for h(τ): [τ^i · T(τ)]·G1 for i = 0, ..., d
        # (d+1 elements to support ZK mode, where h(x) degree increases to d)
        t_at_tau = poly_eval(self.qap.T, tau)
        ht_g1 = [ec_mul(G1, f_mul(pow(tau, i, p), t_at_tau)) for i in range(d + 1)]

        # --- Zero-Knowledge extension elements ---
        # These allow the prover to add random δ · T(x) noise to l, r, o
        # without breaking the Knowledge of Exponent (KoE) or β checks.
        zk_t_g1       = ec_mul(G1, t_at_tau)                          # [T(τ)]_1
        zk_t_g2       = ec_mul(G2, t_at_tau)                          # [T(τ)]_2
        zk_alpha_u_t  = ec_mul(G1, f_mul(self.alpha_u, t_at_tau))     # [α_u · T(τ)]_1
        zk_alpha_v_t  = ec_mul(G1, f_mul(self.alpha_v, t_at_tau))     # [α_v · T(τ)]_1
        zk_alpha_w_t  = ec_mul(G1, f_mul(self.alpha_w, t_at_tau))     # [α_w · T(τ)]_1
        zk_beta_t     = ec_mul(G1, f_mul(self.beta, t_at_tau))        # [β · T(τ)]_1

        ek = {
            'tau_powers_g1': tau_powers_g1,
            'tau_powers_g2': tau_powers_g2,
            'u_g1': u_g1,
            'v_g1': v_g1,
            'v_g2': v_g2,
            'w_g1': w_g1,
            'alpha_u_g1': alpha_u_g1,
            'alpha_v_g1': alpha_v_g1,
            'alpha_w_g1': alpha_w_g1,
            'beta_uvw_g1': beta_uvw_g1,
            'ht_g1': ht_g1,
            # ZK extension elements
            'zk_t_g1': zk_t_g1,           # [T(τ)]_1
            'zk_t_g2': zk_t_g2,           # [T(τ)]_2
            'zk_alpha_u_t': zk_alpha_u_t,  # [α_u · T(τ)]_1
            'zk_alpha_v_t': zk_alpha_v_t,  # [α_v · T(τ)]_1
            'zk_alpha_w_t': zk_alpha_w_t,  # [α_w · T(τ)]_1
            'zk_beta_t': zk_beta_t,        # [β · T(τ)]_1
            # Store scalar values for debugging (in real protocol these would NOT be stored)
            '_u_at_tau': u_at_tau,
            '_v_at_tau': v_at_tau,
            '_w_at_tau': w_at_tau,
            '_t_at_tau': t_at_tau,
        }

        n_elements = (len(tau_powers_g1) + len(tau_powers_g2) +
                      len(u_g1) + len(v_g1) + len(v_g2) + len(w_g1) +
                      len(alpha_u_g1) + len(alpha_v_g1) + len(alpha_w_g1) +
                      len(beta_uvw_g1) + len(ht_g1) + 6)  # +6 for ZK elements
        print(f"    EK contains {n_elements} EC points total")
        print(f"      Powers of τ:     {len(tau_powers_g1)} on G1, {len(tau_powers_g2)} on G2")
        print(f"      u_i(τ)·G1:       {len(u_g1)} elements")
        print(f"      v_i(τ)·G1:       {len(v_g1)} elements")
        print(f"      v_i(τ)·G2:       {len(v_g2)} elements")
        print(f"      w_i(τ)·G1:       {len(w_g1)} elements")
        print(f"      α-shifted:       {len(alpha_u_g1) + len(alpha_v_g1) + len(alpha_w_g1)} elements (3 sets)")
        print(f"      β-combined:      {len(beta_uvw_g1)} elements")
        print(f"      h·T terms:       {len(ht_g1)} elements")
        print(f"      ZK elements:     6 (T(τ) on G1/G2, α·T(τ) x3, β·T(τ))")

        return ek

    def _generate_vk(self) -> dict:
        """Generate the Verification Key."""
        print(f"\n  Generating Verification Key (VK)...")

        vk = {
            'alpha_u_g2': ec_mul(G2, self.alpha_u),   # [α_u]_2
            'alpha_v_g2': ec_mul(G2, self.alpha_v),   # [α_v]_2
            'alpha_w_g2': ec_mul(G2, self.alpha_w),   # [α_w]_2
            'beta_g2':    ec_mul(G2, self.beta),       # [β]_2
            'beta_g1':    ec_mul(G1, self.beta),       # [β]_1 (for some checks)
            't_at_tau_g2': ec_mul(G2, poly_eval(self.qap.T, self.tau)),  # [T(τ)]_2
            'G2': G2,                                   # generator
        }

        print(f"    VK contains:")
        print(f"      [α_u]_2 = {point_str(vk['alpha_u_g2'])}")
        print(f"      [α_v]_2 = {point_str(vk['alpha_v_g2'])}")
        print(f"      [α_w]_2 = {point_str(vk['alpha_w_g2'])}")
        print(f"      [β]_2   = {point_str(vk['beta_g2'])}")
        print(f"      [T(τ)]_2 = {point_str(vk['t_at_tau_g2'])}")

        return vk


# ============================================================
#  PART 8: PROVER
# ============================================================

class Prover:
    """
    Generates a proof given the Evaluation Key and witness.

    Proof = 8 EC points:
      [l(τ)]_1, [r(τ)]_2, [o(τ)]_1,
      [l̂(τ)]_1, [r̂(τ)]_1, [ô(τ)]_1,
      [V_β]_1, [h(τ)]_1

    Zero-Knowledge mode:
      When zk=True, the prover adds random δ · T(x) noise to l, r, o.
      This randomizes the proof so the same witness produces different
      proofs each time, achieving formal zero-knowledge.
    """

    def __init__(self, qap: QAP, ek: dict):
        self.qap = qap
        self.ek = ek

    def prove(self, zk: bool = False) -> dict:
        """
        Generate a proof.

        Args:
            zk: if True, add random δ·T(x) blinding for zero-knowledge.
        """
        mode_str = "ZERO-KNOWLEDGE" if zk else "NON-ZK (deterministic)"
        print(f"\n{'='*60}")
        print(f"  PROVER ({mode_str})")
        print(f"{'='*60}")

        w = self.qap.r1cs.witness
        assert w is not None, "Witness required"
        m1 = self.qap.m_plus_1

        # Step 1: Compute h(x) in the clear
        # For ZK mode, we randomize l, r, o BEFORE computing h
        print(f"\n  Step 1: Compute polynomials and h(x) = p(x) / T(x)")

        # Build l(x), r(x), o(x) from witness
        l_poly = [0]
        r_poly = [0]
        o_poly = [0]
        for k in range(m1):
            wk = int(w[k]) % p
            if wk != 0:
                l_poly = poly_add(l_poly, poly_scalar_mul(self.qap.U_polys[k], wk))
                r_poly = poly_add(r_poly, poly_scalar_mul(self.qap.V_polys[k], wk))
                o_poly = poly_add(o_poly, poly_scalar_mul(self.qap.W_polys[k], wk))

        # ZK: add random δ · T(x) to each polynomial
        if zk:
            delta_u = secrets.randbelow(p - 1) + 1
            delta_v = secrets.randbelow(p - 1) + 1
            delta_w = secrets.randbelow(p - 1) + 1
            print(f"\n    ZK blinding factors (random, chosen by prover):")
            print(f"      δ_u = {delta_u}")
            print(f"      δ_v = {delta_v}")
            print(f"      δ_w = {delta_w}")

            T = self.qap.T
            l_poly = poly_add(l_poly, poly_scalar_mul(T, delta_u))
            r_poly = poly_add(r_poly, poly_scalar_mul(T, delta_v))
            o_poly = poly_add(o_poly, poly_scalar_mul(T, delta_w))
            print(f"    l(x) += δ_u · T(x),  r(x) += δ_v · T(x),  o(x) += δ_w · T(x)")
        else:
            delta_u = delta_v = delta_w = 0

        # Compute p(x) = l(x)·r(x) - o(x) and divide by T(x)
        px = poly_sub(poly_mul(l_poly, r_poly), o_poly)
        h_poly, remainder = poly_div(px, self.qap.T)
        is_zero = all(c % p == 0 for c in remainder)
        print(f"    h(x) degree: {poly_degree(h_poly)}, remainder zero: {is_zero}  {'PASS' if is_zero else 'FAIL'}")
        assert is_zero, "QAP divisibility failed!"

        # Step 2: Compute [l(τ)]_1 = Σ a_i · [u_i(τ)]_1
        print(f"\n  Step 2: Compute [l(τ)]_1 = Σ a_i · [u_i(τ)]_1")
        witness_ints = [int(w[k]) % p for k in range(m1)]
        l_g1 = multi_ec_mul_add(witness_ints, self.ek['u_g1'])
        if zk:
            # Add δ_u · [T(τ)]_1
            l_g1 = ec_add(l_g1, ec_mul(self.ek['zk_t_g1'], delta_u))
            print(f"    [l(τ)]_1 += δ_u · [T(τ)]_1  (ZK randomized)")
        print(f"    [l(τ)]_1 = {point_str(l_g1)}")

        # Step 3: Compute [r(τ)]_2 = Σ a_i · [v_i(τ)]_2
        print(f"\n  Step 3: Compute [r(τ)]_2 = Σ a_i · [v_i(τ)]_2")
        r_g2 = multi_ec_mul_add(witness_ints, self.ek['v_g2'])
        if zk:
            # Add δ_v · [T(τ)]_2
            r_g2 = ec_add(r_g2, ec_mul(self.ek['zk_t_g2'], delta_v))
            print(f"    [r(τ)]_2 += δ_v · [T(τ)]_2  (ZK randomized)")
        print(f"    [r(τ)]_2 = {point_str(r_g2)}")

        # Also compute [r(τ)]_1 for β check and Knowledge of Exponent (KoE)
        r_g1 = multi_ec_mul_add(witness_ints, self.ek['v_g1'])
        if zk:
            r_g1 = ec_add(r_g1, ec_mul(self.ek['zk_t_g1'], delta_v))

        # Step 4: Compute [o(τ)]_1 = Σ a_i · [w_i(τ)]_1
        print(f"\n  Step 4: Compute [o(τ)]_1 = Σ a_i · [w_i(τ)]_1")
        o_g1 = multi_ec_mul_add(witness_ints, self.ek['w_g1'])
        if zk:
            # Add δ_w · [T(τ)]_1
            o_g1 = ec_add(o_g1, ec_mul(self.ek['zk_t_g1'], delta_w))
            print(f"    [o(τ)]_1 += δ_w · [T(τ)]_1  (ZK randomized)")
        print(f"    [o(τ)]_1 = {point_str(o_g1)}")

        # Step 5: Compute [h(τ)·T(τ)]_1 from h(x) coefficients
        print(f"\n  Step 5: Compute [h(τ)·T(τ)]_1 from h(x) coefficients")
        h_coeffs = [c % p for c in h_poly]
        ht_g1 = multi_ec_mul_add(h_coeffs, self.ek['ht_g1'][:len(h_coeffs)])
        print(f"    [h(τ)·T(τ)]_1 = {point_str(ht_g1)}")

        # Step 6: Compute α-shifted terms (Knowledge of Exponent (KoE))
        print(f"\n  Step 6: Compute α-shifted terms (Knowledge of Exponent (KoE) proof)")
        l_hat_g1 = multi_ec_mul_add(witness_ints, self.ek['alpha_u_g1'])
        r_hat_g1 = multi_ec_mul_add(witness_ints, self.ek['alpha_v_g1'])
        o_hat_g1 = multi_ec_mul_add(witness_ints, self.ek['alpha_w_g1'])
        if zk:
            # Add δ · [α · T(τ)]_1 to each
            l_hat_g1 = ec_add(l_hat_g1, ec_mul(self.ek['zk_alpha_u_t'], delta_u))
            r_hat_g1 = ec_add(r_hat_g1, ec_mul(self.ek['zk_alpha_v_t'], delta_v))
            o_hat_g1 = ec_add(o_hat_g1, ec_mul(self.ek['zk_alpha_w_t'], delta_w))
            print(f"    l̂ += δ_u·[α_u·T(τ)]_1,  r̂ += δ_v·[α_v·T(τ)]_1,  ô += δ_w·[α_w·T(τ)]_1  (ZK)")
        print(f"    [l̂(τ)]_1 = {point_str(l_hat_g1)}")
        print(f"    [r̂(τ)]_1 = {point_str(r_hat_g1)}")
        print(f"    [ô(τ)]_1 = {point_str(o_hat_g1)}")

        # Step 7: Compute β term (same-witness)
        print(f"\n  Step 7: Compute [V_β]_1 (same-witness proof)")
        v_beta_g1 = multi_ec_mul_add(witness_ints, self.ek['beta_uvw_g1'])
        if zk:
            # Add (δ_u + δ_v + δ_w) · [β · T(τ)]_1
            delta_sum = f_add(f_add(delta_u, delta_v), delta_w)
            v_beta_g1 = ec_add(v_beta_g1, ec_mul(self.ek['zk_beta_t'], delta_sum))
            print(f"    V_β += (δ_u+δ_v+δ_w) · [β·T(τ)]_1  (ZK)")
        print(f"    [V_β]_1 = {point_str(v_beta_g1)}")

        # Assemble proof
        proof = {
            'l_g1': l_g1,           # [l(τ)]_1  ∈ G1
            'r_g2': r_g2,           # [r(τ)]_2  ∈ G2
            'o_g1': o_g1,           # [o(τ)]_1  ∈ G1
            'ht_g1': ht_g1,         # [h(τ)·T(τ)]_1  ∈ G1
            'l_hat_g1': l_hat_g1,   # [l̂(τ)]_1  ∈ G1  (Knowledge of Exponent (KoE) left)
            'r_hat_g1': r_hat_g1,   # [r̂(τ)]_1  ∈ G1  (Knowledge of Exponent (KoE) right)
            'o_hat_g1': o_hat_g1,   # [ô(τ)]_1  ∈ G1  (Knowledge of Exponent (KoE) output)
            'v_beta_g1': v_beta_g1, # [V_β]_1   ∈ G1  (same-witness)
            'r_g1': r_g1,           # [r(τ)]_1  ∈ G1  (for β check)
        }

        print(f"\n  Proof assembled: 8 EC points (7 on G1, 1 on G2)")
        if zk:
            print(f"  NOTE: Proof is randomized — same witness will produce different proof each time")
        return proof


# ============================================================
#  PART 9: VERIFIER
# ============================================================

class Verifier:
    """
    Verifies a proof using the Verification Key and pairings.

    5 checks:
      1. Divisibility:     e([l]_1, [r]_2) = e([o + h·T]_1, [1]_2)
      2. Knowledge of Exponent (KoE) left:         e([l]_1, [α_u]_2) = e([l̂]_1, [1]_2)
      3. Knowledge of Exponent (KoE) right:        e([r̂]_1, [1]_2) = e([r]_1, [α_v]_2)
      4. Knowledge of Exponent (KoE) output:       e([o]_1, [α_w]_2) = e([ô]_1, [1]_2)
      5. Same-witness (β): e([l + r + o]_1, [β]_2) = e([V_β]_1, [1]_2)
    """

    def __init__(self, vk: dict):
        self.vk = vk

    def verify(self, proof: dict) -> bool:
        """Run all verification checks."""
        print(f"\n{'='*60}")
        print(f"  VERIFIER")
        print(f"{'='*60}")

        all_pass = True

        # Check 1: Divisibility
        print(f"\n  Check 1: Divisibility")
        print(f"    e([l(τ)]_1, [r(τ)]_2) ?= e([o(τ) + h(τ)·T(τ)]_1, [1]_2)")
        c_g1 = ec_add(proof['o_g1'], proof['ht_g1'])  # [o + h·T]_1
        lhs = pairing(proof['r_g2'], proof['l_g1'])    # e([l]_1, [r]_2)
        rhs = pairing(G2, c_g1)                         # e([o + h·T]_1, [1]_2)
        check1 = lhs == rhs
        print(f"    Result: {'PASS' if check1 else 'FAIL'}")
        if not check1:
            all_pass = False

        # Check 2: Knowledge of Exponent (KoE) left
        print(f"\n  Check 2: Knowledge of Exponent (KoE) — Left (l was built from u_i polynomials)")
        print(f"    e([l(τ)]_1, [α_u]_2) ?= e([l̂(τ)]_1, [1]_2)")
        lhs = pairing(self.vk['alpha_u_g2'], proof['l_g1'])
        rhs = pairing(G2, proof['l_hat_g1'])
        check2 = lhs == rhs
        print(f"    Result: {'PASS' if check2 else 'FAIL'}")
        if not check2:
            all_pass = False

        # Check 3: Knowledge of Exponent (KoE) right
        print(f"\n  Check 3: Knowledge of Exponent (KoE) — Right (r was built from v_i polynomials)")
        print(f"    e([r(τ)]_1, [α_v]_2) ?= e([r̂(τ)]_1, [1]_2)")
        lhs = pairing(self.vk['alpha_v_g2'], proof['r_g1'])
        rhs = pairing(G2, proof['r_hat_g1'])
        check3 = lhs == rhs
        print(f"    Result: {'PASS' if check3 else 'FAIL'}")
        if not check3:
            all_pass = False

        # Check 4: Knowledge of Exponent (KoE) output
        print(f"\n  Check 4: Knowledge of Exponent (KoE) — Output (o was built from w_i polynomials)")
        print(f"    e([o(τ)]_1, [α_w]_2) ?= e([ô(τ)]_1, [1]_2)")
        lhs = pairing(self.vk['alpha_w_g2'], proof['o_g1'])
        rhs = pairing(G2, proof['o_hat_g1'])
        check4 = lhs == rhs
        print(f"    Result: {'PASS' if check4 else 'FAIL'}")
        if not check4:
            all_pass = False

        # Check 5: Same-witness (β)
        print(f"\n  Check 5: Same-witness — β check (same a_i used for l, r, o)")
        print(f"    e([l + r + o]_1, [β]_2) ?= e([V_β]_1, [1]_2)")
        lro_g1 = ec_add(ec_add(proof['l_g1'], proof['r_g1']), proof['o_g1'])
        lhs = pairing(self.vk['beta_g2'], lro_g1)
        rhs = pairing(G2, proof['v_beta_g1'])
        check5 = lhs == rhs
        print(f"    Result: {'PASS' if check5 else 'FAIL'}")
        if not check5:
            all_pass = False

        # Final result
        print(f"\n{'='*60}")
        if all_pass:
            print(f"  VERIFICATION RESULT: ALL 5 CHECKS PASSED — VALID PROOF")
        else:
            print(f"  VERIFICATION RESULT: FAILED — INVALID PROOF")
        print(f"{'='*60}")

        return all_pass


# ============================================================
#  PART 10: DEFAULT R1CS (for testing)
# ============================================================

def default_r1cs() -> R1CS:
    """
    Default R1CS for testing.
    Computes: out = 3x^2*y + 5xy - x - 2y + 3

    Flattened into multiplication gates:
      Gate 1: v1 = 3*x * x       →  (3x) * (x) = v1
      Gate 2: v2 = v1 * y        →  (v1) * (y) = v2
      Gate 3: out = ... * ...    →  (x) * (5y) = v2 + out + x + 2y - 3
                                     rearranged for R1CS format

    Witness vector: w = [1, out, x, y, v1, v2]
    (matching the RareSkills Week 9/10 homework)
    """
    A = np.array([
        [0, 0, 3, 0, 0, 0],   # Gate 1: left = 3x
        [0, 0, 0, 0, 1, 0],   # Gate 2: left = v1
        [0, 0, 1, 0, 0, 0],   # Gate 3: left = x
    ])

    B = np.array([
        [0, 0, 1, 0, 0, 0],   # Gate 1: right = x
        [0, 0, 0, 1, 0, 0],   # Gate 2: right = y
        [0, 0, 0, 5, 0, 0],   # Gate 3: right = 5y
    ])

    C = np.array([
        [0, 0, 0, 0, 1, 0],    # Gate 1: output = v1
        [0, 0, 0, 0, 0, 1],    # Gate 2: output = v2
        [-3, 1, 1, 2, 0, -1],  # Gate 3: output = -3 + out + x + 2y - v2
    ])

    # Pick values for x and y
    x_val = 2
    y_val = 3

    # Compute witness
    v1 = 3 * x_val * x_val         # 3 * 4 = 12
    v2 = v1 * y_val                 # 12 * 3 = 36
    out = 3 * x_val**2 * y_val + 5 * x_val * y_val - x_val - 2 * y_val + 3
    # = 36 + 30 - 2 - 6 + 3 = 61
    witness = np.array([1, out, x_val, y_val, v1, v2])

    print(f"\n  Default R1CS: out = 3x^2*y + 5xy - x - 2y + 3")
    print(f"  x = {x_val}, y = {y_val}")
    print(f"  v1 = 3*x*x = {v1}")
    print(f"  v2 = v1*y = {v2}")
    print(f"  out = {out}")
    print(f"  Witness = {list(witness)}")

    return R1CS(A, B, C, witness)


# ============================================================
#  PART 11: MAIN — RUN EVERYTHING
# ============================================================

def run_pinocchio(r1cs: Optional[R1CS] = None, lagrange_mode: str = "manual",
                  zk: bool = False):
    """
    Run the full Pinocchio protocol end-to-end.

    Args:
        r1cs: optional R1CS instance. If None, uses default.
        lagrange_mode: "manual" or "library"
        zk: if True, use zero-knowledge extension (random δ blinding)
    """
    zk_str = "ZERO-KNOWLEDGE" if zk else "non-ZK"
    print(f"\n{'#'*60}")
    print(f"  PINOCCHIO PROTOCOL ({zk_str})")
    print(f"  Lagrange mode: {lagrange_mode}")
    print(f"{'#'*60}")

    # Step 1: R1CS
    print(f"\n{'='*60}")
    print(f"  STEP 1: R1CS")
    print(f"{'='*60}")

    if r1cs is None:
        r1cs = default_r1cs()

    r1cs.print_matrices()

    print(f"\n  Validating R1CS constraints...")
    assert r1cs.validate(), "R1CS validation FAILED!"
    print(f"  R1CS validation PASSED!")

    # Step 2: QAP
    print(f"\n{'='*60}")
    print(f"  STEP 2: R1CS → QAP (Lagrange: {lagrange_mode})")
    print(f"{'='*60}")

    qap = QAP(r1cs, lagrange_mode=lagrange_mode)
    qap.print_stats()
    qap.print_polynomials()
    assert qap.verify_interpolation(), "QAP interpolation FAILED!"

    qap.verify_divisibility()

    # Step 3: Trusted Setup
    setup = TrustedSetup(qap)

    # Step 4: Prove
    prover = Prover(qap, setup.EK)
    proof = prover.prove(zk=zk)

    # Step 5: Verify
    verifier = Verifier(setup.VK)
    result = verifier.verify(proof)

    return result, proof


if __name__ == "__main__":
    import sys

    # ---- RUN 1: Manual Lagrange, non-ZK ----
    print("\n" + "#" * 60)
    print("  RUN 1: Manual Lagrange, NON-ZK")
    print("#" * 60)
    result_manual, proof_manual = run_pinocchio(lagrange_mode="manual", zk=False)

    # ---- RUN 2: Library Lagrange, non-ZK ----
    print("\n\n" + "#" * 60)
    print("  RUN 2: Library Lagrange, NON-ZK")
    print("#" * 60)
    result_library, proof_library = run_pinocchio(lagrange_mode="library", zk=False)

    # ---- RUN 3: Manual Lagrange, ZK ----
    print("\n\n" + "#" * 60)
    print("  RUN 3: Manual Lagrange, ZERO-KNOWLEDGE")
    print("#" * 60)
    result_zk1, proof_zk1 = run_pinocchio(lagrange_mode="manual", zk=True)

    # ---- RUN 4: Same witness, ZK again (should produce DIFFERENT proof) ----
    print("\n\n" + "#" * 60)
    print("  RUN 4: Manual Lagrange, ZERO-KNOWLEDGE (2nd time, same witness)")
    print("#" * 60)
    result_zk2, proof_zk2 = run_pinocchio(lagrange_mode="manual", zk=True)

    # ---- COMPARISON ----
    print("\n\n" + "=" * 60)
    print("  FINAL COMPARISON")
    print("=" * 60)
    print(f"  Run 1 (manual, non-ZK):     {'PASS' if result_manual else 'FAIL'}")
    print(f"  Run 2 (library, non-ZK):    {'PASS' if result_library else 'FAIL'}")
    print(f"  Run 3 (manual, ZK):         {'PASS' if result_zk1 else 'FAIL'}")
    print(f"  Run 4 (manual, ZK, 2nd):    {'PASS' if result_zk2 else 'FAIL'}")
    print(f"")
    print(f"  All verifications pass:     {all([result_manual, result_library, result_zk1, result_zk2])}")
    print(f"")

    # Show that ZK proofs differ (same witness, different proofs)
    zk_proofs_differ = proof_zk1['l_g1'] != proof_zk2['l_g1']
    print(f"  ZK proof 1 [l(τ)]_1 = {point_str(proof_zk1['l_g1'])}")
    print(f"  ZK proof 2 [l(τ)]_1 = {point_str(proof_zk2['l_g1'])}")
    print(f"  ZK proofs are different:    {zk_proofs_differ}")
    print(f"  (Same witness → different proof each time = zero-knowledge!)")
