# Pinocchio Protocol — Complete Breakdown

## The Big Picture

Pinocchio lets a **prover** convince a **verifier** that they correctly computed a function `F(u) = y`, without the verifier re-executing the computation. The pipeline is:

```
Function F  →  Arithmetic Circuit  →  R1CS  →  QAP  →  Cryptographic Protocol
```

---

## Notation Map: Paper vs Lecture

The Pinocchio paper and the RareSkills lecture (João Morais) use different variable names for the same things. This table maps between them:

| Concept | Paper notation | Lecture notation | Our code will use |
|---------|---------------|-----------------|-------------------|
| Secret evaluation point | `s` | `τ` (tau) | `tau` |
| Left QAP polynomials (cols of A) | `v_k(x)` | `u_i(x)` | `u_i(x)` |
| Right QAP polynomials (cols of B) | `w_k(x)` | `v_i(x)` | `v_i(x)` |
| Output QAP polynomials (cols of C) | `y_k(x)` | `w_i(x)` | `w_i(x)` |
| Combined left polynomial | `V(s)` | `l(τ)` | `l(tau)` |
| Combined right polynomial | `W(s)` | `r(τ)` | `r(tau)` |
| Combined output polynomial | `Y(s)` | `o(τ)` | `o(tau)` |
| α-shifted left | `α_v · V_mid` | `l̂(τ)` | `l_hat` |
| α-shifted right | `α_w · W_mid` | `r̂(τ)` | `r_hat` |
| α-shifted output | `α_y · Y_mid` | `ô(τ)` | `o_hat` |
| KoE shift for left | `α_v` | `α_u` | `alpha_u` |
| KoE shift for right | `α_w` | `α_v` | `alpha_v` |
| KoE shift for output | `α_y` | `α_w` | `alpha_w` |
| Same-coeff parameter | `β` | `β` | `beta` |
| Combined β term (proof element) | `Z` | `V` | `V_beta` |
| Target polynomial | `t(x)` | `T(x)` | `T(x)` |
| Quotient polynomial | `h(x)` | `h(x)` | `h(x)` |
| Witness values | `c_k` | `a_i` | `a_i` |
| Proof | `π` (8 elements) | `π` (8 elements) | `proof` |

**In our implementation, we will follow the lecture notation** (`l, r, o, u_i, v_i, w_i, τ, a_i`) since it's more intuitive:
- `l` = left, `r` = right, `o` = output (clear meaning)
- `u, v, w` for the three polynomial sets
- `τ` (tau) for the secret point
- `a_i` for witness values

---

## Step 1: Arithmetic Circuits

An arithmetic circuit over a field **F** consists of **wires** carrying field elements and **gates** doing addition or multiplication. Only **multiplication gates** matter for the QAP — addition gates are "free" (absorbed into the linear combinations feeding multiplication gates).

Example from the paper (Figure 2):

```
Inputs: c1, c2, c3, c4

        c1 + c2 = left input to gate g5
        c3      = right input to gate g5
        c5 = (c1 + c2) * c3          ← multiplication gate g5

        c5 * c4 = c6                 ← multiplication gate g6

Output: c6
```

---

## Step 2: R1CS (Rank-1 Constraint System)

### Variable Definitions

These variables are used throughout the rest of this document:

| Variable | Meaning | Example (Figure 2 circuit) |
|----------|---------|---------------------------|
| `m` | Total number of wires in the circuit (all inputs, outputs, and internal wires) | 6 (wires `c1, c2, c3, c4, c5, c6`) |
| `d` | Number of multiplication gates = number of R1CS equations (rows in A, B, C) | 2 (gates `g5, g6` = 2 R1CS rows) |
| `N` | Number of I/O wires (public inputs + outputs) | 5 (inputs `c1-c4`, output `c6`) |
| `I_mid` | Set of **internal** (non-I/O) wire indices: `{N+1, ..., m}` | `{5}` (just wire `c5`) |

The R1CS matrices have dimensions:
- **Rows** = `d` (one row per multiplication gate)
- **Columns** = `m + 1` (one column per wire, plus column 0 for the constant `1`)

The witness vector is: `c = [1, c1, c2, ..., c_m]` — length `m + 1`.

### Constraints

Each multiplication gate becomes one constraint of the form:

```
(left linear combination) × (right linear combination) = (output linear combination)
```

You get three matrices **A**, **B**, **C** (each of size `d × (m+1)`) such that for each gate `i`:

```
(A_i · c) × (B_i · c) = (C_i · c)
```

where `A_i`, `B_i`, `C_i` are row vectors. The witness vector includes a leading `1` for constants.

### Concrete Example

For the circuit above (2 multiplication gates, 6 wires), witness = `[1, c1, c2, c3, c4, c5, c6]`:

| Gate | A row (left inputs) | B row (right inputs) | C row (output) |
|------|--------------------|--------------------|---------------|
| g5: `(c1+c2) * c3 = c5` | `[0, 1, 1, 0, 0, 0, 0]` | `[0, 0, 0, 1, 0, 0, 0]` | `[0, 0, 0, 0, 0, 1, 0]` |
| g6: `c5 * c4 = c6` | `[0, 0, 0, 0, 0, 1, 0]` | `[0, 0, 0, 0, 1, 0, 0]` | `[0, 0, 0, 0, 0, 0, 1]` |

### Verification

For a valid assignment, **every** row must satisfy: `(A_i · c) × (B_i · c) = (C_i · c)`

For gate g5: `(1·c1 + 1·c2) × (1·c3) = (1·c5)` → `(c1+c2) × c3 = c5` ✓

---

## Step 3: QAP (Quadratic Arithmetic Program)

The QAP transforms R1CS from matrix equations into a **polynomial divisibility** check.

### Construction

1. **Assign roots to gates**: Each multiplication gate `g` gets a distinct root. We use the simplest choice: **gate 1 gets root 1, gate 2 gets root 2, ..., gate `d` gets root `d`**. So `r_1 = 1, r_2 = 2, ..., r_d = d`.

   The only requirement is that the roots are distinct elements of the field — any distinct values would work. We choose consecutive integers `1, 2, ..., d` because:
   - It's the simplest and most natural assignment
   - Lagrange interpolation through points `(1, y_1), (2, y_2), ..., (d, y_d)` is straightforward
   - No randomness or coordination needed — the roots are deterministic from the circuit structure

2. **Define the target polynomial**:
   ```
   t(x) = (x - 1)(x - 2)(x - 3) · · · (x - d)
   ```
   This has degree `d` (one linear factor per multiplication gate).

3. **For each wire `k`** (from 0 to `m`, so `m+1` wires total — matching the `m+1` columns of the R1CS matrices), define polynomials `v_k(x)`, `w_k(x)`, `y_k(x)` by **Lagrange interpolation** through the R1CS matrix values at these integer roots:
   - `v_k(i) = A[i][k]` for each gate `i = 1, ..., d` → column `k` of matrix A, read top to bottom
   - `w_k(i) = B[i][k]` for each gate `i = 1, ..., d` → column `k` of matrix B, read top to bottom
   - `y_k(i) = C[i][k]` for each gate `i = 1, ..., d` → column `k` of matrix C, read top to bottom

   In other words: **each column of A becomes one `v_k` polynomial, each column of B becomes one `w_k` polynomial, each column of C becomes one `y_k` polynomial**. The interpolation points are `(1, A[1][k]), (2, A[2][k]), ..., (d, A[d][k])`.

### The QAP Divisibility Condition

Now we combine all the per-wire polynomials into one big polynomial `p(x)` using the **witness values** as coefficients.

Recall from Step 2:
- The witness vector is `c = [1, c_1, c_2, ..., c_m]` — these are the actual wire values from executing the circuit
- `c_0 = 1` (the constant wire, always 1)
- `c_1, ..., c_N` are the I/O wire values (public inputs and outputs)
- `c_{N+1}, ..., c_m` are the internal wire values

And from Step 3 above:
- `v_0(x)` is the polynomial from **column 0** of matrix A (the constant wire's left-input contribution)
- `v_k(x)` is the polynomial from **column k** of matrix A (wire k's left-input contribution)
- Similarly `w_k(x)` from column k of B, and `y_k(x)` from column k of C

We build three combined polynomials — one for left inputs, one for right inputs, one for outputs — by weighting each wire's polynomial by that wire's actual value:

```
V(x) = v_0(x) + c_1·v_1(x) + c_2·v_2(x) + ... + c_m·v_m(x)    ← total left input polynomial
W(x) = w_0(x) + c_1·w_1(x) + c_2·w_2(x) + ... + c_m·w_m(x)    ← total right input polynomial
Y(x) = y_0(x) + c_1·y_1(x) + c_2·y_2(x) + ... + c_m·y_m(x)    ← total output polynomial
```

Note: `v_0(x)` is NOT multiplied by any coefficient because `c_0 = 1` (it's the constant wire).

Then define:

```
p(x) = V(x) · W(x) - Y(x)
     = (v_0(x) + Σ c_k · v_k(x)) · (w_0(x) + Σ c_k · w_k(x)) - (y_0(x) + Σ c_k · y_k(x))
```

where the sums `Σ` run from `k = 1` to `k = m` (all wires except the constant).

> **The assignment is valid if and only if `t(x)` divides `p(x)`**, i.e., there exists `h(x)` such that:
>
> ```
> p(x) = h(x) · t(x)
> ```

### Why This Works

At each root `r_g`, the divisibility forces `p(r_g) = 0`, which means:

```
(left inputs to gate g) × (right inputs to gate g) = (output of gate g)
```

This is exactly the R1CS constraint for gate `g`. So the single polynomial divisibility check simultaneously verifies **all** gates at once.

### QAP Sizes

- QAP size `m` = total wires (including I/O)
- QAP degree `d` = number of multiplication gates
- Each polynomial set `V`, `W`, `Y` has `m+1` polynomials, each of degree at most `d`

### Concrete QAP Example (from Figure 2)

For our 2-gate circuit, choose roots `r_5, r_6` (one per multiplication gate `g5, g6`).

Recall the R1CS matrices (read **column-wise** to get each wire's polynomial):

```
         wire:  1   c1  c2  c3  c4  c5  c6
A (left):
  gate g5:    [ 0,  1,  1,  0,  0,  0,  0 ]    ← left of g5 = c1 + c2
  gate g6:    [ 0,  0,  0,  0,  0,  1,  0 ]    ← left of g6 = c5

B (right):
  gate g5:    [ 0,  0,  0,  1,  0,  0,  0 ]    ← right of g5 = c3
  gate g6:    [ 0,  0,  0,  0,  1,  0,  0 ]    ← right of g6 = c4

C (output):
  gate g5:    [ 0,  0,  0,  0,  0,  1,  0 ]    ← output of g5 = c5
  gate g6:    [ 0,  0,  0,  0,  0,  0,  1 ]    ← output of g6 = c6
```

Now read each **column** to get the polynomial evaluation points for that wire:

**V polynomials** (from A matrix columns — encode left inputs):

| Polynomial | `v_k(r_5)` | `v_k(r_6)` | Meaning |
|-----------|------------|------------|---------|
| `v_0(x)` | 0 | 0 | constant wire: not a left input to either gate |
| `v_1(x)` | 1 | 0 | wire c1 contributes to left of g5 (with coeff 1), not g6 |
| `v_2(x)` | 1 | 0 | wire c2 contributes to left of g5 (with coeff 1), not g6 |
| `v_3(x)` | 0 | 0 | wire c3 is NOT a left input to any gate |
| `v_4(x)` | 0 | 0 | wire c4 is NOT a left input to any gate |
| `v_5(x)` | 0 | 1 | wire c5 contributes to left of g6 (with coeff 1), not g5 |
| `v_6(x)` | 0 | 0 | wire c6 is NOT a left input to any gate |

**W polynomials** (from B matrix columns — encode right inputs):

| Polynomial | `w_k(r_5)` | `w_k(r_6)` | Meaning |
|-----------|------------|------------|---------|
| `w_0(x)` | 0 | 0 | constant wire: not a right input |
| `w_1(x)` | 0 | 0 | c1 not a right input |
| `w_2(x)` | 0 | 0 | c2 not a right input |
| `w_3(x)` | 1 | 0 | c3 is right input to g5 |
| `w_4(x)` | 0 | 1 | c4 is right input to g6 |
| `w_5(x)` | 0 | 0 | c5 not a right input |
| `w_6(x)` | 0 | 0 | c6 not a right input |

**Y polynomials** (from C matrix columns — encode outputs):

| Polynomial | `y_k(r_5)` | `y_k(r_6)` | Meaning |
|-----------|------------|------------|---------|
| `y_0(x)` | 0 | 0 | constant wire: not an output |
| `y_1(x)` | 0 | 0 | c1 not an output |
| `y_2(x)` | 0 | 0 | c2 not an output |
| `y_3(x)` | 0 | 0 | c3 not an output |
| `y_4(x)` | 0 | 0 | c4 not an output |
| `y_5(x)` | 1 | 0 | c5 is output of g5 |
| `y_6(x)` | 0 | 1 | c6 is output of g6 |

Each polynomial is degree 1 (interpolated through 2 points). The target polynomial is:
```
t(x) = (x - r_5)(x - r_6)    degree 2
```

Note the **extreme sparsity** — most polynomials are zero at most roots. The protocol exploits this for efficiency.

---

## How Individual Constraints Are Validated

This is the core mechanism that makes the QAP work. Understanding it deeply is essential for implementation.

### The Column-to-Polynomial Mapping

The R1CS has three matrices `A` (left), `B` (right), `C` (output), each of size `d × (m+1)` where `d` = number of gates, `m` = number of wires.

The QAP reads these matrices **column by column**, not row by row:

```
R1CS matrix A:                              QAP polynomials V:

         wire_0  wire_1  wire_2  ...            v_0(x)  v_1(x)  v_2(x)  ...
gate 1 [  a00     a01     a02   ... ]
gate 2 [  a10     a11     a12   ... ]       v_k(r_i) = A[i][k]
  ...
gate d [  ad0     ad1     ad2   ... ]
  ↓        ↓       ↓       ↓
  roots   col 0   col 1   col 2              Each column becomes one polynomial
  r_1..r_d                                    interpolated through (r_i, A[i][k])
```

- **Column `k` of matrix `A`** becomes polynomial `v_k(x)`, interpolated so that `v_k(r_i) = A[i][k]`
- **Column `k` of matrix `B`** becomes polynomial `w_k(x)`, interpolated so that `w_k(r_i) = B[i][k]`
- **Column `k` of matrix `C`** becomes polynomial `y_k(x)`, interpolated so that `y_k(r_i) = C[i][k]`

### How Evaluating at a Root Recovers One Gate's Constraint

When you evaluate the full QAP polynomial `p(x)` at root `r_g` (the root for gate `g`):

```
V(r_g) = v_0(r_g) + Σ_k c_k · v_k(r_g)
       = v_0(r_g) + Σ_k c_k · A[g][k]
       = A_g · c                            ← this is exactly the LEFT side of gate g

W(r_g) = w_0(r_g) + Σ_k c_k · w_k(r_g)
       = w_0(r_g) + Σ_k c_k · B[g][k]
       = B_g · c                            ← this is exactly the RIGHT side of gate g

Y(r_g) = y_0(r_g) + Σ_k c_k · y_k(r_g)
       = y_0(r_g) + Σ_k c_k · C[g][k]
       = C_g · c                            ← this is exactly the OUTPUT of gate g
```

Therefore:

```
p(r_g) = V(r_g) · W(r_g) - Y(r_g)
       = (A_g · c) · (B_g · c) - (C_g · c)
```

**This is zero if and only if the R1CS constraint for gate `g` is satisfied!**

### From Individual Checks to One Divisibility Check

Since `t(x) = ∏_g (x - r_g)`, the polynomial `t(x)` divides `p(x)` if and only if `p(r_g) = 0` for **every** gate `g`. This means:

```
t(x) | p(x)
  ⟺  p(r_g) = 0 for all g = 1, ..., d
  ⟺  (A_g · c)(B_g · c) = (C_g · c) for all g = 1, ..., d
  ⟺  ALL R1CS constraints are satisfied simultaneously
```

**One polynomial divisibility check replaces `d` separate constraint checks.**

### Worked Example: Checking Gate g5

Using the circuit `c5 = (c1 + c2) * c3`, with concrete values `c1=2, c2=3, c3=4`:
- `c5 = (2+3) * 4 = 20`

Evaluate at root `r_5`:
```
V(r_5) = c1 · v_1(r_5) + c2 · v_2(r_5) + c3 · v_3(r_5) + c4 · v_4(r_5) + c5 · v_5(r_5) + c6 · v_6(r_5)
       = 2 · 1         + 3 · 1         + 4 · 0         + ? · 0         + 20 · 0        + ? · 0
       = 5                                  ← left input = c1 + c2 = 2 + 3 = 5 ✓

W(r_5) = c1 · w_1(r_5) + c2 · w_2(r_5) + c3 · w_3(r_5) + ...
       = 2 · 0         + 3 · 0         + 4 · 1         + ...
       = 4                                  ← right input = c3 = 4 ✓

Y(r_5) = ... + c5 · y_5(r_5) + ...
       = ... + 20 · 1        + ...
       = 20                                 ← output = c5 = 20 ✓

p(r_5) = 5 · 4 - 20 = 0 ✓                  ← constraint satisfied!
```

### Worked Example: Checking Gate g6

Using `c6 = c5 * c4`, with `c5=20, c4=7`:
- `c6 = 20 * 7 = 140`

Evaluate at root `r_6`:
```
V(r_6) = ... + c5 · v_5(r_6) + ...
       = ... + 20 · 1        + ...
       = 20                                 ← left input = c5 = 20 ✓

W(r_6) = ... + c4 · w_4(r_6) + ...
       = ... + 7 · 1         + ...
       = 7                                  ← right input = c4 = 7 ✓

Y(r_6) = ... + c6 · y_6(r_6) + ...
       = ... + 140 · 1       + ...
       = 140                                ← output = c6 = 140 ✓

p(r_6) = 20 · 7 - 140 = 0 ✓               ← constraint satisfied!
```

### What If the Prover Cheats?

Suppose the prover claims `c5 = 19` (wrong — should be 20):

```
p(r_5) = (2+3) · 4 - 19 = 20 - 19 = 1 ≠ 0    ← FAILS!
```

Now `p(x)` does NOT have `r_5` as a root, so `(x - r_5)` does not divide `p(x)`, so `t(x)` does not divide `p(x)`, so no valid `h(x)` exists. The prover cannot construct a valid proof.

### Why the Prover Can't Bypass This

The prover never learns the secret evaluation point `s`. They can only compute `g^{v(s)}`, `g^{w(s)}`, `g^{h(s)}` using the encrypted evaluation key elements. If `t(x)` does not divide `p(x)`, then `h(x) = p(x)/t(x)` is not a polynomial — it has a non-zero remainder. The prover would need to know `s` to fake the relationship `p(s) = h(s) · t(s)`, which is computationally infeasible under the **q-PDH assumption**.

**What is q-PDH?** The q-Power Diffie-Hellman assumption says: given the group elements `g, g^s, g^{s^2}, ..., g^{s^q}` (powers of a secret `s` "in the exponent"), it is computationally infeasible to compute `g^{s^{q+1}}` — the next power that wasn't provided.

Why this matters for Pinocchio: during trusted setup, the evaluation key contains `g^{s^0}, g^{s^1}, ..., g^{s^d}` (powers up to degree `d`, the QAP degree). A cheating prover who wants to fake `p(s) = h(s) · t(s)` would need to evaluate arbitrary polynomials at `s` in the exponent. But they can only build polynomials up to degree `d` using the given powers. If `t(x)` does NOT divide `p(x)`, the "quotient" `h(x) = p(x)/t(x)` would have terms beyond degree `d` (or be a rational function, not a polynomial at all). Computing `g^{s^{d+1}}` or higher is exactly what q-PDH says is impossible. So the prover is stuck — they can't produce a valid `g^{h(s)}` for a fake witness.

### Visual Summary

```
R1CS (d constraints):              QAP (1 divisibility check):

Gate 1: (A_1·c)(B_1·c) = C_1·c    p(r_1) = 0  ←  (x-r_1) | p(x)
Gate 2: (A_2·c)(B_2·c) = C_2·c    p(r_2) = 0  ←  (x-r_2) | p(x)
  ...                               ...              ...
Gate d: (A_d·c)(B_d·c) = C_d·c    p(r_d) = 0  ←  (x-r_d) | p(x)
─────────────────────────────      ─────────────────────────────────
ALL satisfied                      t(x) = ∏(x-r_i) divides p(x)
  ⟺                                 ⟺
                                   ∃ h(x) such that p(x) = h(x)·t(x)
```

---

## How Pairings Validate Individual V, W, Y Components

The QAP gives us the *mathematical* check (`t(x) | p(x)`), but in the protocol the verifier never sees the polynomials in the clear — everything is hidden in group elements. The pairings are doing three distinct jobs, each protecting a different aspect of the individual `L_i` (left), `R_i` (right), and `O_i` (output) components.

### Job 1: Divisibility Pairing — "Did L × R = O at every gate?"

Using bracket notation: `[x]_1` means "x on G1", `[x]_2` means "x on G2".

The verifier sees the proof elements and checks:

```
e( [l(τ)]_1,  [r(τ)]_2 )  =  e( [o(τ) + h(τ)·T(τ)]_1,  [1]_2 )
      G1         G2                    G1                   G2
```

Expanding using the bilinear property (`e([a]_1, [b]_2) = e(G1, G2)^{a·b}`):

```
LHS = e(G1, G2)^{ l(τ) · r(τ) }

RHS = e(G1, G2)^{ o(τ) + h(τ)·T(τ) }
```

Setting LHS = RHS:

```
l(τ) · r(τ) = o(τ) + h(τ) · T(τ)
l(τ) · r(τ) - o(τ) = h(τ) · T(τ)
```

This is the QAP divisibility check at the secret point `τ`. By Schwartz-Zippel, if this holds at a random `τ` then `T(x) | p(x)` with overwhelming probability, meaning **every individual gate constraint is satisfied**.

### Job 2: Span Pairings (KoE / α checks) — "Were individual u_i, v_i, w_i used correctly?"

A cheating prover might try to use arbitrary polynomials instead of valid linear combinations of the `u_i(x)` polynomials from the evaluation key. The α-shift technique prevents this.

During setup, for each `[u_i(τ)]_1` in the EK, the setup also includes `[α_u · u_i(τ)]_1`. If the prover honestly computes:

```
[l(τ)]_1   = Σ a_i · [u_i(τ)]_1               ∈ G1   — using EK elements
[l̂(τ)]_1   = Σ a_i · [α_u · u_i(τ)]_1         ∈ G1   — using α-shifted EK elements
```

then `l̂(τ) = α_u · l(τ)`. The verifier checks this via pairing:

```
e( [l(τ)]_1,   [α_u]_2 )  =  e( [l̂(τ)]_1,   [1]_2 )
      G1          G2               G1           G2

LHS = e(G1, G2)^{ l(τ) · α_u }
RHS = e(G1, G2)^{ l̂(τ) }
```

These are equal only if `l̂(τ) = α_u · l(τ)`. If the prover used any polynomial NOT in the span of `{u_i(x)}`, they couldn't produce the matching α-shifted version (they don't know `α_u`).

**This is done separately for left, right, and output** — three pairings total:

```
e( [l(τ)]_1,  [α_u]_2 )  =  e( [l̂(τ)]_1,  [1]_2 )    ← left built from u_i polys
      G1         G2               G1          G2

e( [r̂(τ)]_1,  [1]_2 )  =  e( [r(τ)]_1,  [α_v]_2 )    ← right built from v_i polys
      G1         G2              G1          G2

e( [o(τ)]_1,  [α_w]_2 )  =  e( [ô(τ)]_1,  [1]_2 )    ← output built from w_i polys
      G1         G2               G1          G2
```

**What this means for individual constraints**: each `u_i(τ)` encodes wire `i`'s contribution to the LEFT side of every gate (via `u_i(1), u_i(2), ...`). The KoE check ensures the prover used exactly these `u_i` polynomials — and therefore the correct per-gate left-input contributions — rather than fabricated ones.

### Job 3: Same-Coefficients Pairing (β check) — "Same a_i across l, r, o?"

Even if l, r, o are each individually in the correct span, a cheating prover could use **different** coefficients:

```
l = Σ a_i · u_i(τ)     ← using coefficients a_i
r = Σ b_i · v_i(τ)     ← using DIFFERENT coefficients b_i  ← CHEATING!
o = Σ d_i · w_i(τ)     ← using DIFFERENT coefficients d_i  ← CHEATING!
```

This could satisfy divisibility with a bogus witness. The β term prevents it.

During setup, the EK contains **combined** elements for each wire `i`:

```
[β · (u_i(τ) + v_i(τ) + w_i(τ))]_1       ∈ G1
```

The prover computes `[V_β]_1 = Σ a_i · [β · (u_i(τ) + v_i(τ) + w_i(τ))]_1`. If the same `a_i` were used:

```
[V_β]_1 = [β · (l(τ) + r(τ) + o(τ))]_1       ∈ G1
```

The verifier checks:

```
e( [l(τ) + r(τ) + o(τ)]_1,   [β]_2 )  =  e( [V_β]_1,   [1]_2 )
              G1                G2              G1          G2

LHS = e(G1, G2)^{ β · (l + r + o) }
RHS = e(G1, G2)^{ V_β }
```

These are equal only if `V_β = β · (l + r + o)`, which only works if the same `a_i` coefficients were used. The prover can't mix-and-match because they never learn `β` separately — only the combined per-wire elements.

### Summary: Three Layers of Protection for Individual Constraints

```
Layer 1 — Divisibility pairing:
  "V(s)·W(s) - Y(s) = h(s)·t(s)"
  Ensures: (Left × Right = Output) at every gate simultaneously

Layer 2 — Span pairings (α):
  "V_mid is built from {v_k}, W_mid from {w_k}, Y_mid from {y_k}"
  Ensures: each individual wire's contribution to left/right/output
           matches the circuit structure encoded in the QAP polynomials

Layer 3 — Same-coefficient pairing (β):
  "same c_k used across V, W, Y"
  Ensures: wire k carries the SAME value whether it appears as
           a left input, right input, or output across different gates
```

All three are needed. Without any one of them, a cheating prover can fabricate a valid-looking proof for a false statement.

---

## Step 4: The Cryptographic Protocol

This is where the two protocols diverge.

### Common Foundation: Bilinear Pairings

Both protocols use an elliptic curve with a bilinear map `e: G × G → G_T` where:

```
e(g^a, g^b) = e(g, g)^{ab}
```

This lets you **"multiply in the exponent"** — check that polynomials evaluated at a secret point satisfy the divisibility, without revealing the secret point or the witness.

**Key insight**: If the prover knows `v(s)`, `w(s)`, `y(s)`, `h(s)` (polynomial evaluations at secret `s`), they put these "in the exponent" as `g^{v(s)}`, etc. The verifier checks the relationship using pairings.

---

## Building Up the Protocol (Lecture Progression)

The lecture builds Pinocchio in layers. This is how we'll implement it too.

### Layer 0: The Unsafe Protocol (just divisibility — no KoE, no β)

This is what we covered in Week 10. It only checks that `left × right = output + h·T` but has NO protection against the prover using fake polynomials or mismatched witnesses.

**Important: G1 vs G2 assignment.** We use an asymmetric pairing `e: G1 × G2 → G_T`. The convention is:
- Left (`l`) and output (`o`) live on **G1**
- Right (`r`) lives on **G2**
- The pairing always takes one G1 element and one G2 element, producing a G_T element
- Multiplication of pairing results happens **in G_T**

**Key generation** — toxic waste: `τ` only
```
EK:  [τ^{n-1}·G1, τ^{n-2}·G1, ..., τ·G1, G1]     — powers of τ on G1
     [τ^{n-1}·G2, τ^{n-2}·G2, ..., τ·G2, G2]     — powers of τ on G2
     [τ^{n-2}·T(τ)·G1, ..., τ·T(τ)·G1, T(τ)·G1]  — for computing h(τ)·T(τ) on G1
```

**Compute proof** — prover knows witness `a_i` and uses EK:
```
l(τ)·G1 = Σ a_i · u_i(τ)·G1             A = l(τ)·G1              ∈ G1
r(τ)·G2 = Σ a_i · v_i(τ)·G2             B = r(τ)·G2              ∈ G2
o(τ)·G1 = Σ a_i · w_i(τ)·G1             C = o(τ)·G1 + h(τ)T(τ)·G1  ∈ G1
```

**Verify** — just one pairing check:
```
e(A, B) = e(C, G2)

expanded:
e(l(τ)·G1, r(τ)·G2) = e(o(τ)·G1 + h(τ)·T(τ)·G1, G2)
    ↑ G1      ↑ G2         ↑ G1                    ↑ G2
    └──── G_T ────┘         └────────── G_T ──────────┘

Both sides ∈ G_T  ✓
```

This checks `l(τ) · r(τ) = o(τ) + h(τ)·T(τ)` which is the QAP divisibility.

**Problem**: A cheating prover can use arbitrary polynomials (not from the QAP) or different witnesses for l, r, and o.

### Layer 1: Add KoE Checks (α-shift — proves honest polynomial usage)

We add three α parameters to toxic waste: `α_u, α_v, α_w`.

**Extra EK elements** (for each wire i):
```
α_u · u_i(τ)·G1        ∈ G1     — α-shifted left polys
α_v · v_i(τ)·G1        ∈ G1     — α-shifted right polys (on G1, NOT G2)
α_w · w_i(τ)·G1        ∈ G1     — α-shifted output polys
```

**Extra proof elements** — prover also computes:
```
l̂(τ)·G1 = Σ a_i · α_u · u_i(τ)·G1       ∈ G1   — α-shifted left
r̂(τ)·G1 = Σ a_i · α_v · v_i(τ)·G1       ∈ G1   — α-shifted right (on G1 for verification!)
ô(τ)·G1 = Σ a_i · α_w · w_i(τ)·G1       ∈ G1   — α-shifted output
```

**Extra VK elements**: `α_u·G2, α_v·G2, α_w·G2` (on G2, so they pair with G1 proof elements)

**Extra verification** — 3 KoE pairing checks:
```
e(l(τ)·G1,  α_u·G2) = e(l̂(τ)·G1,  G2)       ← left was built from u_i polynomials
   ↑ G1      ↑ G2       ↑ G1       ↑ G2
   └── G_T ──┘          └── G_T ──┘
   Both sides ∈ G_T  ✓

e(r̂(τ)·G1,  G2) = e(r(τ)·G1,  α_v·G2)       ← right was built from v_i polynomials
   ↑ G1      ↑ G2    ↑ G1       ↑ G2
   Both sides ∈ G_T  ✓

e(o(τ)·G1,  α_w·G2) = e(ô(τ)·G1,  G2)       ← output was built from w_i polynomials
   ↑ G1      ↑ G2       ↑ G1       ↑ G2
   Both sides ∈ G_T  ✓
```

Note: for the KoE checks, we need the `r̂` element on **G1** (not G2), even though `r` itself is on G2 for the divisibility check. This is why the EK provides `v_i(τ)` on both G1 and G2.

**Still vulnerable**: prover could use DIFFERENT `a_i` values for l, r, and o.

### Layer 2: Add β Check (proves same witness across l, r, o)

We add `β` to toxic waste.

**Extra EK element** (for each wire i):
```
β · (u_i(τ) + v_i(τ) + w_i(τ)) · G1     ∈ G1   — combined β term
```

**Extra proof element** — prover computes:
```
V_β = Σ a_i · β · (u_i(τ) + v_i(τ) + w_i(τ)) · G1     ∈ G1
```

If the SAME `a_i` were used for all three, then:
```
V_β = β · (l(τ) + r(τ) + o(τ)) · G1
```

**Extra VK element**: `β·G2` (on G2, to pair with V_β on G1)

**Extra verification** — 1 pairing check:
```
e(l(τ)·G1 + r(τ)·G1 + o(τ)·G1,  β·G2)  =  e(V_β,  G2)
           ↑ G1                   ↑ G2       ↑ G1    ↑ G2
           └────────── G_T ──────────┘        └── G_T ──┘
           Both sides ∈ G_T  ✓
```

Note: for this check we need `r(τ)` on **G1** as well (not just G2). So the prover must compute `r(τ)` on both curves.

This confirms `β · (l + r + o) = V_β`, which only works if the same `a_i` coefficients were used.

### Final Protocol: All layers combined

**Toxic waste**: `τ, α_u, α_v, α_w, β`

**Proof** = 8 EC points:
```
l(τ)·G1                              ∈ G1   — left combined polynomial
r(τ)·G2                              ∈ G2   — right combined polynomial
o(τ)·G1                              ∈ G1   — output combined polynomial
l̂(τ)·G1                              ∈ G1   — α-shifted left (KoE)
r̂(τ)·G1                              ∈ G1   — α-shifted right (KoE)
ô(τ)·G1                              ∈ G1   — α-shifted output (KoE)
V_β·G1                               ∈ G1   — combined β term (same-witness)
h(τ)·G1                              ∈ G1   — quotient polynomial
```

Note: 7 elements on G1, 1 element on G2.

**Verification** = 5 checks (all produce G_T on both sides):
```
1. Divisibility:
   e(l·G1, r·G2)  =  e(o·G1 + h·T·G1,  G2)
      G_T                  G_T                          result ∈ G_T  ✓

2. KoE left:
   e(l·G1,  α_u·G2)  =  e(l̂·G1,  G2)
      G_T                   G_T                         result ∈ G_T  ✓

3. KoE right:
   e(r̂·G1,  G2)  =  e(r·G1,  α_v·G2)
      G_T               G_T                             result ∈ G_T  ✓

4. KoE output:
   e(o·G1,  α_w·G2)  =  e(ô·G1,  G2)
      G_T                   G_T                         result ∈ G_T  ✓

5. Same-witness (β):
   e(l·G1 + r·G1 + o·G1,  β·G2)  =  e(V_β·G1,  G2)
              G_T                        G_T             result ∈ G_T  ✓
```

---

## Protocol 1 (GGPR-based, Section 2.3) — Strong QAP Required

This is the original GGPR protocol that Pinocchio starts from.

### KeyGen

Choose random secret values ("toxic waste"):
```
s, α, β_v, β_w, β_y, γ  ←  F
```

**Evaluation Key (EK)** — given to the prover:
- `{g^{v_k(s)}}` for `k ∈ I_mid` (internal wires only)
- `{g^{w_k(s)}}` for `k ∈ [m]`
- `{g^{y_k(s)}}` for `k ∈ [m]`
- α-shifted versions: `{g^{α·v_k(s)}}`, `{g^{α·w_k(s)}}`, `{g^{α·y_k(s)}}`
- β terms: `{g^{β_v·v_k(s)}}`, `{g^{β_w·w_k(s)}}`, `{g^{β_y·y_k(s)}}`
- Powers of s: `{g^{s^i}}` for `i ∈ [d]`

**Verification Key (VK)** — public:
- `g^1, g^α, g^γ, g^{β_v·γ}, g^{β_w·γ}, g^{t(s)}`
- `{g^{v_k(s)}}` for `k ∈ [N]` (I/O wires only)
- `g^{v_0(s)}, g^{w_0(s)}, g^{y_0(s)}`

### Compute (Prover)

1. Evaluate the circuit to get all wire values `{c_k}`
2. Compute the linear combinations in the exponent:
   - `g^{v_mid(s)}` where `v_mid(s) = Σ_{k∈I_mid} c_k · v_k(s)`
   - Similarly for `w(s)`, `y(s)`
3. Solve for `h(x) = p(x) / t(x)` and compute `g^{h(s)}`
4. Assemble the proof:

```
π = ( g^{v_mid(s)},  g^{w(s)},  g^{y(s)},  g^{h(s)},
      g^{α·v_mid(s)}, g^{α·w(s)}, g^{α·y(s)},
      g^{β_v·v(s) + β_w·w(s) + β_y·y(s)} )
```

**→ 8-9 group elements**

### Verify

1. **Divisibility check** (3 pairings): verify that `V(s) · W(s) - Y(s) = h(s) · t(s)`
2. **Linear combination checks** (8 pairings for α terms): check that `v`, `w`, `y` are in their appropriate spans
3. **Same-coefficients check**: using β terms, verify the same `c_k` values were used across `V`, `W`, `Y`

**Problem:** Requires a **strong QAP**, which triples the degree (`3d + 2N`), making everything ~3x more expensive.

---

## Protocol 2 (Pinocchio's Improvement, Section 3.1) — Regular QAP

This is Pinocchio's main contribution and the protocol we will implement.

### Key Innovation

Instead of using a strong QAP (which triples the polynomial degree), Protocol 2 uses a **regular QAP** with separate generators `g_v, g_w, g_y` and a clever combined `Z` term to enforce same-coefficient usage.

### KeyGen

Choose random secret values ("toxic waste"):
```
r_v, r_w, s, α_v, α_w, α_y, β, γ  ←  F
```

Derive:
```
r_y = r_v · r_w
g_v = g^{r_v}
g_w = g^{r_w}
g_y = g^{r_y}
```

**Evaluation Key (EK)**:
```
{ g_v^{v_k(s)} }_{k ∈ I_mid}          — V polynomials at s, on g_v
{ g_w^{w_k(s)} }_{k ∈ I_mid}          — W polynomials at s, on g_w
{ g_y^{y_k(s)} }_{k ∈ I_mid}          — Y polynomials at s, on g_y
{ g_v^{α_v · v_k(s)} }_{k ∈ I_mid}    — α-shifted V
{ g_w^{α_w · w_k(s)} }_{k ∈ I_mid}    — α-shifted W
{ g_y^{α_y · y_k(s)} }_{k ∈ I_mid}    — α-shifted Y
{ g_v^{β·v_k(s)} · g_w^{β·w_k(s)} · g_y^{β·y_k(s)} }_{k ∈ I_mid}  — combined β (one element per wire!)
{ g^{s^i} }_{i ∈ [d]}                  — powers of s for computing h(s)
```

**Verification Key (VK)** — small and public:
```
g^1, g^{α_v}, g^{α_w}, g^{α_y}, g^γ, g^{β·γ}, g^{t(s)}
{ g_v^{v_k(s)}, g_w^{w_k(s)}, g_y^{y_k(s)} }_{k ∈ {0} ∪ [N]}   — I/O wire polynomials
```

### Compute (Prover)

1. Evaluate the circuit to get all wire values `{c_k}`
2. Compute in the exponent using EK elements:
   ```
   g_v^{v_mid(s)} = ∏_{k ∈ I_mid} (g_v^{v_k(s)})^{c_k}
   g_w^{w_mid(s)} = ∏_{k ∈ I_mid} (g_w^{w_k(s)})^{c_k}
   g_y^{y_mid(s)} = ∏_{k ∈ I_mid} (g_y^{y_k(s)})^{c_k}
   ```
3. Compute `h(x) = p(x) / t(x)` in the clear, then:
   ```
   g^{h(s)} = ∏_{i=0}^{d} (g^{s^i})^{h_i}   where h(x) = Σ h_i · x^i
   ```
4. Compute α-shifted versions (using EK's α-shifted elements)
5. Compute the **Z term** (using EK's combined β elements):
   ```
   g^Z = ∏_{k ∈ I_mid} (g_v^{β·v_k(s)} · g_w^{β·w_k(s)} · g_y^{β·y_k(s)})^{c_k}
   ```

6. **Proof** = 8 group elements:
   ```
   π = ( g_v^{v_mid},   g_w^{w_mid},   g_y^{y_mid},   g^h,
         g_v^{α_v·v_mid}, g_w^{α_w·w_mid}, g_y^{α_y·y_mid},
         g^Z )
   ```

### Verify

The verifier computes `g_v^{v_io(s)}` from the public inputs using VK elements:
```
g_v^{v_io} = ∏_{k ∈ [N]} (g_v^{v_k(s)})^{c_k}
```
(and similarly for `w_io`, `y_io`)

Then performs these checks:

#### Check 1: Divisibility (2 pairings)

```
e(g_v^{v_0} · g_v^{v_io} · g_v^{v_mid},  g_w^{w_0} · g_w^{w_io} · g_w^{w_mid})
  =  e(g_y^{y_0} · g_y^{y_io} · g_y^{y_mid},  g)  ·  e(g^h,  g^{t(s)})
```

This checks that `V(s) · W(s) - Y(s) = h(s) · t(s)` in the exponent (recall `g_v · g_w = g_y` since `r_v · r_w = r_y`).

#### Check 2: Span Checks (3 pairings)

Ensures `V_mid`, `W_mid`, `Y_mid` are in the linear span of their respective polynomial sets:

```
e(g_v^{V'_mid}, g) = e(g_v^{V_mid}, g^{α_v})
e(g_w^{W'_mid}, g) = e(g_w^{W_mid}, g^{α_w})
e(g_y^{Y'_mid}, g) = e(g_y^{Y_mid}, g^{α_y})
```

#### Check 3: Same-Coefficients Check (1 pairing)

Ensures the same `c_k` values were used to build `V_mid`, `W_mid`, and `Y_mid`:

```
e(g^Z, g^γ) = e(g_v^{V_mid} · g_w^{W_mid} · g_y^{Y_mid},  g^{β·γ})
```

**Total: ~6 pairings** (vs ~12 in Protocol 1).

---

## Zero-Knowledge Extension

### Why is it needed? Isn't the witness already hidden?

Without the ZK extension, the verifier **cannot extract** the raw witness values from the proof — the discrete log problem prevents that. So the witness IS hidden in that sense.

**But "hidden" is not the same as "zero-knowledge".** The formal definition of zero-knowledge requires something stronger: a **simulator** must be able to produce fake proofs that are **indistinguishable** from real ones, **without knowing the witness**.

Without randomization, the proof is **deterministic** — the same witness always produces the exact same EC points. This causes problems:

1. **Linkability**: If the prover proves the same statement twice, the verifier sees identical proof points and knows it's the same witness.

2. **Distinguishability**: Given two candidate witnesses `w1` and `w2`, if an adversary has access to the EK, they could compute both proofs and compare with the submitted one to learn which witness was used.

3. **No simulator**: A simulator (who doesn't know the witness) cannot produce a proof that matches the deterministic output. The verifier could always distinguish simulated proofs from real ones.

### What changes: add random δ · T(x) noise

The prover chooses three random field elements and adds them as noise:

```
Choose random δ_u, δ_v, δ_w ← F

l(x)  →  l(x) + δ_u · T(x)       ← randomized left
r(x)  →  r(x) + δ_v · T(x)       ← randomized right
o(x)  →  o(x) + δ_w · T(x)       ← randomized output
```

### Why T(x)? Why does divisibility still hold?

`T(x) = (x-1)(x-2)...(x-d)` is zero at every root. So at any root `i`:

```
l(i) + δ_u · T(i)  =  l(i) + δ_u · 0  =  l(i)      ← unchanged at roots!
```

The QAP constraints are checked at the roots, so adding `δ · T(x)` has NO effect on whether the constraints are satisfied. But it DOES change the polynomial everywhere else — including at the secret point `τ`.

For the divisibility check, the new `p(x)` is:

```
p'(x) = (l(x) + δ_u·T(x)) · (r(x) + δ_v·T(x)) - (o(x) + δ_w·T(x))
       = l(x)·r(x) - o(x)                           ← original p(x)
         + δ_u·T(x)·r(x)                             ← divisible by T(x) ✓
         + δ_v·T(x)·l(x)                             ← divisible by T(x) ✓
         + δ_u·δ_v·T(x)²                             ← divisible by T(x) ✓
         - δ_w·T(x)                                   ← divisible by T(x) ✓
```

Every extra term contains `T(x)` as a factor, so `p'(x)` is still divisible by `T(x)`. The new `h'(x)` just has extra terms:

```
h'(x) = h(x) + δ_u·r(x) + δ_v·l(x) + δ_u·δ_v·T(x) - δ_w
```

### What the prover needs from the EK

The prover needs to compute `[δ_u · T(τ)]_1` etc. in the exponent without knowing `τ`. So the EK must include:

```
[T(τ)]_1            ∈ G1    — so prover can compute [δ_u · T(τ)]_1
[T(τ)]_2            ∈ G2    — for the right polynomial on G2

[α_u · T(τ)]_1      ∈ G1    — so KoE check still works for randomized l̂
[α_v · T(τ)]_1      ∈ G1    — so KoE check still works for randomized r̂
[α_w · T(τ)]_1      ∈ G1    — so KoE check still works for randomized ô

[β · T(τ)]_1        ∈ G1    — so β check still works for randomized V_β
```

### How the prover adjusts the proof

```
Original proof element      →  ZK-adjusted proof element
──────────────────────────────────────────────────────────────
[l(τ)]_1                    →  [l(τ)]_1  + δ_u · [T(τ)]_1
[r(τ)]_2                    →  [r(τ)]_2  + δ_v · [T(τ)]_2
[o(τ)]_1                    →  [o(τ)]_1  + δ_w · [T(τ)]_1

[l̂(τ)]_1  (= α_u·l)        →  [l̂(τ)]_1  + δ_u · [α_u · T(τ)]_1
[r̂(τ)]_1  (= α_v·r)        →  [r̂(τ)]_1  + δ_v · [α_v · T(τ)]_1
[ô(τ)]_1  (= α_w·o)        →  [ô(τ)]_1  + δ_w · [α_w · T(τ)]_1

[V_β]_1   (= β·(l+r+o))    →  [V_β]_1   + (δ_u + δ_v + δ_w) · [β · T(τ)]_1

[h'(τ)·T(τ)]_1              →  recomputed from randomized l, r, o
```

### The verifier changes NOTHING

The same 5 checks work unchanged. The randomization is invisible to the verifier because:
- `T(τ)` terms cancel out in the divisibility check (absorbed into h')
- α-shifted terms match because both sides got the same δ adjustment
- β terms match because both sides got the same δ sum

### Now it's truly zero-knowledge

With randomization, the same witness produces **different proofs every time** (different δ values). A simulator can produce fake proofs by picking random group elements that satisfy the pairing equations, and no verifier can tell them apart from real proofs.

---

## Protocol 1 vs Protocol 2 — Summary

| Aspect | Protocol 1 (GGPR) | Protocol 2 (Pinocchio) |
|--------|-------------------|----------------------|
| **QAP type** | Strong (degree `3d + 2N`) | Regular (degree `d`) |
| **Proof size** | 9 group elements (352B) | 8 group elements (288B) |
| **Verification pairings** | ~12 | ~6 |
| **KeyGen time** | ~108s | ~42s (61% reduction) |
| **Compute time** | ~691s | ~246s (64% reduction) |
| **Same-coeff enforcement** | Via strong QAP structure | Via combined `β·γ` term (`Z` element) |
| **Separate generators** | No (single `g`) | Yes (`g_v, g_w, g_y` via `r_v, r_w`) |
| **Security assumptions** | d-PKE, q-PDH | d-PKE, q-PDH, 2q-SDH |

**Protocol 2 is what "Pinocchio" really is** — the improved version. Protocol 1 is the GGPR baseline they improve upon.

---

## Intended Applications (from the paper)

Pinocchio's core use case is **verifiable computation** — a weak client outsources expensive computation to an untrusted worker (cloud, volunteer, etc.) and needs to verify the result is correct, without re-executing the computation. The paper frames this as a practical problem: mobile devices offloading work to the cloud, volunteer computing (like SETI@Home), or any setting where the worker could be malicious or malfunctioning.

The paper evaluates Pinocchio on **seven real applications**:

| Application | What it does | Circuit size |
|-------------|-------------|-------------|
| **Fixed Matrix** | Multiplies a fixed n×n matrix M by an input vector A, outputs M·A | 600 — 1,000 mult gates |
| **Two Matrices** | Takes two n×n matrices M1, M2, outputs M1·M2 | 347,900 — 1,343,100 mult gates |
| **MultiVar Poly** | Evaluates a k-variable, m-degree multivariate polynomial | 203,428 — 571,046 mult gates |
| **Image Matching** | Finds the minimum difference point between an image and a kernel | 86,345 — 277,745 mult gates |
| **Shortest Paths** | Floyd-Warshall all-pairs shortest paths on a graph | 366,089 — 1,400,493 mult gates |
| **Lattice Gas Sim** | Lattice-Gas Cellular Automata physics simulation (converges to Navier-Stokes) | 144,063 — 283,023 mult gates |
| **SHA-1** | Computes the SHA-1 hash of a 13-word input | 23,785 mult gates |

### Key results

- **Verification is faster than re-execution** for 3 out of 7 apps (Fixed Matrix, Two Matrices, MultiVar Poly) at sufficiently large parameter sizes — the first time any general-purpose system achieved this
- Verification time is typically **under 10ms**, 5-7 orders of magnitude faster than prior schemes
- Proof size is **constant: 288 bytes**, regardless of computation size
- The other 4 apps (Image Matching, Shortest Paths, Lattice Gas Sim, SHA-1) don't beat native execution because they rely heavily on inequality comparisons and bitwise operations, which are expensive to express as arithmetic circuits

### The zero-knowledge use case

Beyond verifiable computation, Pinocchio supports **zero-knowledge verifiable computation** where the worker has a private input `w` alongside the client's input `u`. The paper gives two examples:

1. **Anonymous authentication**: The worker's private input `w` is a credential (e.g., a signature from a third party). The function `F(u, w)` validates the signature. The client learns the worker holds a valid credential, but learns nothing about the credential itself.

2. **Private data aggregation**: Individual meter readings (e.g., smart meters for energy billing) should remain private, but the utility needs to verify the aggregate amount owed. The ZK proof lets the aggregator prove the total is correct without revealing individual readings.

### Legacy and influence

Pinocchio (2013) was the **first practical general-purpose zk-SNARK system**. It directly influenced:
- **Groth16** (2016): streamlined the protocol further, reducing proof to 3 group elements and verification to 3 pairings. This is what Tornado Cash, Zcash, and most production zk-SNARK systems use today.
- **The entire zk-rollup ecosystem**: Pinocchio established that QAP-based SNARKs could be made practical, leading to the toolchains (circom, snarkjs, etc.) used in blockchain scaling today.
- The paper also provided a **C-to-QAP compiler** (called `qcc`), an early precursor to today's circuit compilers.

---

## What We Need to Build (Implementation Plan)

### 1. Finite Field Arithmetic

All operations modulo a prime `p`:
- Addition, subtraction, multiplication
- Modular inverse (via Fermat's little theorem: `a^{-1} = a^{p-2} mod p`, or extended GCD)
- Exponentiation

### 2. Polynomial Operations over F_p

- **Representation**: coefficient list `[a_0, a_1, ..., a_n]` where `poly(x) = a_0 + a_1·x + ... + a_n·x^n`
- **Lagrange interpolation**: given points `{(r_i, y_i)}`, find the unique polynomial passing through all points
- **Polynomial arithmetic**: addition, subtraction, multiplication
- **Polynomial division**: given `p(x)` and `t(x)`, compute quotient `h(x) = p(x) / t(x)` and verify remainder = 0
- **Evaluation**: evaluate a polynomial at a point

### 3. R1CS Builder

- Define your circuit as a sequence of multiplication gates
- Flatten the circuit into a witness vector `w = [1, x1, x2, ..., out, ...]`
- Build matrices `A`, `B`, `C` where for each gate `i`: `(A_i · w) × (B_i · w) = (C_i · w)`

### 4. QAP Builder (R1CS → QAP)

- Choose distinct roots `r_1, ..., r_d` (one per gate), e.g., `r_i = i`
- Build `t(x) = ∏(x - r_i)`
- For each wire `k`, interpolate:
  - `v_k(x)` through points `{(r_i, A[i][k])}` for all gates `i`
  - `w_k(x)` through points `{(r_i, B[i][k])}` for all gates `i`
  - `y_k(x)` through points `{(r_i, C[i][k])}` for all gates `i`
- **Verify**: `p(x) = V(x) · W(x) - Y(x)` is divisible by `t(x)`

### 5. Elliptic Curve + Pairing

- An elliptic curve group `G` with generator `g`
- Scalar multiplication: `g^a` (really `a · G` in additive notation)
- A bilinear pairing function `e: G × G → G_T`
- Use the `py_ecc` library for BN128 curve, or define a simpler toy curve

### 6. Trusted Setup (KeyGen)

- Sample random toxic waste: `s, r_v, r_w, α_v, α_w, α_y, β, γ`
- Evaluate all QAP polynomials at `s`
- Construct EK and VK as group elements
- **Destroy** the random values (toxic waste ceremony)

### 7. Prover (Compute)

- Given EK and input `u`, evaluate circuit to get full witness
- Compute `v_mid(s)`, `w_mid(s)`, `y_mid(s)` in the exponent using EK
- Compute `h(x) = p(x) / t(x)`, then `g^{h(s)}` using powers of s from EK
- Assemble the 8-element proof

### 8. Verifier (Verify)

- Given VK, input `u`, output `y`, proof `π`
- Compute I/O contribution from VK
- Run the pairing checks:
  1. Divisibility
  2. Span (α checks)
  3. Same-coefficients (β·γ check)
- Output: accept (1) or reject (0)

---

## Security Assumptions

The protocol's security relies on:

### 1. d-PKE (d-Power Knowledge of Exponent)

Also called **KoE** — this is the assumption behind the **α span checks** (verification Step 2, 3, 4).

**The setup**: The trusted setup gives the prover pairs of elements:
```
(g^{v_1(s)}, g^{α·v_1(s)}),  (g^{v_2(s)}, g^{α·v_2(s)}),  ...,  (g^{v_m(s)}, g^{α·v_m(s)})
```
Each pair is a value and its α-shifted version. The prover does NOT know `α`.

**The assumption**: If the prover produces a pair `(A, Â)` such that `Â = A^α` (verified via pairing: `e(A, g^α) = e(Â, g)`), then the prover MUST have built `A` as a linear combination of the given elements. That is, there exist known coefficients `c_1, ..., c_m` such that:
```
A = g^{Σ c_k · v_k(s)}
```

**Why?** The only way to produce a matching α-shifted pair without knowing α is to apply the SAME linear combination to both the original and α-shifted elements from the evaluation key:
```
A  = ∏ (g^{v_k(s)})^{c_k}       = g^{Σ c_k · v_k(s)}
Â  = ∏ (g^{α·v_k(s)})^{c_k}    = g^{α · Σ c_k · v_k(s)}  = A^α  ✓
```
If you try to sneak in any polynomial NOT in the span of `{v_k(x)}`, you can't produce the matching α-shifted version because you don't know α.

**In Pinocchio's verification**, this is why the verifier checks:
```
e(V'_mid·G1, G2) = e(V_mid·G1, α_v·G2)     ← "does V_mid come from the v_k polynomials?"
e(W'_mid·G1, G2) = e(W_mid·G1, α_w·G2)     ← "does W_mid come from the w_k polynomials?"
e(Y'_mid·G1, G2) = e(Y_mid·G1, α_y·G2)     ← "does Y_mid come from the y_k polynomials?"
```

These are the **KoE checks** — they guarantee each component was built honestly from the circuit's polynomials, not fabricated.

### 2. q-PDH (q-Power Diffie-Hellman)

Given `g, g^s, g^{s^2}, ..., g^{s^q}` (powers of a secret `s` in the exponent), it is computationally infeasible to compute `g^{s^{q+1}}` — the next power that wasn't provided.

This is what prevents the prover from faking the divisibility check. See the detailed explanation in the "Why the Prover Can't Bypass This" section above.

### 3. 2q-SDH (q-Strong Diffie-Hellman)

Given `g, g^s, ..., g^{s^q}`, it's hard to compute `e(g,g)^{1/(s+c)}` for any `c` of the adversary's choosing.

This prevents the prover from finding alternative factorisations or inverting the target polynomial to construct a fake quotient `h(x)`.

These are all standard assumptions in pairing-based cryptography.
