# Finding a nearby port-Hamiltonian realization of an LTI system

This MATLAB live script computes a port-Hamiltonian (pH) realization of a given linear time-invariant system

```
x' = A x + B u
y  = C x + D u
```

If no pH realization exists, it makes small modifications to A, B, C and D so that the modified system has one.

The computation looks for a symmetric positive definite solution Q of the Lur'e (KYP) linear matrix inequality

```
[ QA + A'Q    QB - C'  ]
[ B'Q - C    -(D + D') ]  <=  0
```

and changes the system matrices only as much as needed to ensure that a solution exists.

## Requirements

- A MATLAB release that supports local functions in live scripts. Tested with R2026b.
- `ml_pcare_nwt_fac` from [MORLAB](https://www.mpi-magdeburg.mpg.de/projects/morlab) on the MATLAB path. `LureLMIsolve` stops with an error if it is missing.

## Contents of `nearby_pH_realization.mlx`

1. **Test case.** Builds a random pH system with `A = (J - R)Q`: state dimension `n = 30`, port dimension `m = 8`, `rank([R P; P' S]) = 10` and `rank(D + D') = 4`. It prints the eigenvalues of `R`, of `A` and of the associated symmetric/skew-symmetric pencil, and the ranks of `[A, B]`, `[A; C]` and `D`. It then calls `LureLMIsolve` and reports:
   - the eigenvalues of the computed `Q = Zhat*Zhat'`;
   - the absolute and relative error of `-Resid*Resid'` as a representation of the LMI with the computed `Q` substituted;
   - the LMI eigenvalues for the original data and for the returned realization, the latter compared with `-svd(Resid).^2`;
   - the norms of the changes in A, B, C and D.
2. **`LureLMIsolve`**, the main function, followed by the helper functions `sympred` (unitary symplectic reduction with column pivoting) and `sympvec` (unitary symplectic reduction of a single vector).

`LureLMIsolve` and its helpers are local functions of the live script, so they cannot be called from outside it. To apply the method to your own system, either replace the test case at the top of the script, or copy `LureLMIsolve`, `sympred` and `sympvec` into a file `LureLMIsolve.m`.

## Calling format

```
[Zhat, sys_out, Resid] = LureLMIsolve(sys_in)
```

**Input**

- `sys_in`: a standard realization with fields `sys_in.A`, `sys_in.B`, `sys_in.C` and `sys_in.D`.

**Returns**

- `Zhat`: a left factor of the positive definite solution `Q = Zhat*Zhat'` of the Lur'e LMI, for either the given realization or a nearby one for which the LMI is solvable.
- `sys_out`: a pH realization with fields `A`, `B`, `C` and `D`. It is either state-space equivalent to `sys_in` or a small perturbation of it that allows a pH realization.
- `Resid`: a left factor of the final LMI residual,

  ```
  [ QA + A'Q    QB - C'  ]
  [ B'Q - C    -(D + D') ]  =  -Resid*Resid'
  ```

  with `Q`, `A`, `B`, `C` and `D` taken from `Zhat` and `sys_out`.

## Method

- **`D + D'` positive definite.** `Q` comes from a single algebraic Riccati equation, solved with MORLAB's Newton-based solver `ml_pcare_nwt_fac`, which returns a low-rank factor:

  ```
  (A - B S^-1 C)' Q + Q (A - B S^-1 C) + Q B S^-1 B' Q + C' S^-1 C = 0,   S = D + D'
  ```

  The system is returned unchanged.

- **Otherwise**, the LMI is reduced to a smaller one of the same form and solved recursively:
  1. Split `D + D'` into its positive definite part `S+` and the subspace `V0` of its nonpositive eigenvalues. Only `S+` is kept, which moves the symmetric part of `D` to positive semidefinite. `B` and `C` are transformed to those port coordinates.
  2. Modify `B0 = B*V0` and `C0 = V0'*C` (to `B00`, `C00`) so that `C0*B0` is symmetric positive definite, which `Q*B0 = C0'` requires. This uses a QR factorization, a unitary symplectic reduction and a signed CS decomposition (`gsvd`).
  3. Build a state-space transformation `T0` from biorthogonal bases of `Ker(C00)` and `Ker(B00')`.
  4. In the transformed coordinates, fix the second diagonal block of `Q` to the identity. What remains is a smaller Lur'e LMI, which `LureLMIsolve` solves by calling itself.
  5. Transform `Q`, the system matrices and the residual factor back to the original coordinates.

  Each level of the recursion reduces the state dimension by the number of nonpositive eigenvalues of `D + D'`.

## Citation

If you use this software, please cite it using the metadata in [`CITATION.cff`](CITATION.cff) (Beattie, Mehrmann and Xu).
