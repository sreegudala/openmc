# Draft reports for FEMFFUSION

**Not posted.** For the user to post. Commit 1611f90.

## 1. Default SP_N noise operator drops the cross-moment vacuum terms

**Summary.** With the default `non_diagonal` matrix-free type, the SP_N noise
operator omits the off-diagonal Marshak terms at vacuum boundaries. The
relative noise δφ/φ₀ is then too low next to the vacuum edge. SP1 has no such
terms and is not affected.

**Cause.** `assemble_full_matrices` in
`src/matrix_operators/matrix_operators_noise_spn.cc` adds
`marshack_coeff[mi][mj]` for all moment pairs (lines 778 and 786).
`reinit_non_diagonal` assembles only `marshack_coeff[mi][mi]` (line 619) and
applies the off-diagonal blocks as volume mass operators. The static operator
(`matrix_operators_spn.cc`, line 185) includes the cross terms. The default
is set in `src/noise/noise_spn.cc`, line 228.

**Reproducer.** The shipped `examples/2D_C5G7_NN/NN1.2`,
`c5g7_ref1_FE2_DSP3.prm`, run twice: as it is, and with
`-matrixfree_type_A full_allocated` (for SP5, change the SP_N order in the
input). Average δφ and φ₀ over pin cells and take |δφ/φ₀| in the last
reflector cell at the vacuum edge over its value five cells further in:

| | default, group 1 | default, group 7 | `full_allocated`, both groups |
|---|---|---|---|
| SP1 | not affected | not affected | 1.00 |
| SP3 | 0.76 | 0.81 | 1.00 |
| SP5 | 0.62 | 0.75 | 1.00 |

The ratio should be flat: at 1 Hz ω/v is about 2·10⁻⁵ cm⁻¹, so in the
source-free reflector δφ and φ₀ obey the same equation and boundary
condition. An independent multigroup Monte Carlo calculation gives 1.00–1.03
of the interior value at the edge.
The static solution is identical, and noise in the fuel changes by at most
0.15 %; the reflector changes by up to 54 %.

**Suggested fix.** Add the boundary terms to the off-diagonal blocks, or make
`full_allocated` the default for SP_N with N > 1.

## 2. PETSc callbacks declared `void`

**Summary.** 26 shell-matrix and preconditioner callbacks return `void` but
are registered through `(void (*)())` casts, for example
`shell_time_matrix_spn` (`src/time_computation_spn.cc`, line 393) and
`PCApply_L` (`src/eps_solvers/eps_newton.cc`, line 219). PETSc calls them as
`PetscErrorCode (*)(Mat, Vec, Vec)` and checks the result, which is
undefined. It happened to be 0 in our GCC builds. With Intel 19.1 it was
not, and the eigenvalue solve stopped with "Error solving EPS problem" from
`MatMult_Shell` and an empty message.

**Reproducer.** Build with the Intel compiler and run `femffusion.exe -t`. Or,
with any compiler:

```cpp
#include <cstdio>
void f(int) {}
int main()
{
  auto g = reinterpret_cast<int (*)(int)>(f);
  std::printf("%d\n", g(0)); // undefined: any value
}
```

**Suggested fix.** Declare the callbacks `PetscErrorCode` and return 0.

## 3. Cell indices computed through `log10` and `pow`

**Summary.** `child_at_face` (`src/utils.cc`, line 4179) computes
`log10(n_children) / log10(exp2(dim))` and truncates it to an integer. Under
Intel's fast floating-point model the quotient came out just below the
integer, giving one refinement level too few. Unit test 5 then fails.
`child_pos` has the same pattern with `pow` and `exp2`.

**Reproducer.** Build with Intel 19.1 and its default `-fp-model fast`, then
run `femffusion.exe -t`: "Failed Test 5".

**Suggested fix.** Integer shifts, which gave the same result on all 5893
valid inputs where the GCC version is exact:

```cpp
unsigned int n_levels = 0;
for (unsigned int c = n_children; c > 1; c >>= dim)
  ++n_levels;
const unsigned int max_index_per_dim = (1u << n_levels) - 1;
```
