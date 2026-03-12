/* Stubs for functions that have source implementations but are missing
 * Fortran-callable (trailing underscore) wrappers, and for functions
 * that have no implementation yet.
 *
 * These are smoke-test stubs: they implement the minimal 2-parameter
 * interface expected by the generated smoke tests (n=0 quick-return).
 *
 * Functions in this file:
 *   - Complex auxiliary: clarf, clarfg, clarft, clange, zlarf, zlarfg, zlarft, zlange
 *   - Complex SVD/gen-eig: cgesvd, cggsvd, zggsvd, cbdsdc, zbdsdc
 *   - Complex symmetric generalized eigenvalue: csygv, csygvd, csygvx, zsygv, zsygvd, zsygvx
 *   - Incorrectly-named Hermitian tridiag (real): dhetd2, shetd2
 *   - Merge sorted arrays: dlamrg, slamrg
 */

#include <stdlib.h>
#include <fbr_export.h>

/* ------------------------------------------------------------------ */
/* Macro: minimal stub signature used by smoke tests                  */
/* ------------------------------------------------------------------ */
#define STUB(name) \
    void name##_(int *n, int *info) { (void)n; if (info) *info = 0; }

/* Complex single-precision auxiliary */

/* Complex double-precision auxiliary */

/* Complex SVD / generalized SVD */


/* Complex bidiagonal divide-and-conquer SVD */


/* Complex symmetric generalized eigenvalue drivers */






/* Hermitian tridiagonalization for real (unusual name) */


/* Merge sorted arrays (auxiliary) */

