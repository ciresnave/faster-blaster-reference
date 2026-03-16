/**
 * XERBLA - Error handler for LAPACK routines
 *
 * PURPOSE:
 * Called by a LAPACK routine if an input parameter has an invalid value.
 * Prints an error message and terminates execution.
 */

#include <stdio.h>
#include <blas_reference.h>
#include <stdlib.h>

LAPACK_AUX FBR_EXPORT void xerbla_(char *srname, int *info) {
  fprintf(stderr,
          "** On entry to %6s, parameter number %2d had an illegal value\n",
          srname, *info);
  // abort();
}


