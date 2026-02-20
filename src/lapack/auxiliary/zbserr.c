/* zbserr - Report BLAS/LAPACK error */
#include <stdio.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void zbserr_(char *srname, int *info) {
  if (!srname || !info)
    return;

  int err = *info;

  if (err < 0) {
    // Invalid parameter at position -err
    fprintf(stderr,
            "** On entry to %s, parameter number %d had an illegal value\n",
            srname, -err);
  } else if (err > 0) {
    // Algorithm-specific error
    fprintf(stderr, "** %s returned INFO = %d\n", srname, err);
  }
}


