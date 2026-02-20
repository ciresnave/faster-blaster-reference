/* cbserr - Report BLAS/LAPACK error (single complex) */
#include "blas_complex.h"
#include <blas_reference.h>
#include <stdio.h>
#include <math.h>
LAPACK_AUX void cbserr_(char *srname, int *info) {
  if (!srname || !info)
    return;

  int err = *info;

  if (err < 0) {
    fprintf(stderr,
            "** On entry to %s, parameter number %d had an illegal value\n",
            srname, -err);
  } else if (err > 0) {
    fprintf(stderr, "** %s returned INFO = %d\n", srname, err);
  }
}


