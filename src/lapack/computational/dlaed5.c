/**
 * DLAED5 - Solve 2x2 secular equation for eigenvalue update (double precision)
 * Same algorithm as SLAED5 but with double precision.
 */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dlaed5_(int *i, double *d, double *z, double *delta, double *rho,
             double *dlam) {
  int ival = *i;

  if (ival < 1 || ival > 2) {
    *dlam = 0.0;
    return;
  }

  double rho_val = *rho;
  double d1 = d[0];
  double d2 = d[1];
  double z1 = z[0];
  double z2 = z[1];
  double eps = DBL_EPSILON;

  if (ival == 1) {
    double temp = z1 * z1 + z2 * z2;
    double del = d2 - d1;

    if (fabs(del) < eps * fmax(fabs(d1), fabs(d2))) {
      *dlam = d1 - rho_val * temp;
    } else {
      double w = rho_val * temp / del;
      if (w > 1.0) {
        *dlam = d1 - w * del / (1.0 + sqrt(1.0 + w));
      } else {
        *dlam = d1 - del * w / (1.0 + w);
      }
    }
  } else {
    double temp = z1 * z1 + z2 * z2;
    double del = d2 - d1;

    if (fabs(del) < eps * fmax(fabs(d1), fabs(d2))) {
      *dlam = d2 + rho_val * temp;
    } else {
      double w = rho_val * temp / del;
      if (w > 1.0) {
        *dlam = d2 + w * del / (1.0 + sqrt(1.0 + w));
      } else {
        *dlam = d2 + del * w / (1.0 + w);
      }
    }
  }

  if (delta)
    *delta = *dlam - (ival == 1 ? d1 : d2);
}

/* dlaed5: no-underscore C alias for Fortran-convention dlaed5_ */
FBR_EXPORT void dlaed5(int *i, double *d, double *z, double *delta, double *rho,
             double *dlam) {
    dlaed5_(i, d, z, delta, rho, dlam);
}
