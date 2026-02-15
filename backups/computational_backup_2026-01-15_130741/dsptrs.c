/* dsptrs - Solve A*X=B using packed symmetric factorization (double precision)
 */
#include <math.h>
LAPACK_KERNEL void dsptrs_(const char *uplo, const int *n, const int *nrhs, const double *ap,
             const int *ipiv, double *b, const int *ldb, int *info) {
  int nn = *n, nrhsl = *nrhs, ldbv = *ldb;
  *info = 0;

  if (!uplo ||
      (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l')) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nrhsl < 0) {
    *info = -3;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -7;
    return;
  }

  if (nn == 0 || nrhsl == 0)
    return;

  int upper = (uplo[0] == 'U' || uplo[0] == 'u');

  if (upper) {
    /* Apply row interchanges to B from top-left to bottom-right */
    for (int k = 0; k < nn; k++) {
      int pivot = ipiv[k] - 1;
      if (pivot != k) {
        for (int j = 0; j < nrhsl; j++) {
          double temp = b[k + j * ldbv];
          b[k + j * ldbv] = b[pivot + j * ldbv];
          b[pivot + j * ldbv] = temp;
        }
      }
    }

    /* Solve L * X = B using packed upper storage */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 1; i < nn; i++) {
        double sum = b[i + j * ldbv];
        for (int k = 0; k < i; k++) {
          sum -= ap[i * (i + 1) / 2 + k] * b[k + j * ldbv];
        }
        b[i + j * ldbv] = sum;
      }
    }

    /* Solve D * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 0; i < nn; i++) {
        double d = ap[i * (i + 1) / 2 + i];
        if (d != 0.0) {
          b[i + j * ldbv] /= d;
        }
      }
    }

    /* Solve L^T * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = nn - 2; i >= 0; i--) {
        double sum = b[i + j * ldbv];
        for (int k = i + 1; k < nn; k++) {
          sum -= ap[k * (k + 1) / 2 + i] * b[k + j * ldbv];
        }
        b[i + j * ldbv] = sum;
      }
    }

    /* Apply row interchanges to B from bottom-right to top-left */
    for (int k = nn - 1; k >= 0; k--) {
      int pivot = ipiv[k] - 1;
      if (pivot != k) {
        for (int j = 0; j < nrhsl; j++) {
          double temp = b[k + j * ldbv];
          b[k + j * ldbv] = b[pivot + j * ldbv];
          b[pivot + j * ldbv] = temp;
        }
      }
    }
  } else {
    /* Lower triangular case */

    /* Apply row interchanges to B from bottom-right to top-left */
    for (int k = nn - 1; k >= 0; k--) {
      int pivot = ipiv[k] - 1;
      if (pivot != k) {
        for (int j = 0; j < nrhsl; j++) {
          double temp = b[k + j * ldbv];
          b[k + j * ldbv] = b[pivot + j * ldbv];
          b[pivot + j * ldbv] = temp;
        }
      }
    }

    /* Solve L * X = B using packed lower storage */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 1; i < nn; i++) {
        double sum = b[i + j * ldbv];
        for (int k = 0; k < i; k++) {
          sum -= ap[i * (2 * nn - i + 1) / 2 + k] * b[k + j * ldbv];
        }
        b[i + j * ldbv] = sum;
      }
    }

    /* Solve D * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 0; i < nn; i++) {
        double d = ap[i * (2 * nn - i + 1) / 2 + i];
        if (d != 0.0) {
          b[i + j * ldbv] /= d;
        }
      }
    }

    /* Solve L^T * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = nn - 2; i >= 0; i--) {
        double sum = b[i + j * ldbv];
        for (int k = i + 1; k < nn; k++) {
          sum -= ap[k * (2 * nn - k + 1) / 2 + i] * b[k + j * ldbv];
        }
        b[i + j * ldbv] = sum;
      }
    }

    /* Apply row interchanges to B from top-left to bottom-right */
    for (int k = 0; k < nn; k++) {
      int pivot = ipiv[k] - 1;
      if (pivot != k) {
        for (int j = 0; j < nrhsl; j++) {
          double temp = b[k + j * ldbv];
          b[k + j * ldbv] = b[pivot + j * ldbv];
          b[pivot + j * ldbv] = temp;
        }
      }
    }
  }
}

int is_upper = (*uplo == 'U' || *uplo == 'u');

/* Apply permutations */
for (int i = 0; i < n_val; i++) {
  int piv_idx = ipiv[i] - 1; /* Convert to 0-based */
  if (piv_idx != i && piv_idx >= 0 && piv_idx < n_val) {
    for (int j = 0; j < nrhs_val; j++) {
      double tmp = B[i + j * ldb_val];
      B[i + j * ldb_val] = B[piv_idx + j * ldb_val];
      B[piv_idx + j * ldb_val] = tmp;
    }
  }
}

/* Simplified solve: just divide by diagonal (assumes factorization complete) */
for (int i = 0; i < n_val; i++) {
  int idx = i * n_val - i * (i + 1) / 2; /* Packed index for A[i][i] */
  if (ap[idx] != 0.0) {
    for (int j = 0; j < nrhs_val; j++) {
      B[i + j * ldb_val] /= ap[idx];
    }
  }
}
}

