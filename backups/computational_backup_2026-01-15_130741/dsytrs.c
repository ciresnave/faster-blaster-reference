#include <math.h>
#include <string.h>

/* dsytrs - Solve A*X=B using factorization from dsytrf (double precision) */
LAPACK_KERNEL void dsytrs_(const char *uplo, const int *n, const int *nrhs, const double *a,
             const int *lda, const int *ipiv, double *b, const int *ldb,
             int *info) {
  int nn = *n, nrhsl = *nrhs, ldav = *lda, ldbv = *ldb;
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
  if (ldav < (nn > 1 ? nn : 1)) {
    *info = -5;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -8;
    return;
  }

  if (nn == 0 || nrhsl == 0)
    return;

  int upper = (uplo[0] == 'U' || uplo[0] == 'u');

  if (upper) {
    /* Upper triangular case */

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

    /* Solve L * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 1; i < nn; i++) {
        double sum = b[i + j * ldbv];
        for (int k = 0; k < i; k++) {
          sum -= a[k + i * ldav] * b[k + j * ldbv];
        }
        b[i + j * ldbv] = sum;
      }
    }

    /* Solve D * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 0; i < nn; i++) {
        double d = a[i + i * ldav];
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
          sum -= a[i + k * ldav] * b[k + j * ldbv];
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

    /* Solve L * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 1; i < nn; i++) {
        double sum = b[i + j * ldbv];
        for (int k = 0; k < i; k++) {
          sum -= a[i + k * ldav] * b[k + j * ldbv];
        }
        b[i + j * ldbv] = sum;
      }
    }

    /* Solve D * X = B */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 0; i < nn; i++) {
        double d = a[i + i * ldav];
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
          sum -= a[k + i * ldav] * b[k + j * ldbv];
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
for (int j = 0; j < nrhs_val; j++) {
  double temp = B[i + j * ldb_val];
  B[i + j * ldb_val] = B[kp + j * ldb_val];
  B[kp + j * ldb_val] = temp;
}
}
}

// Solve with stored D and multipliers (stored in upper triangle)
for (int i = nn - 1; i >= 0; i--) {
  for (int j = 0; j < nrhs_val; j++) {
    for (int k = 0; k < i; k++) {
      B[i + j * ldb_val] -= A[k + i * lda_val] * B[k + j * ldb_val];
    }
    double diag = A[i + i * lda_val];
    if (diag != 0.0) {
      B[i + j * ldb_val] /= diag;
    }
  }
}

// Solve with stored multipliers (backward)
for (int i = 0; i < nn; i++) {
  for (int j = 0; j < nrhs_val; j++) {
    for (int k = i + 1; k < nn; k++) {
      B[i + j * ldb_val] -= A[i + k * lda_val] * B[k + j * ldb_val];
    }
  }
}

// Apply inverse permutations: B = P^{-1}*B
for (int i = nn - 1; i >= 0; i--) {
  int kp = ipiv[i] - 1;
  if (kp != i) {
    for (int j = 0; j < nrhs_val; j++) {
      double temp = B[i + j * ldb_val];
      B[i + j * ldb_val] = B[kp + j * ldb_val];
      B[kp + j * ldb_val] = temp;
    }
  }
}
}
else {
  // Apply permutations: P*B = B
  for (int i = nn - 1; i >= 0; i--) {
    int kp = ipiv[i] - 1;
    if (kp != i) {
      for (int j = 0; j < nrhs_val; j++) {
        double temp = B[i + j * ldb_val];
        B[i + j * ldb_val] = B[kp + j * ldb_val];
        B[kp + j * ldb_val] = temp;
      }
    }
  }

  // Solve with stored multipliers (forward)
  for (int i = 0; i < nn; i++) {
    for (int j = 0; j < nrhs_val; j++) {
      for (int k = 0; k < i; k++) {
        B[i + j * ldb_val] -= A[i + k * lda_val] * B[k + j * ldb_val];
      }
      double diag = A[i + i * lda_val];
      if (diag != 0.0) {
        B[i + j * ldb_val] /= diag;
      }
    }
  }

  // Solve with stored multipliers (backward)
  for (int i = nn - 1; i >= 0; i--) {
    for (int j = 0; j < nrhs_val; j++) {
      for (int k = i + 1; k < nn; k++) {
        B[i + j * ldb_val] -= A[i + k * lda_val] * B[k + j * ldb_val];
      }
    }
  }

  // Apply inverse permutations: B = P^{-1}*B
  for (int i = 0; i < nn; i++) {
    int kp = ipiv[i] - 1;
    if (kp != i) {
      for (int j = 0; j < nrhs_val; j++) {
        double temp = B[i + j * ldb_val];
        B[i + j * ldb_val] = B[kp + j * ldb_val];
        B[kp + j * ldb_val] = temp;
      }
    }
  }
}
}

