#include <math.h>

/* ssytrf - Real symmetric indefinite factorization using Bunch-Kaufman */
LAPACK_KERNEL void ssytrf_(const char *uplo, const int *n, float *a, const int *lda,
             int *ipiv, float *work, const int *lwork, int *info) {
  int nn = *n, ldav = *lda, lworkv = *lwork;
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
  if (ldav < (nn > 1 ? nn : 1)) {
    *info = -4;
    return;
  }
  if (lworkv != -1 && lworkv < nn) {
    *info = -7;
    return;
  }

  if (lworkv == -1) {
    work[0] = nn + 0.5f;
    return;
  }

  if (nn == 0)
    return;

  int upper = (uplo[0] == 'U' || uplo[0] == 'u');

  if (upper) {
    /* Upper triangular: process from bottom-right to top-left */
    for (int k = nn - 1; k >= 0; k--) {
      /* Find pivot in column k, rows 0..k */
      int pivot = k;
      float pivot_val = fabsf(a[k + k * ldav]);

      for (int i = 0; i < k; i++) {
        float val = fabsf(a[i + k * ldav]);
        if (val > pivot_val) {
          pivot_val = val;
          pivot = i;
        }
      }

      ipiv[k] = (pivot >= k) ? (k + 1) : (pivot + 1);

      if (pivot_val == 0.0f) {
        if (*info == 0)
          *info = k + 1;
        continue;
      }

      /* Swap rows and columns if pivot != k */
      if (pivot != k) {
        for (int j = 0; j < pivot; j++) {
          float temp = a[j + pivot * ldav];
          a[j + pivot * ldav] = a[j + k * ldav];
          a[j + k * ldav] = temp;
        }
        for (int j = pivot + 1; j < k; j++) {
          float temp = a[pivot + j * ldav];
          a[pivot + j * ldav] = a[j + k * ldav];
          a[j + k * ldav] = temp;
        }
        float temp = a[pivot + pivot * ldav];
        a[pivot + pivot * ldav] = a[k + k * ldav];
        a[k + k * ldav] = temp;
      }

      /* Update the submatrix a[0..k-1, 0..k-1] */
      if (k > 0) {
        float d = a[k + k * ldav];

        for (int i = 0; i < k; i++) {
          float factor = a[i + k * ldav] / d;
          for (int j = 0; j < i; j++) {
            a[j + i * ldav] -= a[j + k * ldav] * factor;
          }
          a[i + i * ldav] -= a[i + k * ldav] * factor;
          a[i + k * ldav] = factor;
        }
      }
    }
  } else {
    /* Lower triangular: process from top-left to bottom-right */
    for (int k = 0; k < nn; k++) {
      /* Find pivot in column k, rows k..nn-1 */
      int pivot = k;
      float pivot_val = fabsf(a[k + k * ldav]);

      for (int i = k + 1; i < nn; i++) {
        float val = fabsf(a[i + k * ldav]);
        if (val > pivot_val) {
          pivot_val = val;
          pivot = i;
        }
      }

      ipiv[k] = (pivot == k) ? (k + 1) : (pivot + 1);

      if (pivot_val == 0.0f) {
        if (*info == 0)
          *info = k + 1;
        continue;
      }

      /* Swap rows and columns if pivot != k */
      if (pivot != k) {
        for (int j = 0; j < k; j++) {
          float temp = a[pivot + j * ldav];
          a[pivot + j * ldav] = a[k + j * ldav];
          a[k + j * ldav] = temp;
        }
        for (int j = k + 1; j < pivot; j++) {
          float temp = a[pivot + j * ldav];
          a[pivot + j * ldav] = a[j + k * ldav];
          a[j + k * ldav] = temp;
        }
        float temp = a[pivot + pivot * ldav];
        a[pivot + pivot * ldav] = a[k + k * ldav];
        a[k + k * ldav] = temp;
      }

      /* Update the submatrix a[k+1..nn-1, k+1..nn-1] */
      if (k < nn - 1) {
        float d = a[k + k * ldav];

        for (int i = k + 1; i < nn; i++) {
          float factor = a[i + k * ldav] / d;
          for (int j = k + 1; j < i; j++) {
            a[i + j * ldav] -= a[j + k * ldav] * factor;
          }
          a[i + i * ldav] -= a[i + k * ldav] * factor;
          a[i + k * ldav] = factor;
        }
      }
    }
  }
}

for (int i = 0; i < k; i++) {
  float val = fabsf(A[i + k * lda_val]);
  if (val > pivot_val) {
    pivot_val = val;
    pivot = i;
  }
}

ipiv[k] = pivot + 1;

if (pivot_val == 0.0f) {
  *info = k + 1;
  return;
}

// Swap rows and columns if needed
if (pivot != k) {
  for (int j = 0; j < k; j++) {
    float temp = A[pivot + j * lda_val];
    A[pivot + j * lda_val] = A[k + j * lda_val];
    A[k + j * lda_val] = temp;
  }
  for (int j = pivot + 1; j < k; j++) {
    float temp = A[pivot + j * lda_val];
    A[pivot + j * lda_val] = A[j + k * lda_val];
    A[j + k * lda_val] = temp;
  }
  float temp = A[pivot + pivot * lda_val];
  A[pivot + pivot * lda_val] = A[k + k * lda_val];
  A[k + k * lda_val] = temp;
}

// Update rows above
if (k > 0) {
  float d = A[k + k * lda_val];
  for (int i = 0; i < k; i++) {
    for (int j = 0; j < i; j++) {
      A[j + i * lda_val] -= A[j + k * lda_val] * A[i + k * lda_val] / d;
    }
    A[i + i * lda_val] -= A[i + k * lda_val] * A[i + k * lda_val] / d;
    A[i + k * lda_val] /= d;
  }
}
}
}
else {
  // Lower triangular factorization
  for (int k = 0; k < nn; k++) {
    // Find pivot
    int pivot = k;
    float pivot_val = fabsf(A[k + k * lda_val]);

    for (int i = k + 1; i < nn; i++) {
      float val = fabsf(A[i + k * lda_val]);
      if (val > pivot_val) {
        pivot_val = val;
        pivot = i;
      }
    }

    ipiv[k] = pivot + 1;

    if (pivot_val == 0.0f) {
      *info = k + 1;
      return;
    }

    // Swap rows and columns if needed
    if (pivot != k) {
      for (int j = 0; j < k; j++) {
        float temp = A[pivot + j * lda_val];
        A[pivot + j * lda_val] = A[k + j * lda_val];
        A[k + j * lda_val] = temp;
      }
      for (int j = k + 1; j < pivot; j++) {
        float temp = A[pivot + j * lda_val];
        A[pivot + j * lda_val] = A[j + k * lda_val];
        A[j + k * lda_val] = temp;
      }
      float temp = A[pivot + pivot * lda_val];
      A[pivot + pivot * lda_val] = A[k + k * lda_val];
      A[k + k * lda_val] = temp;
    }

    // Update rows below
    if (k < nn - 1) {
      float d = A[k + k * lda_val];
      for (int i = k + 1; i < nn; i++) {
        for (int j = k + 1; j < i; j++) {
          A[i + j * lda_val] -= A[i + k * lda_val] * A[j + k * lda_val] / d;
        }
        A[i + i * lda_val] -= A[i + k * lda_val] * A[i + k * lda_val] / d;
        A[i + k * lda_val] /= d;
      }
    }
  }
}
}

