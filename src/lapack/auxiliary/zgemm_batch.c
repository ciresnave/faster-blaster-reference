/* zgemm_batch - Batch complex matrix multiply */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zgemm_batch_(char *transa, char *transb, int *m, int *n,
                                int *k, float *alpha, float *a, int *lda,
                                float *b, int *ldb, float *beta, float *c,
                                int *ldc, int *batch_size, int *info) {
  int mm = *m, nn = *n, kk = *k, ldaa = *lda, ldbb = *ldb, ldcc = *ldc,
      bs = *batch_size;
  char ta = *transa, tb = *transb;
  *info = 0;
  if (!a || !b || !c) {
    *info = -1;
    return;
  }
  if (mm < 0 || nn < 0 || kk < 0) {
    *info = -2;
    return;
  }

  // alpha and beta are complex [re, im]
  double alpha_r = alpha[0], alpha_i = alpha[1];
  double beta_r = alpha[2], beta_i = alpha[3];

  // Process each batch
  for (int batch = 0; batch < bs; batch++) {
    int a_offset = batch * mm * kk * 2;
    int b_offset = batch * kk * nn * 2;
    int c_offset = batch * mm * nn * 2;

    // C := beta*C for this batch
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int cidx = c_offset + 2 * (i + j * ldcc);
        double cr = c[cidx], ci = c[cidx + 1];
        c[cidx] = beta_r * cr - beta_i * ci;
        c[cidx + 1] = beta_r * ci + beta_i * cr;
      }
    }

    // C := alpha*A*B + C for this batch (simple N-N case)
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        double sum_r = 0.0, sum_i = 0.0;

        for (int p = 0; p < kk; p++) {
          int aidx = a_offset + 2 * (i + p * ldaa);
          int bidx = b_offset + 2 * (p + j * ldbb);
          double ar = a[aidx], ai = a[aidx + 1];
          double br = b[bidx], bi = b[bidx + 1];

          sum_r += ar * br - ai * bi;
          sum_i += ar * bi + ai * br;
        }

        int cidx = c_offset + 2 * (i + j * ldcc);
        c[cidx] += alpha_r * sum_r - alpha_i * sum_i;
        c[cidx + 1] += alpha_r * sum_i + alpha_i * sum_r;
      }
    }
  }
}


