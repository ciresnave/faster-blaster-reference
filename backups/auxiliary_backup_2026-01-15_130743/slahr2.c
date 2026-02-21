/* slahr2 - Reduce columns to Hessenberg form (blocked) */
LAPACK_AUX void slahr2_(int *n, int *k, int *nb, float *a, int *lda,
                           float *tau, float *t, int *ldt, float *y, int *ldy) {
  if (!n || !k || !nb || !a || !lda || !tau || !t || !ldt || !y || !ldy)
    return;

  int nn = *n, kk = *k, nblock = *nb;

  if (nn <= 1 || nblock <= 0)
    return;

  // Simple implementation: generate Householder reflectors for each column
  for (int i = 0; i < nblock && i < kk; i++) {
    // Generate Householder reflector for column i
    float alpha = a[kk + i + i * (*lda)];
    float norm = 0.0f;

    for (int j = kk + i + 1; j < nn; j++) {
      float val = a[j + i * (*lda)];
      norm += val * val;
    }
    norm = sqrtf(alpha * alpha + norm);

    if (norm != 0.0f) {
      if (alpha >= 0.0f)
        norm = -norm;
      tau[i] = (norm - alpha) / norm;

      float beta = 1.0f / (alpha - norm);
      for (int j = kk + i + 1; j < nn; j++) {
        a[j + i * (*lda)] *= beta;
      }
      a[kk + i + i * (*lda)] = norm;
    } else {
      tau[i] = 0.0f;
    }
  }
}



