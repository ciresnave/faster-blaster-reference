/* Symmetric subset */
#include <blas_reference.h>

#include <stdlib.h>

static char fb_dsyevx_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

LAPACK_KERNEL FBR_EXPORT void dsyevx_(const char *jobz, const char *range, const char *uplo,
             const int *n, double *a, const int *lda, const double *vl,
             const double *vu, const int *il, const int *iu,
             const double *abstol, int *m, double *w, double *z, const int *ldz,
             double *work, const int *lwork, int *iwork, int *ifail,
             int *info) {
    char jobz_input = '\0';
    char range_input = '\0';
    char uplo_input = '\0';
    char jobz_val;
    char range_val;
    char uplo_val;
    const int n_val = (n != NULL) ? *n : -1;
    const int lda_val = (lda != NULL) ? *lda : 0;
    const int query = (lwork != NULL) && (*lwork == -1);
    const int recommended_lwork = (n_val > 1) ? (26 * n_val) : 1;
    const int recommended_liwork = (n_val > 1) ? (10 * n_val) : 1;
    int ldz_val = 1;
    int want_vectors;

    if (info == NULL) {
        return;
    }
    if (jobz != NULL) {
        jobz_input = jobz[0];
    }
    if (range != NULL) {
        range_input = range[0];
    }
    if (uplo != NULL) {
        uplo_input = uplo[0];
    }
    jobz_val = fb_dsyevx_upper(jobz_input);
    range_val = fb_dsyevx_upper(range_input);
    uplo_val = fb_dsyevx_upper(uplo_input);
    want_vectors = (jobz_val == 'V');
    *info = 0;
    if (m != NULL) {
        *m = 0;
    }
    if (work != NULL) {
        work[0] = (double)recommended_lwork;
    }

    if (jobz_val != 'N' && jobz_val != 'V') {
        *info = -1;
        return;
    }
    if (range_val != 'A' && range_val != 'V' && range_val != 'I') {
        *info = -2;
        return;
    }
    if (uplo_val != 'U' && uplo_val != 'L') {
        *info = -3;
        return;
    }
  if (n_val < 0) {
    *info = -4;
    return;
  }
  if (lda == NULL || lda_val < ((n_val > 0) ? n_val : 1)) {
      *info = -6;
      return;
  }
  if (range_val == 'V') {
      if (vl == NULL) {
          *info = -7;
          return;
      }
      if (vu == NULL || *vu <= *vl) {
          *info = -8;
          return;
      }
  }
  if (range_val == 'I') {
      if (il == NULL || *il < 1 || *il > ((n_val > 0) ? n_val : 1)) {
          *info = -9;
          return;
      }
      if (iu == NULL || *iu < *il || *iu > n_val) {
          *info = -10;
          return;
      }
  }
  if (want_vectors) {
      if (ldz == NULL) {
          *info = -15;
          return;
      }
      ldz_val = *ldz;
      if (ldz_val < ((n_val > 0) ? n_val : 1)) {
          *info = -15;
          return;
      }
  }
  if (work == NULL) {
      *info = -16;
      return;
  }
  if (lwork == NULL) {
      *info = -17;
      return;
  }
  if (iwork == NULL) {
      *info = -18;
      return;
  }
  if (want_vectors && ifail == NULL) {
      *info = -19;
      return;
  }
  if (query) {
      return;
  }
  if (*lwork < recommended_lwork) {
      *info = -17;
      return;
  }
  if (n_val == 0) {
      return;
  }
  if (a == NULL || w == NULL) {
      *info = 1;
      return;
  }
  if (want_vectors && z == NULL) {
      *info = 1;
      return;
  }

  if (n_val == 1) {
      int selected = 0;

      if (range_val == 'A') {
          selected = 1;
      } else if (range_val == 'V') {
          selected = (*vl < a[0] && a[0] <= *vu);
      } else {
          selected = (*il <= 1 && 1 <= *iu);
      }

      if (selected) {
          *m = 1;
          w[0] = a[0];
          if (want_vectors) {
              z[0] = 1.0;
              ifail[0] = 0;
          }
      }
      return;
  }

  {
      int *isuppz = want_vectors ? (int *)malloc((size_t)(2 * n_val) * sizeof(int)) : NULL;
      int *stevr_iwork = (int *)malloc((size_t)recommended_liwork * sizeof(int));
      int stevr_liwork = recommended_liwork;
      int stevr_info = 0;

      if ((want_vectors && isuppz == NULL) || stevr_iwork == NULL) {
          free(isuppz);
          free(stevr_iwork);
          *info = 1;
          return;
      }

      dsyevr_(&jobz_val, &range_val, &uplo_val, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork,
              stevr_iwork, &stevr_liwork, &stevr_info);
      if (want_vectors) {
          int index;

          for (index = 0; index < *m; index++) {
              ifail[index] = 0;
          }
      }
      *info = stevr_info;

      free(isuppz);
      free(stevr_iwork);
  }
}
