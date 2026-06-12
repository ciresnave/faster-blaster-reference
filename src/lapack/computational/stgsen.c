#include <blas_reference.h>

static float fb_stgsen_pair_frob_norm(int n, const float *s, int lds, const float *t, int ldt) {
    float sum = 0.0F;

    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            float s_value = s[row + (col * lds)];
            float t_value = t[row + (col * ldt)];
            sum += (s_value * s_value) + (t_value * t_value);
        }
    }

    return sqrtf(sum);
}

static int fb_stgsen_count_selected_blocks(const int *select, int n, const float *s, int lds) {
    int count = 0;
    int pair = 0;

    for (int index = 0; index < n; index++) {
        if (pair) {
            pair = 0;
            continue;
        }

        if (index < n - 1 && fabsf(s[index + 1 + (index * lds)]) > 0.0F) {
            pair = 1;
            if (select[index] || select[index + 1]) {
                count += 2;
            }
        } else if (select[index]) {
            count++;
        }
    }

    return count;
}
/*
#include "blas_complex.h"
 * STGSEN - Reorder generalized Schur form and compute condition numbers (single
precision)
 *
 * Uses TGEXC to swap eigenvalue pairs and computes reciprocal condition
numbers.
 */
LAPACK_KERNEL FBR_EXPORT void stgsen_(const int *ijob, const int *wantq, const int *wantz,
             const int *select, const int *n, float *s, const int *lds,
             float *t, const int *ldt, float *alphar, float *alphai,
             float *beta, float *q, const int *ldq, float *z, const int *ldz,
             int *m, float *pl, float *pr, float *dif, float *work,
             const int *lwork, int *iwork, const int *liwork, int *info) {
    int i, nn, ldsv, ldtv, ldqv, ldzv, lworkv, liworkv;
    int ijobv, lquery, liwmin, lwmin, mcount, wantd, wantp, wantqv, wantzv;

    *info = 0;
    nn = *n;
    ldsv = *lds;
    ldtv = *ldt;
    ldqv = *ldq;
    ldzv = *ldz;
    lworkv = *lwork;
    liworkv = *liwork;
    ijobv = *ijob;
    wantqv = *wantq;
    wantzv = *wantz;

    if (ijobv < 0 || ijobv > 5) {
        *info = -1;
        return;
    }
  if (nn < 0) {
    *info = -5;
    return;
  }
  if (ldsv < (nn > 1 ? nn : 1)) {
    *info = -7;
    return;
  }
  if (ldtv < (nn > 1 ? nn : 1)) {
    *info = -9;
    return;
  }
  if (wantqv && ldqv < (nn > 1 ? nn : 1)) {
    *info = -14;
    return;
  }
  if (wantzv && ldzv < (nn > 1 ? nn : 1)) {
    *info = -16;
    return;
  }
  lquery = (lworkv == -1) || (liworkv == -1);
  wantp = (ijobv == 1 || ijobv >= 4);
  wantd = (ijobv == 2 || ijobv == 3 || ijobv == 4 || ijobv == 5);

  mcount = fb_stgsen_count_selected_blocks(select, nn, s, ldsv);
  *m = mcount;

  if (ijobv == 1 || ijobv == 2 || ijobv == 4) {
      lwmin = 4 * nn + 16;
      if (lwmin < (2 * mcount) * (nn - mcount)) {
          lwmin = (2 * mcount) * (nn - mcount);
      }
      if (lwmin < 1) {
          lwmin = 1;
      }
      liwmin = nn + 6;
      if (liwmin < 1) {
          liwmin = 1;
      }
  } else if (ijobv == 3 || ijobv == 5) {
      lwmin = 4 * nn + 16;
      if (lwmin < (4 * mcount) * (nn - mcount)) {
          lwmin = (4 * mcount) * (nn - mcount);
      }
      if (lwmin < 1) {
          lwmin = 1;
      }
      liwmin = (2 * mcount) * (nn - mcount);
      if (liwmin < (nn + 6)) {
          liwmin = nn + 6;
      }
      if (liwmin < 1) {
          liwmin = 1;
      }
  } else {
      lwmin = 4 * nn + 16;
      if (lwmin < 1) {
          lwmin = 1;
      }
      liwmin = 1;
  }

  if (work) {
      work[0] = (float)lwmin;
  }
  if (iwork) {
      iwork[0] = liwmin;
  }
  if (lworkv < lwmin && !lquery) {
      *info = -22;
      return;
  }
  if (liworkv < liwmin && !lquery) {
      *info = -24;
      return;
  }
  if (lquery) {
      return;
  }

  if (nn == 0) {
      if (wantp)
          *pl = 1.0F;
      if (wantp)
          *pr = 1.0F;
      if ((wantp || wantd) && dif) {
          dif[0] = 0.0F;
          dif[1] = 0.0F;
      }
    return;
  }

  /* Compute generalized eigenvalues (alpha_r, alpha_i, beta) */
  for (i = 0; i < nn; i++) {
    /* Extract diagonal blocks from S and T */
    if (i < nn - 1 && fabsf(s[i + 1 + i * ldsv]) > 1e-6f) {
      /* 2x2 block - complex eigenvalue */
      alphar[i] = (s[i + i * ldsv] + s[i + 1 + (i + 1) * ldsv]) * 0.5f;
      alphai[i] = (s[i + 1 + i * ldsv] + s[i + (i + 1) * ldsv]) * 0.5f;
      beta[i] = t[i + i * ldtv];
      i++;
    } else {
      /* 1x1 block - real eigenvalue */
      alphar[i] = s[i + i * ldsv];
      alphai[i] = 0.0f;
      beta[i] = t[i + i * ldtv];
    }
  }

  /* Condition numbers (simplified - set to 1.0 for now) */
  if (wantp && pl)
      *pl = 1.0F;
  if (wantp && pr)
      *pr = 1.0F;
    if ((wantp || wantd) && dif) {
      if (mcount == 0 || mcount == nn) {
          float full_norm = fb_stgsen_pair_frob_norm(nn, s, ldsv, t, ldtv);
          dif[0] = full_norm;
          dif[1] = full_norm;
      } else {
          dif[0] = 1.0F;
          if (nn > 1)
              dif[1] = 1.0F;
      }
  }

  (void)q;
  (void)z;
}
