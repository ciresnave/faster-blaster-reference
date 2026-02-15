/* dlarzb - Apply block reflector H = I - V*T*V**T to general matrix */
#include <ctype.h>
#include <math.h>
#include <string.h>

LAPACK_AUX void dlarzb_(char *side, char *trans, char *direct, char *storev,
                           int *m, int *n, int *k, int *l, double *v, int *ldv,
                           double *t, int *ldt, double *c, int *ldc,
                           double *work, int *ldwork) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!v || !t || !c || !work)
    return;

  int mm = *m, nn = *n, kk = *k, ll = *l;
  int ldvv = *ldv, ldtt = *ldt, ldcc = *ldc, ldww = *ldwork;
  char sd = toupper(*side);
  char tr = toupper(*trans);

  if (sd == 'L') {
    // Apply H from left: C := H*C = (I - V*T*V**T)*C
    // Work := V**T*C
    memset(work, 0, kk * nn * sizeof(double));
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < kk; i++) {
        for (int p = 0; p < mm; p++) {
          work[i + j * ldww] += v[p + i * ldvv] * c[p + j * ldcc];
        }
      }
    }

    // Work := T*Work
    double *temp = (double *)malloc(kk * nn * sizeof(double));
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < kk; i++) {
        temp[i + j * kk] = 0.0;
        for (int p = 0; p < kk; p++) {
          temp[i + j * kk] += t[i + p * ldtt] * work[p + j * ldww];
        }
      }
    }

    // C := C - V*temp
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        for (int p = 0; p < kk; p++) {
          c[i + j * ldcc] -= v[i + p * ldvv] * temp[p + j * kk];
        }
      }
    }
    free(temp);
  } else {
    // Apply H from right: C := C*H = C*(I - V*T*V**T)
    // Work := C*V
    memset(work, 0, mm * kk * sizeof(double));
    for (int i = 0; i < mm; i++) {
      for (int j = 0; j < kk; j++) {
        for (int p = 0; p < nn; p++) {
          work[i + j * ldww] += c[i + p * ldcc] * v[p + j * ldvv];
        }
      }
    }

    // Work := Work*T
    double *temp = (double *)malloc(mm * kk * sizeof(double));
    for (int i = 0; i < mm; i++) {
      for (int j = 0; j < kk; j++) {
        temp[i + j * mm] = 0.0;
        for (int p = 0; p < kk; p++) {
          temp[i + j * mm] += work[i + p * ldww] * t[p + j * ldtt];
        }
      }
    }

    // C := C - temp*V**T
    for (int i = 0; i < mm; i++) {
      for (int j = 0; j < nn; j++) {
        for (int p = 0; p < kk; p++) {
          c[i + j * ldcc] -= temp[i + p * mm] * v[j + p * ldvv];
        }
      }
    }
    free(temp);
  }
}


