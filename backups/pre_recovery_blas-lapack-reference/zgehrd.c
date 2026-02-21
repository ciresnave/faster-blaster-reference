#include "blas_complex.h"
/* zgehrd - Reduce double_complex general matrix to upper Hessenberg form */   \
#include<string.h> #include<math.h> void zgehrd_(                              \
LAPACK_AUX
    int *n, int *ilo, int *ihi, double *a, int *lda, double *tau,              \
    double *work, int *lwork, int *info){                                      \
    int nn = *n, iloi = *ilo - 1,                                              \
    ihii =                                                                     \
        *ihi -                                                                 \
        1; // Convert to 0-based     int ldaa = *lda, lworkk = *lwork; *info =
           // 0;          // Parameter validation     if (nn < 0) { *info = -1;
           // return;     }     if (iloi < 0 || iloi >= nn) {         *info =
           // -2;         return;     }     if (ihii < iloi || ihii >= nn) {
           // *info = -3;         return;     }     if (ldaa < nn) { *info = -5;
           // return;     }          // Workspace query     if (lworkk == -1) {
           // work[0] = (double)(nn);         work[1] = 0.0;         return; }
           // if (!a || !tau) { *info = -1; return; }          // Nothing to do
           // if matrix is too small     if (ihii - iloi < 1) return; // Reduce
           // columns iloi+1:ihii to Hessenberg form using Householder
           // reflections     for (int i = iloi; i < ihii; i++) {         //
           // Generate Householder reflector H(i) to annihilate A(i+2:ihi,i) int
           // col_len = ihii - i;         if (col_len > 1) {             //
           // Compute Householder vector to zero out A[i+2:ihii, i] double
           // alpha_r = a[2*((i+1) + i*ldaa)];             double alpha_i =
           // a[2*((i+1) + i*ldaa) + 1];             double norm = 0.0; for (int
           // k = i+1; k <= ihii; k++) {                 int idx = 2*(k +
           // i*ldaa);                 double vr = a[idx], vi = a[idx+1]; norm
           // += vr*vr + vi*vi;             }             norm = sqrt(norm); if
           // (norm > 0.0) {                 double beta = sqrt(alpha_r*alpha_r
           // + alpha_i*alpha_i + norm*norm);                 if (alpha_r < 0.0)
           // beta = -beta;                                  tau[2*i] = (beta -
           // alpha_r) / beta;                 tau[2*i+1] = -alpha_i / beta;
           // double scale = 1.0 / (alpha_r - beta);                 for (int k
           // = i+2; k <= ihii; k++) {                     int idx = 2*(k +
           // i*ldaa);                     a[idx] *= scale; a[idx+1] *= scale;
           // }                                  a[2*((i+1) + i*ldaa)] = beta;
           // a[2*((i+1) + i*ldaa) + 1] = 0.0;             } else { tau[2*i] =
           // 0.0;                 tau[2*i+1] = 0.0;             }         }
           // else {             tau[2*i] = 0.0;             tau[2*i+1] = 0.0;
           // }     } }



