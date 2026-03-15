#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slascl_(const char *type, const int *kl, const int *ku, const float *cfrom, const float *cto,
                        const int *m, const int *n, float *A, const int *lda, int *info) {
    {
        *info = 0;
        if (*cfrom == 0.0f) {
            {
                *info = -4;
                return;
            }
        }

        float scale = *cto / *cfrom;

        if (*type == 'G' || *type == 'g') {
            {
                // General matrix
                for (int j = 0; j < *n; j++)
                    for (int i = 0; i < *m; i++)
                        A[i + j * *lda] *= scale;
            }
        } else if (*type == 'U' || *type == 'u') {
            {
                // Upper triangular
                for (int j = 0; j < *n; j++)
                    for (int i = 0; i <= j && i < *m; i++)
                        A[i + j * *lda] *= scale;
            }
        } else if (*type == 'L' || *type == 'l') {
            {
                // Lower triangular
                for (int j = 0; j < *n; j++)
                    for (int i = j; i < *m; i++)
                        A[i + j * *lda] *= scale;
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlascl_(const char *type, const int *kl, const int *ku, const double *cfrom, const double *cto,
                        const int *m, const int *n, double *A, const int *lda, int *info) {
    {
        *info = 0;
        if (*cfrom == 0.0) {
            {
                *info = -4;
                return;
            }
        }

        double scale = *cto / *cfrom;

        if (*type == 'G' || *type == 'g') {
            {
                for (int j = 0; j < *n; j++)
                    for (int i = 0; i < *m; i++)
                        A[i + j * *lda] *= scale;
            }
        } else if (*type == 'U' || *type == 'u') {
            {
                for (int j = 0; j < *n; j++)
                    for (int i = 0; i <= j && i < *m; i++)
                        A[i + j * *lda] *= scale;
            }
        } else if (*type == 'L' || *type == 'l') {
            {
                for (int j = 0; j < *n; j++)
                    for (int i = j; i < *m; i++)
                        A[i + j * *lda] *= scale;
            }
        }
    }
}

/* dlascl: no-underscore C alias for Fortran-convention dlascl_ */
FBR_EXPORT void dlascl(const char *type, const int *kl, const int *ku, const double *cfrom, const double *cto,
                        const int *m, const int *n, double *A, const int *lda, int *info) {
    dlascl_(type, kl, ku, cfrom, cto, m, n, A, lda, info);
}

/* slascl: no-underscore C alias for Fortran-convention slascl_ */
FBR_EXPORT void slascl(const char *type, const int *kl, const int *ku, const float *cfrom, const float *cto,
                        const int *m, const int *n, float *A, const int *lda, int *info) {
    slascl_(type, kl, ku, cfrom, cto, m, n, A, lda, info);
}
