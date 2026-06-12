/* SPOSVX - SPD solve with reduced expert-driver behavior. */
#include <blas_reference.h>
#include <ctype.h>
#include <float.h>
#include <string.h>

extern void spotrf_(char *uplo, int *n, float *a, int *lda, int *info);
extern void spotrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, float *b,
                    const int *ldb, int *info);
extern void spoequ_(const int *n, const float *a, const int *lda, float *s, float *scond, float *amax, int *info);
extern void slaqsy_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);
extern float slansy_(const char *norm, const char *uplo, const int *n, const float *a, const int *lda, float *work);
extern void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork,
                    int *info);
extern void sporfs_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, float *b, int *ldb,
                    float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);

static char fb_sposvx_ascii_upper(char value) {
    return (char)toupper((unsigned char)value);
}

static void fb_sposvx_copy_scaled_rhs(int n, int nrhs, const float *b, int ldb, float *x, int ldx, int apply_scale,
                                      const float *s) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            float value = b[row + (rhs * ldb)];
            if (apply_scale) {
                value *= s[row];
            }
            x[row + (rhs * ldx)] = value;
        }
    }
}

static void fb_sposvx_scale_solution(int n, int nrhs, float *x, int ldx, const float *s) {
    for (int rhs = 0; rhs < nrhs; ++rhs) {
        for (int row = 0; row < n; ++row) {
            x[row + (rhs * ldx)] *= s[row];
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void sposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *lda,
                                      float *af, int *ldaf, char *equed, float *s, float *b, int *ldb, float *x,
                                      int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork,
                                      int *info) {
    char fact_ch;
    char uplo_ch;
    char norm = '1';
    float anorm;
    float scond = 1.0F;
    float amax = 0.0F;
    int scale_info = 0;
    int apply_scale = 0;
    int factor_info = 0;
    int refine_info = 0;

    if (!info) {
        return;
    }
    *info = 0;
    if (!fact) {
        *info = -1;
        return;
    }
    if (!uplo) {
        *info = -2;
        return;
    }

    fact_ch = fb_sposvx_ascii_upper(*fact);
    uplo_ch = fb_sposvx_ascii_upper(*uplo);
    if (fact_ch != 'N' && fact_ch != 'F' && fact_ch != 'E') {
        *info = -1;
        return;
    }
    if (uplo_ch != 'U' && uplo_ch != 'L') {
        *info = -2;
        return;
    }
    if (*n < 0) {
        *info = -3;
        return;
    }
    if (*nrhs < 0) {
        *info = -4;
        return;
    }
    if (*lda < ((*n > 0) ? *n : 1)) {
        *info = -6;
        return;
    }
    if (*ldaf < ((*n > 0) ? *n : 1)) {
        *info = -8;
        return;
    }
    if (*ldb < ((*n > 0) ? *n : 1)) {
        *info = -12;
        return;
    }
    if (*ldx < ((*n > 0) ? *n : 1)) {
        *info = -14;
        return;
    }
    if (fact_ch == 'F') {
        char equed_ch;

        if (!equed) {
            *info = -9;
            return;
        }
        equed_ch = fb_sposvx_ascii_upper(*equed);
        if (equed_ch != 'N' && equed_ch != 'Y') {
            *info = -9;
            return;
        }
        if (equed_ch == 'Y') {
            if (!s) {
                *info = -10;
                return;
            }
            for (int i = 0; i < *n; ++i) {
                if (s[i] <= 0.0F) {
                    *info = -10;
                    return;
                }
            }
            apply_scale = 1;
        }
    } else if (equed) {
        *equed = 'N';
    }

    if (*n == 0 || *nrhs == 0) {
        if (rcond) {
            *rcond = 1.0F;
        }
        return;
    }

    if (fact_ch != 'F') {
        memcpy(af, a, (size_t)(*ldaf) * (size_t)(*n) * sizeof(*af));
        if (fact_ch == 'E' && s && equed) {
            spoequ_(n, a, lda, s, &scond, &amax, &scale_info);
            if (scale_info == 0) {
                char equil = 'N';

                slaqsy_(&uplo_ch, n, af, ldaf, s, &scond, &amax, &equil);
                *equed = equil;
                apply_scale = (equil == 'Y');
            } else {
                *equed = 'N';
            }
        }
        if (!apply_scale && s) {
            for (int i = 0; i < *n; ++i) {
                s[i] = 1.0F;
            }
        }
        spotrf_(&uplo_ch, n, af, ldaf, &factor_info);
        if (factor_info != 0) {
            *info = factor_info;
            if (rcond) {
                *rcond = 0.0F;
            }
            return;
        }
    }

    anorm = work ? slansy_(&norm, &uplo_ch, n, a, lda, work) : 0.0F;
    if (rcond) {
        if (work && iwork) {
            spocon_(&uplo_ch, n, af, ldaf, &anorm, rcond, work, iwork, info);
        } else {
            *rcond = 1.0F;
        }
    }
    *info = 0;

    fb_sposvx_copy_scaled_rhs(*n, *nrhs, b, *ldb, x, *ldx, apply_scale, s);
    spotrs_(&uplo_ch, n, nrhs, af, ldaf, x, ldx, info);
    if (*info != 0) {
        return;
    }
    if (apply_scale) {
        fb_sposvx_scale_solution(*n, *nrhs, x, *ldx, s);
    }
    if (ferr && berr) {
        if (work && iwork) {
            sporfs_(&uplo_ch, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx, ferr, berr, work, iwork, &refine_info);
        } else {
            for (int rhs = 0; rhs < *nrhs; ++rhs) {
                ferr[rhs] = 0.0F;
                berr[rhs] = 0.0F;
            }
        }
    }
    if (rcond && *rcond < FLT_EPSILON) {
        *info = *n + 1;
    }
}
