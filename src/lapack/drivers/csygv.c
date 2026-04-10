#include <stdint.h>

#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void csygst_(int *itype, char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    int *info);
extern void ctrsm_(char *side, char *uplo, char *trans, char *diag, int *m, int *n, float _Complex *alpha,
                   const float _Complex *a, int *lda, float _Complex *b, int *ldb);
int cgeev_ref(const char *jobvl, const char *jobvr, int n, float _Complex *a, int lda, float _Complex *w,
              float _Complex *vl, int ldvl, float _Complex *vr, int ldvr);

static int fb_csygv_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_csygv_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static void fb_csygv_unpack_symmetric(float _Complex *dst, int lddst, const float _Complex *src, int ldsrc, int n,
                                      int upper) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if (upper) {
                dst[row + col * lddst] = (row <= col) ? src[row + col * ldsrc] : src[col + row * ldsrc];
            } else {
                dst[row + col * lddst] = (row >= col) ? src[row + col * ldsrc] : src[col + row * ldsrc];
            }
        }
    }
}

static void fb_csygv_fill_triangle_from_full(float _Complex *dst, int lddst, const float _Complex *src, int ldasrc,
                                             int n, int upper) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if ((upper && row <= col) || (!upper && row >= col)) {
                dst[row + col * lddst] = src[row + col * ldasrc];
            }
        }
    }
}

static void fb_csygv_restore_full_from_triangle(float _Complex *matrix, int lda, int n, int upper) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if (upper && row > col) {
                matrix[row + col * lda] = matrix[col + row * lda];
            }
            if (!upper && row < col) {
                matrix[row + col * lda] = matrix[col + row * lda];
            }
        }
    }
}

static int fb_csygv_factorize_lower(float _Complex *matrix, int lda, int n) {
    for (int col = 0; col < n; ++col) {
        float _Complex diagonal = matrix[col + col * lda];
        for (int inner = 0; inner < col; ++inner) {
            diagonal -= matrix[col + inner * lda] * matrix[col + inner * lda];
        }
        if (cabsf(diagonal) == 0.0f) {
            return col + 1;
        }
        matrix[col + col * lda] = csqrtf(diagonal);
        if (cabsf(matrix[col + col * lda]) == 0.0f) {
            return col + 1;
        }
        for (int row = col + 1; row < n; ++row) {
            float _Complex entry = matrix[row + col * lda];
            for (int inner = 0; inner < col; ++inner) {
                entry -= matrix[row + inner * lda] * matrix[col + inner * lda];
            }
            matrix[row + col * lda] = entry / matrix[col + col * lda];
        }
        for (int row = 0; row < col; ++row) {
            matrix[row + col * lda] = 0.0f;
        }
    }
    return 0;
}

static int fb_csygv_factorize_upper(float _Complex *matrix, int lda, int n) {
    for (int col = 0; col < n; ++col) {
        float _Complex diagonal = matrix[col + col * lda];
        for (int inner = 0; inner < col; ++inner) {
            diagonal -= matrix[inner + col * lda] * matrix[inner + col * lda];
        }
        if (cabsf(diagonal) == 0.0f) {
            return col + 1;
        }
        matrix[col + col * lda] = csqrtf(diagonal);
        if (cabsf(matrix[col + col * lda]) == 0.0f) {
            return col + 1;
        }
        for (int next = col + 1; next < n; ++next) {
            float _Complex entry = matrix[col + next * lda];
            for (int inner = 0; inner < col; ++inner) {
                entry -= matrix[inner + col * lda] * matrix[inner + next * lda];
            }
            matrix[col + next * lda] = entry / matrix[col + col * lda];
        }
        for (int row = col + 1; row < n; ++row) {
            matrix[row + col * lda] = 0.0f;
        }
    }
    return 0;
}

static void fb_csygv_left_triangular_multiply(const float _Complex *factor, int ldf, int n, int upper, int transpose,
                                              float _Complex *matrix, int ldm) {
    float _Complex *temp = (float _Complex *)calloc((size_t)n * (size_t)n, sizeof(float _Complex));
    if (temp == NULL) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            float _Complex sum = 0.0f;
            if (!transpose) {
                if (upper) {
                    for (int inner = row; inner < n; ++inner) {
                        sum += factor[row + inner * ldf] * matrix[inner + col * ldm];
                    }
                } else {
                    for (int inner = 0; inner <= row; ++inner) {
                        sum += factor[row + inner * ldf] * matrix[inner + col * ldm];
                    }
                }
            } else {
                if (upper) {
                    for (int inner = 0; inner <= row; ++inner) {
                        sum += factor[inner + row * ldf] * matrix[inner + col * ldm];
                    }
                } else {
                    for (int inner = row; inner < n; ++inner) {
                        sum += factor[inner + row * ldf] * matrix[inner + col * ldm];
                    }
                }
            }
            temp[row + col * n] = sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            matrix[row + col * ldm] = temp[row + col * n];
        }
    }
    free(temp);
}

LAPACK_AUX FBR_EXPORT void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                                  float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork,
                                  int *info) {
    const int nn = (n != NULL) ? *n : 0;
    const int full_lda = (nn > 1) ? nn : 1;
    const int want_vectors = (jobz != NULL) && (jobz[0] == 'V' || jobz[0] == 'v');
    const int upper = (uplo != NULL) && (uplo[0] == 'U' || uplo[0] == 'u');
    const int required_lwork = (nn > 1) ? (nn * nn + 2 * nn) : 1;
    float _Complex *full_a = NULL;
    float _Complex *full_b = NULL;
    float _Complex *eigenvalues = NULL;
    float _Complex *right_vectors = NULL;
    const char jobvl = 'N';
    const char jobvr = want_vectors ? 'V' : 'N';
    const float _Complex alpha = 1.0f + 0.0f * _Complex_I;
    int chol_info = 0;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (work != NULL && lwork != NULL && *lwork == -1) {
        work[0] = (float _Complex)required_lwork;
        if (rwork != NULL) {
            rwork[0] = (float)((nn > 1) ? (2 * nn) : 1);
        }
        return;
    }

    if (itype == NULL || !(*itype >= 1 && *itype <= 3)) {
        *info = -1;
        return;
    }
    if (jobz == NULL || !fb_csygv_valid_jobz(jobz[0])) {
        *info = -2;
        return;
    }
    if (uplo == NULL || !fb_csygv_valid_uplo(uplo[0])) {
        *info = -3;
        return;
    }
    if (n == NULL || nn < 0) {
        *info = -4;
        return;
    }
    if (a == NULL || lda == NULL || *lda < ((nn > 0) ? nn : 1)) {
        *info = -6;
        return;
    }
    if (b == NULL || ldb == NULL || *ldb < ((nn > 0) ? nn : 1)) {
        *info = -8;
        return;
    }
    if (w == NULL) {
        *info = -9;
        return;
    }
    if (work == NULL) {
        *info = -10;
        return;
    }
    if (lwork == NULL || *lwork < required_lwork) {
        *info = -11;
        return;
    }
    if (nn == 0) {
        return;
    }

    full_a = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    full_b = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    eigenvalues = (float _Complex *)calloc((size_t)nn, sizeof(float _Complex));
    if (want_vectors) {
        right_vectors = (float _Complex *)calloc((size_t)full_lda * (size_t)nn, sizeof(float _Complex));
    }
    if (full_a == NULL || full_b == NULL || eigenvalues == NULL || (want_vectors && right_vectors == NULL)) {
        free(full_a);
        free(full_b);
        free(eigenvalues);
        free(right_vectors);
        *info = -100;
        return;
    }

    fb_csygv_unpack_symmetric(full_a, full_lda, a, *lda, nn, upper);
    fb_csygv_unpack_symmetric(full_b, full_lda, b, *ldb, nn, upper);

    chol_info = upper ? fb_csygv_factorize_upper(full_b, full_lda, nn) : fb_csygv_factorize_lower(full_b, full_lda, nn);
    if (chol_info != 0) {
        free(full_a);
        free(full_b);
        free(eigenvalues);
        free(right_vectors);
        *info = nn + chol_info;
        return;
    }

    {
        char mutable_uplo = upper ? 'U' : 'L';
        csygst_(itype, &mutable_uplo, n, full_a, (int *)&full_lda, full_b, (int *)&full_lda, info);
    }
    if (*info != 0) {
        free(full_a);
        free(full_b);
        free(eigenvalues);
        free(right_vectors);
        return;
    }

    fb_csygv_restore_full_from_triangle(full_a, full_lda, nn, upper);
    if (cgeev_ref(&jobvl, &jobvr, nn, full_a, full_lda, eigenvalues, NULL, 1, right_vectors, full_lda) != 0) {
        free(full_a);
        free(full_b);
        free(eigenvalues);
        free(right_vectors);
        *info = -100;
        return;
    }

    for (int index = 0; index < nn; ++index) {
        w[index] = crealf(eigenvalues[index]);
    }

    if (want_vectors) {
        if (*itype == 1 || *itype == 2) {
            char side = 'L';
            char triangular = upper ? 'U' : 'L';
            char transpose = upper ? 'N' : 'T';
            char diagonal = 'N';
            ctrsm_(&side, &triangular, &transpose, &diagonal, n, n, (float _Complex *)&alpha, full_b, (int *)&full_lda,
                   right_vectors, (int *)&full_lda);
        } else {
            fb_csygv_left_triangular_multiply(full_b, full_lda, nn, upper, upper, right_vectors, full_lda);
        }
        for (int col = 0; col < nn; ++col) {
            for (int row = 0; row < nn; ++row) {
                a[row + col * (*lda)] = right_vectors[row + col * full_lda];
            }
        }
    } else {
        fb_csygv_fill_triangle_from_full(a, *lda, full_a, full_lda, nn, upper);
    }

    free(full_a);
    free(full_b);
    free(eigenvalues);
    free(right_vectors);
}
