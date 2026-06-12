#ifndef LAPACK_SYEV_REAL_FN
#error LAPACK_SYEV_REAL_FN must be defined before including this template.
#endif

#ifndef LAPACK_SYEV_LABEL
#error LAPACK_SYEV_LABEL must be defined before including this template.
#endif

#ifndef LAPACK_SYEV_REAL_TYPE
#error LAPACK_SYEV_REAL_TYPE must be defined before including this template.
#endif

#ifndef LAPACK_SYEV_VALUE
#error LAPACK_SYEV_VALUE must be defined before including this template.
#endif

#ifndef LAPACK_SYEV_ASSERT_REAL_EQ
#error LAPACK_SYEV_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stdio.h>

static void syev_assert_real_array_close(const LAPACK_SYEV_REAL_TYPE *actual,
                                         const LAPACK_SYEV_REAL_TYPE *expected,
                                         int length,
                                         const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        LAPACK_SYEV_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void syev_assert_column_normalized(const LAPACK_SYEV_REAL_TYPE *vectors,
                                          int n,
                                          int lda,
                                          int column,
                                          const char *label) {
    LAPACK_SYEV_REAL_TYPE norm_sq = LAPACK_SYEV_VALUE(0.0);
    char message[128];

    for (int row = 0; row < n; ++row) {
        const LAPACK_SYEV_REAL_TYPE value = vectors[row + (column * lda)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    LAPACK_SYEV_ASSERT_REAL_EQ(norm_sq, LAPACK_SYEV_VALUE(1.0), message);
}

static void syev_assert_columns_orthogonal(const LAPACK_SYEV_REAL_TYPE *vectors,
                                           int n,
                                           int lda,
                                           int left_col,
                                           int right_col,
                                           const char *label) {
    LAPACK_SYEV_REAL_TYPE dot = LAPACK_SYEV_VALUE(0.0);
    char message[128];

    for (int row = 0; row < n; ++row) {
        dot += vectors[row + (left_col * lda)] * vectors[row + (right_col * lda)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    LAPACK_SYEV_ASSERT_REAL_EQ(dot, LAPACK_SYEV_VALUE(0.0), message);
}

static void syev_assert_symmetric_residual(const LAPACK_SYEV_REAL_TYPE *matrix,
                                           int n,
                                           int lda,
                                           const LAPACK_SYEV_REAL_TYPE *vectors,
                                           int column,
                                           LAPACK_SYEV_REAL_TYPE eigenvalue,
                                           const char *label) {
    for (int row = 0; row < n; ++row) {
        LAPACK_SYEV_REAL_TYPE accum = LAPACK_SYEV_VALUE(0.0);
        char message[128];

        for (int col = 0; col < n; ++col) {
            accum += matrix[row + (col * lda)] * vectors[col + (column * lda)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        LAPACK_SYEV_ASSERT_REAL_EQ(accum, eigenvalue * vectors[row + (column * lda)], message);
    }
}

static void test_syev_basic(void) {
    TEST_SUITE(LAPACK_SYEV_LABEL " basic");

    TEST_CASE("Invalid jobz returns argument error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        LAPACK_SYEV_REAL_TYPE a[4] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0),
        };
        int lda = 2;
        LAPACK_SYEV_REAL_TYPE w[2] = {0};
        LAPACK_SYEV_REAL_TYPE work[16] = {0};
        int lwork = 16;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, LAPACK_SYEV_LABEL " rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        char jobz = 'N';
        char uplo = 'X';
        int n = 2;
        LAPACK_SYEV_REAL_TYPE a[4] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0),
        };
        int lda = 2;
        LAPACK_SYEV_REAL_TYPE w[2] = {0};
        LAPACK_SYEV_REAL_TYPE work[16] = {0};
        int lwork = 16;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, LAPACK_SYEV_LABEL " rejects invalid uplo");
    }

    TEST_CASE("Invalid lda returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 2;
        LAPACK_SYEV_REAL_TYPE a[4] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0),
        };
        int lda = 1;
        LAPACK_SYEV_REAL_TYPE w[2] = {0};
        LAPACK_SYEV_REAL_TYPE work[16] = {0};
        int lwork = 16;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, -5, LAPACK_SYEV_LABEL " validates lda");
    }

    TEST_CASE("Insufficient lwork returns argument error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        LAPACK_SYEV_REAL_TYPE a[9] = {0};
        int lda = 3;
        LAPACK_SYEV_REAL_TYPE w[3] = {0};
        LAPACK_SYEV_REAL_TYPE work[7] = {0};
        int lwork = 7;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, LAPACK_SYEV_LABEL " validates lwork");
    }

    TEST_CASE("Workspace query returns recommended size");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        LAPACK_SYEV_REAL_TYPE a[9] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(0.0),
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(0.0),
            LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(5.0),
        };
        int lda = 3;
        LAPACK_SYEV_REAL_TYPE w[3] = {0};
        LAPACK_SYEV_REAL_TYPE work[1] = {0};
        int lwork = -1;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYEV_LABEL " workspace query info");
        LAPACK_SYEV_ASSERT_REAL_EQ(work[0], LAPACK_SYEV_VALUE(78.0), LAPACK_SYEV_LABEL " workspace query lwork");
    }

    TEST_CASE("Minimal lwork still computes sorted eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        LAPACK_SYEV_REAL_TYPE a[9] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(99.0), LAPACK_SYEV_VALUE(-7.0),
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(13.0),
            LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(5.0),
        };
        LAPACK_SYEV_REAL_TYPE expected_w[3] = {
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(3.0), LAPACK_SYEV_VALUE(5.0),
        };
        int lda = 3;
        LAPACK_SYEV_REAL_TYPE w[3] = {0};
        LAPACK_SYEV_REAL_TYPE work[8] = {0};
        int lwork = 8;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYEV_LABEL " minimal lwork info");
        syev_assert_real_array_close(w, expected_w, 3, LAPACK_SYEV_LABEL " minimal lwork eigenvalues");
    }

    TEST_CASE("n equals zero quick return");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        LAPACK_SYEV_REAL_TYPE a[1] = {LAPACK_SYEV_VALUE(123.0)};
        int lda = 1;
        LAPACK_SYEV_REAL_TYPE w[1] = {LAPACK_SYEV_VALUE(0.0)};
        LAPACK_SYEV_REAL_TYPE work[1] = {LAPACK_SYEV_VALUE(0.0)};
        int lwork = 1;
        int info = -1;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYEV_LABEL " n=0 info");
    }

    TEST_CASE("Jobz N returns sorted eigenvalues from upper triangle input");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        LAPACK_SYEV_REAL_TYPE a[9] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(99.0), LAPACK_SYEV_VALUE(-7.0),
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(13.0),
            LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(5.0),
        };
        LAPACK_SYEV_REAL_TYPE expected_w[3] = {
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(3.0), LAPACK_SYEV_VALUE(5.0),
        };
        int lda = 3;
        LAPACK_SYEV_REAL_TYPE w[3] = {0};
        LAPACK_SYEV_REAL_TYPE work[78] = {0};
        int lwork = 78;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYEV_LABEL " eigenvalues info");
        syev_assert_real_array_close(w, expected_w, 3, LAPACK_SYEV_LABEL " eigenvalues");
    }

    TEST_CASE("Jobz V returns orthonormal eigenvectors from lower triangle input");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        const LAPACK_SYEV_REAL_TYPE original_a[9] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(0.0),
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(0.0),
            LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(0.0), LAPACK_SYEV_VALUE(5.0),
        };
        LAPACK_SYEV_REAL_TYPE a[9] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(0.0),
            LAPACK_SYEV_VALUE(99.0), LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(0.0),
            LAPACK_SYEV_VALUE(-7.0), LAPACK_SYEV_VALUE(13.0), LAPACK_SYEV_VALUE(5.0),
        };
        LAPACK_SYEV_REAL_TYPE expected_w[3] = {
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(3.0), LAPACK_SYEV_VALUE(5.0),
        };
        int lda = 3;
        LAPACK_SYEV_REAL_TYPE w[3] = {0};
        LAPACK_SYEV_REAL_TYPE work[78] = {0};
        int lwork = 78;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYEV_LABEL " vectors info");
        syev_assert_real_array_close(w, expected_w, 3, LAPACK_SYEV_LABEL " vectors eigenvalues");
        syev_assert_column_normalized(a, n, lda, 0, LAPACK_SYEV_LABEL " vectors");
        syev_assert_column_normalized(a, n, lda, 1, LAPACK_SYEV_LABEL " vectors");
        syev_assert_column_normalized(a, n, lda, 2, LAPACK_SYEV_LABEL " vectors");
        syev_assert_columns_orthogonal(a, n, lda, 0, 1, LAPACK_SYEV_LABEL " vectors");
        syev_assert_columns_orthogonal(a, n, lda, 0, 2, LAPACK_SYEV_LABEL " vectors");
        syev_assert_columns_orthogonal(a, n, lda, 1, 2, LAPACK_SYEV_LABEL " vectors");
        syev_assert_symmetric_residual(original_a, n, lda, a, 0, w[0], LAPACK_SYEV_LABEL " vectors");
        syev_assert_symmetric_residual(original_a, n, lda, a, 1, w[1], LAPACK_SYEV_LABEL " vectors");
        syev_assert_symmetric_residual(original_a, n, lda, a, 2, w[2], LAPACK_SYEV_LABEL " vectors");
    }

    TEST_CASE("Two by two coupled matrix returns nontrivial eigenvectors");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 2;
        const LAPACK_SYEV_REAL_TYPE original_a[4] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0),
        };
        LAPACK_SYEV_REAL_TYPE a[4] = {
            LAPACK_SYEV_VALUE(2.0), LAPACK_SYEV_VALUE(99.0), LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(2.0),
        };
        LAPACK_SYEV_REAL_TYPE expected_w[2] = {
            LAPACK_SYEV_VALUE(1.0), LAPACK_SYEV_VALUE(3.0),
        };
        int lda = 2;
        LAPACK_SYEV_REAL_TYPE w[2] = {0};
        LAPACK_SYEV_REAL_TYPE work[52] = {0};
        int lwork = 52;
        int info = 0;

        LAPACK_SYEV_REAL_FN(&jobz, &uplo, &n, a, &lda, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYEV_LABEL " 2x2 vectors info");
        syev_assert_real_array_close(w, expected_w, 2, LAPACK_SYEV_LABEL " 2x2 eigenvalues");
        syev_assert_column_normalized(a, n, lda, 0, LAPACK_SYEV_LABEL " 2x2 vectors");
        syev_assert_column_normalized(a, n, lda, 1, LAPACK_SYEV_LABEL " 2x2 vectors");
        syev_assert_columns_orthogonal(a, n, lda, 0, 1, LAPACK_SYEV_LABEL " 2x2 vectors");
        syev_assert_symmetric_residual(original_a, n, lda, a, 0, w[0], LAPACK_SYEV_LABEL " 2x2 vectors");
        syev_assert_symmetric_residual(original_a, n, lda, a, 1, w[1], LAPACK_SYEV_LABEL " 2x2 vectors");
    }
}
