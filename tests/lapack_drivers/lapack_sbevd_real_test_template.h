#ifndef LAPACK_SBEVD_REAL_FN
#error LAPACK_SBEVD_REAL_FN must be defined before including this template.
#endif

#ifndef LAPACK_SBEVD_LABEL
#error LAPACK_SBEVD_LABEL must be defined before including this template.
#endif

#ifndef LAPACK_SBEVD_REAL_TYPE
#error LAPACK_SBEVD_REAL_TYPE must be defined before including this template.
#endif

#ifndef LAPACK_SBEVD_VALUE
#error LAPACK_SBEVD_VALUE must be defined before including this template.
#endif

#ifndef LAPACK_SBEVD_ASSERT_REAL_EQ
#error LAPACK_SBEVD_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void sbevd_assert_real_array_close(const LAPACK_SBEVD_REAL_TYPE *actual,
                                          const LAPACK_SBEVD_REAL_TYPE *expected,
                                          int length,
                                          const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        LAPACK_SBEVD_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void sbevd_assert_column_normalized(const LAPACK_SBEVD_REAL_TYPE *vectors,
                                           int n,
                                           int ldz,
                                           int column,
                                           const char *label) {
    LAPACK_SBEVD_REAL_TYPE norm_sq = LAPACK_SBEVD_VALUE(0.0);
    char message[128];

    for (int row = 0; row < n; ++row) {
        const LAPACK_SBEVD_REAL_TYPE value = vectors[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    LAPACK_SBEVD_ASSERT_REAL_EQ(norm_sq, LAPACK_SBEVD_VALUE(1.0), message);
}

static void sbevd_assert_columns_orthogonal(const LAPACK_SBEVD_REAL_TYPE *vectors,
                                            int n,
                                            int ldz,
                                            int left_col,
                                            int right_col,
                                            const char *label) {
    LAPACK_SBEVD_REAL_TYPE dot = LAPACK_SBEVD_VALUE(0.0);
    char message[128];

    for (int row = 0; row < n; ++row) {
        dot += vectors[row + (left_col * ldz)] * vectors[row + (right_col * ldz)];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d orthogonal", label, left_col, right_col);
    LAPACK_SBEVD_ASSERT_REAL_EQ(dot, LAPACK_SBEVD_VALUE(0.0), message);
}

static void sbevd_assert_symmetric_residual(const LAPACK_SBEVD_REAL_TYPE *matrix,
                                            int n,
                                            int lda,
                                            const LAPACK_SBEVD_REAL_TYPE *vectors,
                                            int ldz,
                                            int column,
                                            LAPACK_SBEVD_REAL_TYPE eigenvalue,
                                            const char *label) {
    for (int row = 0; row < n; ++row) {
        LAPACK_SBEVD_REAL_TYPE accum = LAPACK_SBEVD_VALUE(0.0);
        char message[128];

        for (int col = 0; col < n; ++col) {
            accum += matrix[row + (col * lda)] * vectors[col + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        LAPACK_SBEVD_ASSERT_REAL_EQ(accum, eigenvalue * vectors[row + (column * ldz)], message);
    }
}

static void test_sbevd_basic(void) {
    TEST_SUITE(LAPACK_SBEVD_LABEL " basic");

    TEST_CASE("Invalid jobz returns error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        LAPACK_SBEVD_REAL_TYPE ab[4] = {0};
        int ldab = 2;
        LAPACK_SBEVD_REAL_TYPE w[2] = {LAPACK_SBEVD_VALUE(0.0), LAPACK_SBEVD_VALUE(0.0)};
        LAPACK_SBEVD_REAL_TYPE z[4] = {0};
        int ldz = 2;
        LAPACK_SBEVD_REAL_TYPE work[16] = {0};
        int lwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, LAPACK_SBEVD_LABEL " rejects invalid jobz");
    }

    TEST_CASE("Invalid ldab returns error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVD_REAL_TYPE ab[3] = {0};
        int ldab = 1;
        LAPACK_SBEVD_REAL_TYPE w[3] = {0};
        LAPACK_SBEVD_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVD_REAL_TYPE work[16] = {0};
        int lwork = 16;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -6, LAPACK_SBEVD_LABEL " validates ldab");
    }

    TEST_CASE("Insufficient lwork returns error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVD_REAL_TYPE ab[6] = {0};
        int ldab = 2;
        LAPACK_SBEVD_REAL_TYPE w[3] = {0};
        LAPACK_SBEVD_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVD_REAL_TYPE work[3] = {0};
        int lwork = 3;
        int iwork[16] = {0};
        int liwork = 16;
        int info = 0;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -11, LAPACK_SBEVD_LABEL " validates lwork");
    }

    TEST_CASE("Insufficient liwork returns error");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVD_REAL_TYPE ab[6] = {0};
        int ldab = 2;
        LAPACK_SBEVD_REAL_TYPE w[3] = {0};
        LAPACK_SBEVD_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVD_REAL_TYPE work[64] = {0};
        int lwork = 64;
        int iwork[4] = {0};
        int liwork = 4;
        int info = 0;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -13, LAPACK_SBEVD_LABEL " validates liwork");
    }

    TEST_CASE("Workspace query returns recommended sizes");
    {
        char jobz = 'V';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVD_REAL_TYPE ab[6] = {0};
        int ldab = 2;
        LAPACK_SBEVD_REAL_TYPE w[3] = {0};
        LAPACK_SBEVD_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVD_REAL_TYPE work[1] = {0};
        int lwork = -1;
        int iwork[1] = {0};
        int liwork = -1;
        int info = 0;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEVD_LABEL " workspace query info");
        LAPACK_SBEVD_ASSERT_REAL_EQ(work[0], LAPACK_SBEVD_VALUE(34.0), LAPACK_SBEVD_LABEL " workspace query lwork");
        ASSERT_EQ_INT(iwork[0], 18, LAPACK_SBEVD_LABEL " workspace query liwork");
    }

    TEST_CASE("N equals zero quick return");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int kd = 1;
        LAPACK_SBEVD_REAL_TYPE ab[1] = {LAPACK_SBEVD_VALUE(123.0)};
        int ldab = 2;
        LAPACK_SBEVD_REAL_TYPE w[1] = {LAPACK_SBEVD_VALUE(0.0)};
        LAPACK_SBEVD_REAL_TYPE z[1] = {LAPACK_SBEVD_VALUE(0.0)};
        int ldz = 1;
        LAPACK_SBEVD_REAL_TYPE work[1] = {LAPACK_SBEVD_VALUE(0.0)};
        int lwork = 1;
        int iwork[1] = {0};
        int liwork = 1;
        int info = -1;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEVD_LABEL " n=0 info");
    }

    TEST_CASE("Jobz N returns sorted eigenvalues from upper band input");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVD_REAL_TYPE ab[6] = {
            LAPACK_SBEVD_VALUE(0.0), LAPACK_SBEVD_VALUE(2.0), LAPACK_SBEVD_VALUE(1.0),
            LAPACK_SBEVD_VALUE(2.0), LAPACK_SBEVD_VALUE(0.0), LAPACK_SBEVD_VALUE(5.0),
        };
        LAPACK_SBEVD_REAL_TYPE expected_w[3] = {
            LAPACK_SBEVD_VALUE(1.0), LAPACK_SBEVD_VALUE(3.0), LAPACK_SBEVD_VALUE(5.0),
        };
        int ldab = 2;
        LAPACK_SBEVD_REAL_TYPE w[3] = {0};
        LAPACK_SBEVD_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVD_REAL_TYPE work[64] = {0};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEVD_LABEL " eigenvalues info");
        sbevd_assert_real_array_close(w, expected_w, 3, LAPACK_SBEVD_LABEL " eigenvalues");
    }

    TEST_CASE("Jobz V returns orthonormal eigenvectors from lower band input");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        const LAPACK_SBEVD_REAL_TYPE original_a[9] = {
            LAPACK_SBEVD_VALUE(2.0), LAPACK_SBEVD_VALUE(1.0), LAPACK_SBEVD_VALUE(0.0),
            LAPACK_SBEVD_VALUE(1.0), LAPACK_SBEVD_VALUE(2.0), LAPACK_SBEVD_VALUE(0.0),
            LAPACK_SBEVD_VALUE(0.0), LAPACK_SBEVD_VALUE(0.0), LAPACK_SBEVD_VALUE(5.0),
        };
        LAPACK_SBEVD_REAL_TYPE ab[6] = {
            LAPACK_SBEVD_VALUE(2.0), LAPACK_SBEVD_VALUE(1.0), LAPACK_SBEVD_VALUE(2.0),
            LAPACK_SBEVD_VALUE(0.0), LAPACK_SBEVD_VALUE(5.0), LAPACK_SBEVD_VALUE(0.0),
        };
        LAPACK_SBEVD_REAL_TYPE expected_w[3] = {
            LAPACK_SBEVD_VALUE(1.0), LAPACK_SBEVD_VALUE(3.0), LAPACK_SBEVD_VALUE(5.0),
        };
        int ldab = 2;
        LAPACK_SBEVD_REAL_TYPE w[3] = {0};
        LAPACK_SBEVD_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVD_REAL_TYPE work[64] = {0};
        int lwork = 64;
        int iwork[32] = {0};
        int liwork = 32;
        int info = 0;

        LAPACK_SBEVD_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &lwork, iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEVD_LABEL " vectors info");
        sbevd_assert_real_array_close(w, expected_w, 3, LAPACK_SBEVD_LABEL " vectors eigenvalues");
        sbevd_assert_column_normalized(z, n, ldz, 0, LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_column_normalized(z, n, ldz, 1, LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_column_normalized(z, n, ldz, 2, LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_columns_orthogonal(z, n, ldz, 0, 1, LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_columns_orthogonal(z, n, ldz, 0, 2, LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_columns_orthogonal(z, n, ldz, 1, 2, LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_symmetric_residual(original_a, n, ldz, z, ldz, 0, w[0], LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_symmetric_residual(original_a, n, ldz, z, ldz, 1, w[1], LAPACK_SBEVD_LABEL " vectors");
        sbevd_assert_symmetric_residual(original_a, n, ldz, z, ldz, 2, w[2], LAPACK_SBEVD_LABEL " vectors");
    }
}

int main(void) {
    srand(42);
    test_sbevd_basic();
    print_test_summary(LAPACK_SBEVD_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
