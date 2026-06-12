#ifndef LAPACK_SBEV_REAL_FN
#error LAPACK_SBEV_REAL_FN must be defined before including this template.
#endif

#ifndef LAPACK_SBEV_LABEL
#error LAPACK_SBEV_LABEL must be defined before including this template.
#endif

#ifndef LAPACK_SBEV_REAL_TYPE
#error LAPACK_SBEV_REAL_TYPE must be defined before including this template.
#endif

#ifndef LAPACK_SBEV_VALUE
#error LAPACK_SBEV_VALUE must be defined before including this template.
#endif

#ifndef LAPACK_SBEV_ASSERT_REAL_EQ
#error LAPACK_SBEV_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void sbev_assert_real_array_close(const LAPACK_SBEV_REAL_TYPE *actual,
                                         const LAPACK_SBEV_REAL_TYPE *expected,
                                         int length,
                                         const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        LAPACK_SBEV_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void sbev_assert_column_normalized(const LAPACK_SBEV_REAL_TYPE *vectors,
                                          int n,
                                          int ldz,
                                          int column,
                                          const char *label) {
    LAPACK_SBEV_REAL_TYPE norm_sq = LAPACK_SBEV_VALUE(0.0);
    char message[128];

    for (int row = 0; row < n; ++row) {
        const LAPACK_SBEV_REAL_TYPE value = vectors[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    LAPACK_SBEV_ASSERT_REAL_EQ(norm_sq, LAPACK_SBEV_VALUE(1.0), message);
}

static void sbev_assert_symmetric_residual(const LAPACK_SBEV_REAL_TYPE *matrix,
                                           int n,
                                           int lda,
                                           const LAPACK_SBEV_REAL_TYPE *vectors,
                                           int ldz,
                                           int column,
                                           LAPACK_SBEV_REAL_TYPE eigenvalue,
                                           const char *label) {
    for (int row = 0; row < n; ++row) {
        LAPACK_SBEV_REAL_TYPE accum = LAPACK_SBEV_VALUE(0.0);
        char message[128];

        for (int col = 0; col < n; ++col) {
            accum += matrix[row + (col * lda)] * vectors[col + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d", label, row);
        LAPACK_SBEV_ASSERT_REAL_EQ(accum, eigenvalue * vectors[row + (column * ldz)], message);
    }
}

static void test_sbev_basic(void) {
    TEST_SUITE(LAPACK_SBEV_LABEL " basic");

    TEST_CASE("Invalid jobz returns error");
    {
        char jobz = 'X';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEV_REAL_TYPE ab[6] = {0};
        int ldab = 2;
        LAPACK_SBEV_REAL_TYPE w[3] = {LAPACK_SBEV_VALUE(0.0)};
        LAPACK_SBEV_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEV_REAL_TYPE work[16] = {0};
        int info = 0;

        LAPACK_SBEV_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -1, LAPACK_SBEV_LABEL " rejects invalid jobz");
    }

    TEST_CASE("Invalid ldab returns error");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEV_REAL_TYPE ab[3] = {0};
        int ldab = 1;
        LAPACK_SBEV_REAL_TYPE w[3] = {LAPACK_SBEV_VALUE(0.0)};
        LAPACK_SBEV_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEV_REAL_TYPE work[16] = {0};
        int info = 0;

        LAPACK_SBEV_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -6, LAPACK_SBEV_LABEL " validates ldab");
    }

    TEST_CASE("N equals zero quick return");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        int kd = 1;
        LAPACK_SBEV_REAL_TYPE ab[1] = {LAPACK_SBEV_VALUE(0.0)};
        int ldab = 2;
        LAPACK_SBEV_REAL_TYPE w[1] = {LAPACK_SBEV_VALUE(7.0)};
        LAPACK_SBEV_REAL_TYPE z[1] = {LAPACK_SBEV_VALUE(0.0)};
        int ldz = 1;
        LAPACK_SBEV_REAL_TYPE work[1] = {LAPACK_SBEV_VALUE(0.0)};
        int info = -1;

        LAPACK_SBEV_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEV_LABEL " quick return info");
        LAPACK_SBEV_ASSERT_REAL_EQ(w[0], LAPACK_SBEV_VALUE(7.0), LAPACK_SBEV_LABEL " quick return leaves output");
    }

    TEST_CASE("Upper band input returns eigenvalues");
    {
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEV_REAL_TYPE ab[6] = {
            LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(2.0), LAPACK_SBEV_VALUE(1.0),
            LAPACK_SBEV_VALUE(2.0), LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(5.0),
        };
        LAPACK_SBEV_REAL_TYPE expected_w[3] = {
            LAPACK_SBEV_VALUE(1.0), LAPACK_SBEV_VALUE(3.0), LAPACK_SBEV_VALUE(5.0),
        };
        int ldab = 2;
        LAPACK_SBEV_REAL_TYPE w[3] = {LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(0.0)};
        LAPACK_SBEV_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEV_REAL_TYPE work[16] = {0};
        int info = 0;

        LAPACK_SBEV_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEV_LABEL " upper band info");
        sbev_assert_real_array_close(w, expected_w, 3, LAPACK_SBEV_LABEL " upper band eigenvalues");
    }

    TEST_CASE("Lower band input returns normalized eigenvectors");
    {
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        const LAPACK_SBEV_REAL_TYPE original_a[9] = {
            LAPACK_SBEV_VALUE(2.0), LAPACK_SBEV_VALUE(1.0), LAPACK_SBEV_VALUE(0.0),
            LAPACK_SBEV_VALUE(1.0), LAPACK_SBEV_VALUE(2.0), LAPACK_SBEV_VALUE(0.0),
            LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(5.0),
        };
        LAPACK_SBEV_REAL_TYPE ab[6] = {
            LAPACK_SBEV_VALUE(2.0), LAPACK_SBEV_VALUE(1.0), LAPACK_SBEV_VALUE(2.0),
            LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(5.0), LAPACK_SBEV_VALUE(0.0),
        };
        LAPACK_SBEV_REAL_TYPE expected_w[3] = {
            LAPACK_SBEV_VALUE(1.0), LAPACK_SBEV_VALUE(3.0), LAPACK_SBEV_VALUE(5.0),
        };
        int ldab = 2;
        LAPACK_SBEV_REAL_TYPE w[3] = {LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(0.0), LAPACK_SBEV_VALUE(0.0)};
        LAPACK_SBEV_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEV_REAL_TYPE work[16] = {0};
        int info = 0;

        LAPACK_SBEV_REAL_FN(&jobz, &uplo, &n, &kd, ab, &ldab, w, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEV_LABEL " lower band info");
        sbev_assert_real_array_close(w, expected_w, 3, LAPACK_SBEV_LABEL " lower band eigenvalues");
        sbev_assert_column_normalized(z, n, ldz, 0, LAPACK_SBEV_LABEL " lower band");
        sbev_assert_column_normalized(z, n, ldz, 1, LAPACK_SBEV_LABEL " lower band");
        sbev_assert_column_normalized(z, n, ldz, 2, LAPACK_SBEV_LABEL " lower band");
        sbev_assert_symmetric_residual(original_a, n, ldz, z, ldz, 0, w[0], LAPACK_SBEV_LABEL " lower band");
        sbev_assert_symmetric_residual(original_a, n, ldz, z, ldz, 1, w[1], LAPACK_SBEV_LABEL " lower band");
        sbev_assert_symmetric_residual(original_a, n, ldz, z, ldz, 2, w[2], LAPACK_SBEV_LABEL " lower band");
    }
}

int main(void) {
    srand(42);
    test_sbev_basic();
    print_test_summary(LAPACK_SBEV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
