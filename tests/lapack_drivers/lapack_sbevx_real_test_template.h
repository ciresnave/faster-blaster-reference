#ifndef LAPACK_SBEVX_REAL_FN
#error LAPACK_SBEVX_REAL_FN must be defined before including this template.
#endif

#ifndef LAPACK_SBEVX_LABEL
#error LAPACK_SBEVX_LABEL must be defined before including this template.
#endif

#ifndef LAPACK_SBEVX_REAL_TYPE
#error LAPACK_SBEVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef LAPACK_SBEVX_VALUE
#error LAPACK_SBEVX_VALUE must be defined before including this template.
#endif

#ifndef LAPACK_SBEVX_ASSERT_REAL_EQ
#error LAPACK_SBEVX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void sbevx_assert_column_normalized(const LAPACK_SBEVX_REAL_TYPE *vectors,
                                           int n,
                                           int ldz,
                                           int column,
                                           const char *label) {
    LAPACK_SBEVX_REAL_TYPE norm_sq = LAPACK_SBEVX_VALUE(0.0);
    char message[128];

    for (int row = 0; row < n; ++row) {
        const LAPACK_SBEVX_REAL_TYPE value = vectors[row + (column * ldz)];
        norm_sq += value * value;
    }

    snprintf(message, sizeof(message), "%s column %d normalized", label, column);
    LAPACK_SBEVX_ASSERT_REAL_EQ(norm_sq, LAPACK_SBEVX_VALUE(1.0), message);
}

static void sbevx_assert_symmetric_residual(const LAPACK_SBEVX_REAL_TYPE *matrix,
                                            int n,
                                            int lda,
                                            const LAPACK_SBEVX_REAL_TYPE *vectors,
                                            int ldz,
                                            int column,
                                            LAPACK_SBEVX_REAL_TYPE eigenvalue,
                                            const char *label) {
    for (int row = 0; row < n; ++row) {
        LAPACK_SBEVX_REAL_TYPE accum = LAPACK_SBEVX_VALUE(0.0);
        char message[128];

        for (int col = 0; col < n; ++col) {
            accum += matrix[row + (col * lda)] * vectors[col + (column * ldz)];
        }

        snprintf(message, sizeof(message), "%s residual row %d", label, row);
        LAPACK_SBEVX_ASSERT_REAL_EQ(accum, eigenvalue * vectors[row + (column * ldz)], message);
    }
}

static void test_sbevx_basic(void) {
    TEST_SUITE(LAPACK_SBEVX_LABEL " basic");

    TEST_CASE("Invalid range returns argument error");
    {
        char jobz = 'N';
        char range = 'X';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVX_REAL_TYPE ab[6] = {0};
        int ldab = 2;
        LAPACK_SBEVX_REAL_TYPE q[9] = {0};
        int ldq = 3;
        LAPACK_SBEVX_REAL_TYPE vl = LAPACK_SBEVX_VALUE(0.0);
        LAPACK_SBEVX_REAL_TYPE vu = LAPACK_SBEVX_VALUE(0.0);
        int il = 1;
        int iu = 1;
        LAPACK_SBEVX_REAL_TYPE abstol = LAPACK_SBEVX_VALUE(0.0);
        int m = 0;
        LAPACK_SBEVX_REAL_TYPE w[3] = {0};
        LAPACK_SBEVX_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVX_REAL_TYPE work[32] = {0};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        LAPACK_SBEVX_REAL_FN(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                             z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -2, LAPACK_SBEVX_LABEL " rejects invalid range");
    }

    TEST_CASE("Invalid ldq returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVX_REAL_TYPE ab[6] = {0};
        int ldab = 2;
        LAPACK_SBEVX_REAL_TYPE q[3] = {0};
        int ldq = 1;
        LAPACK_SBEVX_REAL_TYPE vl = LAPACK_SBEVX_VALUE(0.0);
        LAPACK_SBEVX_REAL_TYPE vu = LAPACK_SBEVX_VALUE(0.0);
        int il = 1;
        int iu = 3;
        LAPACK_SBEVX_REAL_TYPE abstol = LAPACK_SBEVX_VALUE(0.0);
        int m = 0;
        LAPACK_SBEVX_REAL_TYPE w[3] = {0};
        LAPACK_SBEVX_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVX_REAL_TYPE work[32] = {0};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        LAPACK_SBEVX_REAL_FN(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                             z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -9, LAPACK_SBEVX_LABEL " validates ldq");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char jobz = 'V';
        char range = 'A';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVX_REAL_TYPE ab[6] = {0};
        int ldab = 2;
        LAPACK_SBEVX_REAL_TYPE q[9] = {0};
        int ldq = 3;
        LAPACK_SBEVX_REAL_TYPE vl = LAPACK_SBEVX_VALUE(0.0);
        LAPACK_SBEVX_REAL_TYPE vu = LAPACK_SBEVX_VALUE(0.0);
        int il = 1;
        int iu = 3;
        LAPACK_SBEVX_REAL_TYPE abstol = LAPACK_SBEVX_VALUE(0.0);
        int m = 0;
        LAPACK_SBEVX_REAL_TYPE w[3] = {0};
        LAPACK_SBEVX_REAL_TYPE z[3] = {0};
        int ldz = 1;
        LAPACK_SBEVX_REAL_TYPE work[32] = {0};
        int iwork[16] = {0};
        int ifail[3] = {0};
        int info = 0;

        LAPACK_SBEVX_REAL_FN(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                             z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, -18, LAPACK_SBEVX_LABEL " validates ldz");
    }

    TEST_CASE("Range I selects requested eigenvalues");
    {
        char jobz = 'N';
        char range = 'I';
        char uplo = 'U';
        int n = 3;
        int kd = 1;
        LAPACK_SBEVX_REAL_TYPE ab[6] = {
            LAPACK_SBEVX_VALUE(0.0), LAPACK_SBEVX_VALUE(2.0), LAPACK_SBEVX_VALUE(1.0),
            LAPACK_SBEVX_VALUE(2.0), LAPACK_SBEVX_VALUE(0.0), LAPACK_SBEVX_VALUE(5.0),
        };
        int ldab = 2;
        LAPACK_SBEVX_REAL_TYPE q[9] = {0};
        int ldq = 3;
        LAPACK_SBEVX_REAL_TYPE vl = LAPACK_SBEVX_VALUE(0.0);
        LAPACK_SBEVX_REAL_TYPE vu = LAPACK_SBEVX_VALUE(0.0);
        int il = 2;
        int iu = 3;
        LAPACK_SBEVX_REAL_TYPE abstol = LAPACK_SBEVX_VALUE(0.0);
        int m = 0;
        LAPACK_SBEVX_REAL_TYPE w[3] = {0};
        LAPACK_SBEVX_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVX_REAL_TYPE work[32] = {0};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        LAPACK_SBEVX_REAL_FN(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                             z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEVX_LABEL " range I info");
        ASSERT_EQ_INT(m, 2, LAPACK_SBEVX_LABEL " range I count");
        LAPACK_SBEVX_ASSERT_REAL_EQ(w[0], LAPACK_SBEVX_VALUE(3.0), LAPACK_SBEVX_LABEL " range I eigenvalue 0");
        LAPACK_SBEVX_ASSERT_REAL_EQ(w[1], LAPACK_SBEVX_VALUE(5.0), LAPACK_SBEVX_LABEL " range I eigenvalue 1");
    }

    TEST_CASE("Range V with vectors returns selected normalized eigenvector");
    {
        char jobz = 'V';
        char range = 'V';
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        const LAPACK_SBEVX_REAL_TYPE original_a[9] = {
            LAPACK_SBEVX_VALUE(2.0), LAPACK_SBEVX_VALUE(1.0), LAPACK_SBEVX_VALUE(0.0),
            LAPACK_SBEVX_VALUE(1.0), LAPACK_SBEVX_VALUE(2.0), LAPACK_SBEVX_VALUE(0.0),
            LAPACK_SBEVX_VALUE(0.0), LAPACK_SBEVX_VALUE(0.0), LAPACK_SBEVX_VALUE(5.0),
        };
        LAPACK_SBEVX_REAL_TYPE ab[6] = {
            LAPACK_SBEVX_VALUE(2.0), LAPACK_SBEVX_VALUE(1.0), LAPACK_SBEVX_VALUE(2.0),
            LAPACK_SBEVX_VALUE(0.0), LAPACK_SBEVX_VALUE(5.0), LAPACK_SBEVX_VALUE(0.0),
        };
        int ldab = 2;
        LAPACK_SBEVX_REAL_TYPE q[9] = {0};
        int ldq = 3;
        LAPACK_SBEVX_REAL_TYPE vl = LAPACK_SBEVX_VALUE(2.5);
        LAPACK_SBEVX_REAL_TYPE vu = LAPACK_SBEVX_VALUE(3.5);
        int il = 1;
        int iu = 3;
        LAPACK_SBEVX_REAL_TYPE abstol = LAPACK_SBEVX_VALUE(0.0);
        int m = 0;
        LAPACK_SBEVX_REAL_TYPE w[3] = {0};
        LAPACK_SBEVX_REAL_TYPE z[9] = {0};
        int ldz = 3;
        LAPACK_SBEVX_REAL_TYPE work[32] = {0};
        int iwork[16] = {0};
        int ifail[3] = {-1, -1, -1};
        int info = 0;

        LAPACK_SBEVX_REAL_FN(&jobz, &range, &uplo, &n, &kd, ab, &ldab, q, &ldq, &vl, &vu, &il, &iu, &abstol, &m, w,
                             z, &ldz, work, iwork, ifail, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SBEVX_LABEL " range V info");
        ASSERT_EQ_INT(m, 1, LAPACK_SBEVX_LABEL " range V count");
        LAPACK_SBEVX_ASSERT_REAL_EQ(w[0], LAPACK_SBEVX_VALUE(3.0), LAPACK_SBEVX_LABEL " range V eigenvalue");
        sbevx_assert_column_normalized(z, n, ldz, 0, LAPACK_SBEVX_LABEL " range V");
        sbevx_assert_symmetric_residual(original_a, n, ldz, z, ldz, 0, w[0], LAPACK_SBEVX_LABEL " range V");
    }
}

int main(void) {
    srand(42);
    test_sbevx_basic();
    print_test_summary(LAPACK_SBEVX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
