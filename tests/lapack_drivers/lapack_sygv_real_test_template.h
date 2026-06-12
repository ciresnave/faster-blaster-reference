#ifndef LAPACK_SYGV_REAL_FN
#error LAPACK_SYGV_REAL_FN must be defined before including this template.
#endif

#ifndef LAPACK_SYGV_LABEL
#error LAPACK_SYGV_LABEL must be defined before including this template.
#endif

#ifndef LAPACK_SYGV_REAL_TYPE
#error LAPACK_SYGV_REAL_TYPE must be defined before including this template.
#endif

#ifndef LAPACK_SYGV_VALUE
#error LAPACK_SYGV_VALUE must be defined before including this template.
#endif

#ifndef LAPACK_SYGV_ASSERT_REAL_EQ
#error LAPACK_SYGV_ASSERT_REAL_EQ must be defined before including this template.
#endif

#include "../test_common.h"

#include <stddef.h>
#include <stdio.h>

static void sygv_multiply_symmetric_vector(const LAPACK_SYGV_REAL_TYPE *a,
                                           int n,
                                           int lda,
                                           const LAPACK_SYGV_REAL_TYPE *vector,
                                           LAPACK_SYGV_REAL_TYPE *result) {
    for (int row = 0; row < n; ++row) {
        LAPACK_SYGV_REAL_TYPE accum = LAPACK_SYGV_VALUE(0.0);

        for (int col = 0; col < n; ++col) {
            accum += a[row + (col * lda)] * vector[col];
        }
        result[row] = accum;
    }
}

static void sygv_assert_real_array_close(const LAPACK_SYGV_REAL_TYPE *actual,
                                         const LAPACK_SYGV_REAL_TYPE *expected,
                                         int length,
                                         const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        LAPACK_SYGV_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void sygv_assert_b_column_normalized(const LAPACK_SYGV_REAL_TYPE *b,
                                            int n,
                                            int ldb,
                                            const LAPACK_SYGV_REAL_TYPE *vectors,
                                            int ldv,
                                            int column,
                                            const char *label) {
    LAPACK_SYGV_REAL_TYPE b_times_v[3] = {
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
    };
    LAPACK_SYGV_REAL_TYPE inner = LAPACK_SYGV_VALUE(0.0);
    char message[128];

    sygv_multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        inner += vectors[row + (column * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s column %d B-normalized", label, column);
    LAPACK_SYGV_ASSERT_REAL_EQ(inner, LAPACK_SYGV_VALUE(1.0), message);
}

static void sygv_assert_b_columns_orthogonal(const LAPACK_SYGV_REAL_TYPE *b,
                                             int n,
                                             int ldb,
                                             const LAPACK_SYGV_REAL_TYPE *vectors,
                                             int ldv,
                                             int left_col,
                                             int right_col,
                                             const char *label) {
    LAPACK_SYGV_REAL_TYPE b_times_v[3] = {
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
    };
    LAPACK_SYGV_REAL_TYPE inner = LAPACK_SYGV_VALUE(0.0);
    char message[128];

    sygv_multiply_symmetric_vector(b, n, ldb, vectors + ((ptrdiff_t)right_col * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        inner += vectors[row + (left_col * ldv)] * b_times_v[row];
    }

    snprintf(message, sizeof(message), "%s columns %d and %d B-orthogonal", label, left_col, right_col);
    LAPACK_SYGV_ASSERT_REAL_EQ(inner, LAPACK_SYGV_VALUE(0.0), message);
}

static void sygv_assert_generalized_residual(const LAPACK_SYGV_REAL_TYPE *a,
                                             const LAPACK_SYGV_REAL_TYPE *b,
                                             int n,
                                             int lda,
                                             const LAPACK_SYGV_REAL_TYPE *vectors,
                                             int ldv,
                                             int column,
                                             LAPACK_SYGV_REAL_TYPE eigenvalue,
                                             const char *label) {
    LAPACK_SYGV_REAL_TYPE a_times_v[3] = {
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
    };
    LAPACK_SYGV_REAL_TYPE b_times_v[3] = {
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
        LAPACK_SYGV_VALUE(0.0),
    };

    sygv_multiply_symmetric_vector(a, n, lda, vectors + ((ptrdiff_t)column * ldv), a_times_v);
    sygv_multiply_symmetric_vector(b, n, lda, vectors + ((ptrdiff_t)column * ldv), b_times_v);
    for (int row = 0; row < n; ++row) {
        char message[128];
        LAPACK_SYGV_REAL_TYPE residual = a_times_v[row] - (eigenvalue * b_times_v[row]);

        snprintf(message, sizeof(message), "%s residual row %d col %d", label, row, column);
        LAPACK_SYGV_ASSERT_REAL_EQ(residual, LAPACK_SYGV_VALUE(0.0), message);
    }
}

static void test_sygv_basic(void) {
    TEST_SUITE(LAPACK_SYGV_LABEL " basic");

    TEST_CASE("Invalid itype returns argument error");
    {
        int itype = 0;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        LAPACK_SYGV_REAL_TYPE a[1] = {LAPACK_SYGV_VALUE(6.0)};
        int lda = 1;
        LAPACK_SYGV_REAL_TYPE b[1] = {LAPACK_SYGV_VALUE(2.0)};
        int ldb = 1;
        LAPACK_SYGV_REAL_TYPE w[1] = {LAPACK_SYGV_VALUE(0.0)};
        LAPACK_SYGV_REAL_TYPE work[17] = {LAPACK_SYGV_VALUE(0.0)};
        int lwork = 17;
        int info = 0;

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, LAPACK_SYGV_LABEL " rejects invalid itype");
    }

    TEST_CASE("Invalid jobz returns argument error");
    {
        int itype = 1;
        char jobz = 'X';
        char uplo = 'U';
        int n = 1;
        LAPACK_SYGV_REAL_TYPE a[1] = {LAPACK_SYGV_VALUE(6.0)};
        int lda = 1;
        LAPACK_SYGV_REAL_TYPE b[1] = {LAPACK_SYGV_VALUE(2.0)};
        int ldb = 1;
        LAPACK_SYGV_REAL_TYPE w[1] = {LAPACK_SYGV_VALUE(0.0)};
        LAPACK_SYGV_REAL_TYPE work[17] = {LAPACK_SYGV_VALUE(0.0)};
        int lwork = 17;
        int info = 0;

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, LAPACK_SYGV_LABEL " rejects invalid jobz");
    }

    TEST_CASE("Invalid uplo returns argument error");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'X';
        int n = 1;
        LAPACK_SYGV_REAL_TYPE a[1] = {LAPACK_SYGV_VALUE(6.0)};
        int lda = 1;
        LAPACK_SYGV_REAL_TYPE b[1] = {LAPACK_SYGV_VALUE(2.0)};
        int ldb = 1;
        LAPACK_SYGV_REAL_TYPE w[1] = {LAPACK_SYGV_VALUE(0.0)};
        LAPACK_SYGV_REAL_TYPE work[17] = {LAPACK_SYGV_VALUE(0.0)};
        int lwork = 17;
        int info = 0;

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, -3, LAPACK_SYGV_LABEL " rejects invalid uplo");
    }

    TEST_CASE("Workspace query returns a usable size and exact-work execution succeeds");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 3;
        LAPACK_SYGV_REAL_TYPE a_query[9] = {
            LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(6.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(5.0),
        };
        int lda = 3;
        LAPACK_SYGV_REAL_TYPE b_query[9] = {
            LAPACK_SYGV_VALUE(1.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(1.0),
        };
        int ldb = 3;
        LAPACK_SYGV_REAL_TYPE w[3] = {0};
        LAPACK_SYGV_REAL_TYPE work_query[1] = {0};
        int lwork = -1;
        int info = -1;
        LAPACK_SYGV_REAL_TYPE a[9] = {
            LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(6.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(5.0),
        };
        LAPACK_SYGV_REAL_TYPE b[9] = {
            LAPACK_SYGV_VALUE(1.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(1.0),
        };
        LAPACK_SYGV_REAL_TYPE work[64] = {0};
        LAPACK_SYGV_REAL_TYPE expected_w[3] = {
            LAPACK_SYGV_VALUE(2.0),
            LAPACK_SYGV_VALUE(3.0),
            LAPACK_SYGV_VALUE(5.0),
        };

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a_query, &lda, b_query, &ldb, w, work_query, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYGV_LABEL " workspace query info");
        ASSERT_TRUE(work_query[0] >= LAPACK_SYGV_VALUE(9.0), LAPACK_SYGV_LABEL " workspace query returns usable lwork");

        lwork = (int)work_query[0];
        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYGV_LABEL " exact-work solve info");
        sygv_assert_real_array_close(w, expected_w, 3, LAPACK_SYGV_LABEL " exact-work eigenvalues");
    }

    TEST_CASE("n equals zero quick return succeeds");
    {
        int itype = 1;
        char jobz = 'N';
        char uplo = 'U';
        int n = 0;
        LAPACK_SYGV_REAL_TYPE a[1] = {LAPACK_SYGV_VALUE(123.0)};
        int lda = 1;
        LAPACK_SYGV_REAL_TYPE b[1] = {LAPACK_SYGV_VALUE(1.0)};
        int ldb = 1;
        LAPACK_SYGV_REAL_TYPE w[1] = {LAPACK_SYGV_VALUE(0.0)};
        LAPACK_SYGV_REAL_TYPE work[1] = {LAPACK_SYGV_VALUE(0.0)};
        int lwork = 1;
        int info = -1;

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYGV_LABEL " n=0 info");
    }

    TEST_CASE("Type 1 returns B-orthonormal eigenvectors and residuals");
    {
        int itype = 1;
        char jobz = 'V';
        char uplo = 'L';
        int n = 3;
        const LAPACK_SYGV_REAL_TYPE original_a[9] = {
            LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(6.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(5.0),
        };
        const LAPACK_SYGV_REAL_TYPE original_b[9] = {
            LAPACK_SYGV_VALUE(1.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(1.0),
        };
        LAPACK_SYGV_REAL_TYPE a[9] = {
            LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(6.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(5.0),
        };
        int lda = 3;
        LAPACK_SYGV_REAL_TYPE b[9] = {
            LAPACK_SYGV_VALUE(1.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(2.0), LAPACK_SYGV_VALUE(0.0),
            LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(0.0), LAPACK_SYGV_VALUE(1.0),
        };
        int ldb = 3;
        LAPACK_SYGV_REAL_TYPE w[3] = {0};
        LAPACK_SYGV_REAL_TYPE work[64] = {0};
        int lwork = 64;
        int info = 0;
        LAPACK_SYGV_REAL_TYPE expected_w[3] = {
            LAPACK_SYGV_VALUE(2.0),
            LAPACK_SYGV_VALUE(3.0),
            LAPACK_SYGV_VALUE(5.0),
        };

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYGV_LABEL " type1 info");
        sygv_assert_real_array_close(w, expected_w, 3, LAPACK_SYGV_LABEL " type1 eigenvalues");
        sygv_assert_b_column_normalized(original_b, n, ldb, a, lda, 0, LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_b_column_normalized(original_b, n, ldb, a, lda, 1, LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_b_column_normalized(original_b, n, ldb, a, lda, 2, LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 1, LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 0, 2, LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_b_columns_orthogonal(original_b, n, ldb, a, lda, 1, 2, LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_generalized_residual(original_a, original_b, n, lda, a, lda, 0, w[0], LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_generalized_residual(original_a, original_b, n, lda, a, lda, 1, w[1], LAPACK_SYGV_LABEL " type1 vectors");
        sygv_assert_generalized_residual(original_a, original_b, n, lda, a, lda, 2, w[2], LAPACK_SYGV_LABEL " type1 vectors");
    }

    TEST_CASE("Type 2 applies the definite transform instead of a solve");
    {
        int itype = 2;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        LAPACK_SYGV_REAL_TYPE a[1] = {LAPACK_SYGV_VALUE(6.0)};
        int lda = 1;
        LAPACK_SYGV_REAL_TYPE b[1] = {LAPACK_SYGV_VALUE(2.0)};
        int ldb = 1;
        LAPACK_SYGV_REAL_TYPE w[1] = {LAPACK_SYGV_VALUE(0.0)};
        LAPACK_SYGV_REAL_TYPE work[17] = {LAPACK_SYGV_VALUE(0.0)};
        int lwork = 17;
        int info = 0;

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYGV_LABEL " type2 info");
        LAPACK_SYGV_ASSERT_REAL_EQ(w[0], LAPACK_SYGV_VALUE(12.0), LAPACK_SYGV_LABEL " type2 eigenvalue");
    }

    TEST_CASE("Type 3 applies the definite transform instead of a solve");
    {
        int itype = 3;
        char jobz = 'N';
        char uplo = 'U';
        int n = 1;
        LAPACK_SYGV_REAL_TYPE a[1] = {LAPACK_SYGV_VALUE(6.0)};
        int lda = 1;
        LAPACK_SYGV_REAL_TYPE b[1] = {LAPACK_SYGV_VALUE(2.0)};
        int ldb = 1;
        LAPACK_SYGV_REAL_TYPE w[1] = {LAPACK_SYGV_VALUE(0.0)};
        LAPACK_SYGV_REAL_TYPE work[17] = {LAPACK_SYGV_VALUE(0.0)};
        int lwork = 17;
        int info = 0;

        LAPACK_SYGV_REAL_FN(&itype, &jobz, &uplo, &n, a, &lda, b, &ldb, w, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, LAPACK_SYGV_LABEL " type3 info");
        LAPACK_SYGV_ASSERT_REAL_EQ(w[0], LAPACK_SYGV_VALUE(12.0), LAPACK_SYGV_LABEL " type3 eigenvalue");
    }
}

int main(void) {
    srand(42);
    test_sygv_basic();
    print_test_summary(LAPACK_SYGV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
