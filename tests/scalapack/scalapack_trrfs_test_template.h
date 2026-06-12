#ifndef SCALAPACK_TRRFS_LABEL
#error SCALAPACK_TRRFS_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_TYPE
#error SCALAPACK_TRRFS_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_WORK_TYPE
#error SCALAPACK_TRRFS_WORK_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_AUX_TYPE
#error SCALAPACK_TRRFS_AUX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_ERR_TYPE
#error SCALAPACK_TRRFS_ERR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_VALUE
#error SCALAPACK_TRRFS_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_ASSERT_EQ
#error SCALAPACK_TRRFS_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_ASSERT_ERR
#error SCALAPACK_TRRFS_ASSERT_ERR must be defined before including this template.
#endif

#ifndef SCALAPACK_TRRFS_CALL
#error SCALAPACK_TRRFS_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void trrfs_assert_vector_eq(const SCALAPACK_TRRFS_TYPE *actual,
                                   const SCALAPACK_TRRFS_TYPE *expected,
                                   int length,
                                   const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_TRRFS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_trrfs_basic(void) {
    TEST_SUITE(SCALAPACK_TRRFS_LABEL " basic");

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": n=0 quick-return zeroes error bounds");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int nrhs = 1;
        int ia = 4;
        int ja = 7;
        int ib = 3;
        int jb = 9;
        int ix = 5;
        int jx = 6;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = -123;
        SCALAPACK_TRRFS_TYPE a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE b[1] = {SCALAPACK_TRRFS_VALUE(3.0, 0.0)};
        SCALAPACK_TRRFS_TYPE x[1] = {SCALAPACK_TRRFS_VALUE(4.0, 0.0)};
        SCALAPACK_TRRFS_TYPE expected_a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE expected_b[1] = {SCALAPACK_TRRFS_VALUE(3.0, 0.0)};
        SCALAPACK_TRRFS_TYPE expected_x[1] = {SCALAPACK_TRRFS_VALUE(4.0, 0.0)};
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[1] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRRFS_LABEL " n=0 info");
        SCALAPACK_TRRFS_ASSERT_ERR(ferr[0], 0.0, SCALAPACK_TRRFS_LABEL " n=0 ferr");
        SCALAPACK_TRRFS_ASSERT_ERR(berr[0], 0.0, SCALAPACK_TRRFS_LABEL " n=0 berr");
        trrfs_assert_vector_eq(a, expected_a, 1, SCALAPACK_TRRFS_LABEL " n=0 a");
        trrfs_assert_vector_eq(b, expected_b, 1, SCALAPACK_TRRFS_LABEL " n=0 b");
        trrfs_assert_vector_eq(x, expected_x, 1, SCALAPACK_TRRFS_LABEL " n=0 x");
    }

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": nrhs=0 quick-return preserves guards");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 0;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = -123;
        SCALAPACK_TRRFS_TYPE a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE b[1] = {SCALAPACK_TRRFS_VALUE(3.0, 0.0)};
        SCALAPACK_TRRFS_TYPE x[1] = {SCALAPACK_TRRFS_VALUE(4.0, 0.0)};
        SCALAPACK_TRRFS_TYPE expected_a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE expected_b[1] = {SCALAPACK_TRRFS_VALUE(3.0, 0.0)};
        SCALAPACK_TRRFS_TYPE expected_x[1] = {SCALAPACK_TRRFS_VALUE(4.0, 0.0)};
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[1] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRRFS_LABEL " nrhs=0 info");
        SCALAPACK_TRRFS_ASSERT_ERR(ferr[0], -1.0, SCALAPACK_TRRFS_LABEL " nrhs=0 ferr");
        SCALAPACK_TRRFS_ASSERT_ERR(berr[0], -1.0, SCALAPACK_TRRFS_LABEL " nrhs=0 berr");
        trrfs_assert_vector_eq(a, expected_a, 1, SCALAPACK_TRRFS_LABEL " nrhs=0 a");
        trrfs_assert_vector_eq(b, expected_b, 1, SCALAPACK_TRRFS_LABEL " nrhs=0 b");
        trrfs_assert_vector_eq(x, expected_x, 1, SCALAPACK_TRRFS_LABEL " nrhs=0 x");
    }

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": invalid uplo is rejected");
    {
        char uplo = 'X';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRRFS_TYPE a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE b[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE x[1] = {SCALAPACK_TRRFS_VALUE(1.0, 0.0)};
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[1] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_TRRFS_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": invalid trans is rejected");
    {
        char uplo = 'U';
        char trans = 'X';
        char diag = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRRFS_TYPE a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE b[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE x[1] = {SCALAPACK_TRRFS_VALUE(1.0, 0.0)};
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[1] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_TRRFS_LABEL " invalid trans info");
    }

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": invalid diag is rejected");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'X';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRRFS_TYPE a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE b[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE x[1] = {SCALAPACK_TRRFS_VALUE(1.0, 0.0)};
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[1] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_TRRFS_LABEL " invalid diag info");
    }

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": negative order is rejected");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = -1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRRFS_TYPE a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE b[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE x[1] = {SCALAPACK_TRRFS_VALUE(1.0, 0.0)};
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[1] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-4, info, SCALAPACK_TRRFS_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": negative rhs count is rejected");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 1;
        int nrhs = -1;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int lwork = 1;
        int laux = 1;
        int info = 0;
        SCALAPACK_TRRFS_TYPE a[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE b[1] = {SCALAPACK_TRRFS_VALUE(2.0, 0.0)};
        SCALAPACK_TRRFS_TYPE x[1] = {SCALAPACK_TRRFS_VALUE(1.0, 0.0)};
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[1] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[1] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-5, info, SCALAPACK_TRRFS_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_TRRFS_LABEL ": descriptor offsets do not affect exact zero error bounds");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int ia = 5;
        int ja = 8;
        int ib = 2;
        int jb = 4;
        int ix = 3;
        int jx = 6;
        int desca[9] = {9, 8, 7, 6, 5, 4, 3, 2, 1};
        int descb[9] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        int descx[9] = {3, 1, 4, 1, 5, 9, 2, 6, 5};
        int lwork = 2;
        int laux = 2;
        int info = -123;
        SCALAPACK_TRRFS_TYPE a[4] = {
            SCALAPACK_TRRFS_VALUE(2.0, 0.0),
            SCALAPACK_TRRFS_VALUE(0.0, 0.0),
            SCALAPACK_TRRFS_VALUE(1.0, 1.0),
            SCALAPACK_TRRFS_VALUE(4.0, 0.0)
        };
        SCALAPACK_TRRFS_TYPE b[2] = {
            SCALAPACK_TRRFS_VALUE(4.0, 0.0),
            SCALAPACK_TRRFS_VALUE(8.0, 0.0)
        };
        SCALAPACK_TRRFS_TYPE x[2] = {
            SCALAPACK_TRRFS_VALUE(1.0, -1.0),
            SCALAPACK_TRRFS_VALUE(2.0, 0.0)
        };
        SCALAPACK_TRRFS_TYPE expected_a[4] = {
            SCALAPACK_TRRFS_VALUE(2.0, 0.0),
            SCALAPACK_TRRFS_VALUE(0.0, 0.0),
            SCALAPACK_TRRFS_VALUE(1.0, 1.0),
            SCALAPACK_TRRFS_VALUE(4.0, 0.0)
        };
        SCALAPACK_TRRFS_TYPE expected_b[2] = {
            SCALAPACK_TRRFS_VALUE(4.0, 0.0),
            SCALAPACK_TRRFS_VALUE(8.0, 0.0)
        };
        SCALAPACK_TRRFS_TYPE expected_x[2] = {
            SCALAPACK_TRRFS_VALUE(1.0, -1.0),
            SCALAPACK_TRRFS_VALUE(2.0, 0.0)
        };
        SCALAPACK_TRRFS_ERR_TYPE ferr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_ERR_TYPE berr[1] = {(SCALAPACK_TRRFS_ERR_TYPE)-1.0};
        SCALAPACK_TRRFS_WORK_TYPE work[2] = {0};
        SCALAPACK_TRRFS_AUX_TYPE aux[2] = {0};

        SCALAPACK_TRRFS_CALL(&uplo, &trans, &diag, &n, &nrhs,
                             a, &ia, &ja, desca,
                             b, &ib, &jb, descb,
                             x, &ix, &jx, descx,
                             ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_TRRFS_LABEL " exact info");
        SCALAPACK_TRRFS_ASSERT_ERR(ferr[0], 0.0, SCALAPACK_TRRFS_LABEL " exact ferr");
        SCALAPACK_TRRFS_ASSERT_ERR(berr[0], 0.0, SCALAPACK_TRRFS_LABEL " exact berr");
        trrfs_assert_vector_eq(a, expected_a, 4, SCALAPACK_TRRFS_LABEL " exact a");
        trrfs_assert_vector_eq(b, expected_b, 2, SCALAPACK_TRRFS_LABEL " exact b");
        trrfs_assert_vector_eq(x, expected_x, 2, SCALAPACK_TRRFS_LABEL " exact x");
    }
}

int main(void) {
    srand(42);
    test_trrfs_basic();
    print_test_summary(SCALAPACK_TRRFS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef SCALAPACK_TRRFS_CALL
#undef SCALAPACK_TRRFS_ASSERT_ERR
#undef SCALAPACK_TRRFS_ASSERT_EQ
#undef SCALAPACK_TRRFS_VALUE
#undef SCALAPACK_TRRFS_ERR_TYPE
#undef SCALAPACK_TRRFS_AUX_TYPE
#undef SCALAPACK_TRRFS_WORK_TYPE
#undef SCALAPACK_TRRFS_TYPE
#undef SCALAPACK_TRRFS_LABEL

/* End of shared p?trrfs test template. */
