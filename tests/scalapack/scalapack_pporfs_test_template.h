#ifndef SCALAPACK_PPORFS_LABEL
#error SCALAPACK_PPORFS_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_TYPE
#error SCALAPACK_PPORFS_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_REAL_TYPE
#error SCALAPACK_PPORFS_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_WORK_TYPE
#error SCALAPACK_PPORFS_WORK_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_AUX_TYPE
#error SCALAPACK_PPORFS_AUX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_VALUE
#error SCALAPACK_PPORFS_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_REAL_VALUE
#error SCALAPACK_PPORFS_REAL_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_ASSERT_EQ
#error SCALAPACK_PPORFS_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_ASSERT_REAL_EQ
#error SCALAPACK_PPORFS_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPORFS_CALL
#error SCALAPACK_PPORFS_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pporfs_assert_array_close(const SCALAPACK_PPORFS_TYPE *actual, const SCALAPACK_PPORFS_TYPE *expected,
                                      int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPORFS_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void pporfs_assert_real_array_close(const SCALAPACK_PPORFS_REAL_TYPE *actual,
                                           const SCALAPACK_PPORFS_REAL_TYPE *expected,
                                           int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPORFS_ASSERT_REAL_EQ(actual[index], expected[index], label);
    }
}

static void test_pporfs_basic(void) {
    TEST_SUITE(SCALAPACK_PPORFS_LABEL " basic");

    TEST_CASE(SCALAPACK_PPORFS_LABEL ": n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        int ia = 7;
        int ja = 9;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int iaf = 17;
        int jaf = 19;
        int descaf[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        int ib = 11;
        int jb = 13;
        int descb[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int ix = 5;
        int jx = 6;
        int descx[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int lwork = 4;
        int laux = 4;
        int info = -123;
        SCALAPACK_PPORFS_TYPE a[1] = {SCALAPACK_PPORFS_VALUE(4.0, -2.0)};
        SCALAPACK_PPORFS_TYPE af[1] = {SCALAPACK_PPORFS_VALUE(5.0, -3.0)};
        SCALAPACK_PPORFS_TYPE b[1] = {SCALAPACK_PPORFS_VALUE(3.0, 4.0)};
        SCALAPACK_PPORFS_TYPE x[1] = {SCALAPACK_PPORFS_VALUE(-7.0, 9.0)};
        SCALAPACK_PPORFS_TYPE expected_a[1] = {SCALAPACK_PPORFS_VALUE(4.0, -2.0)};
        SCALAPACK_PPORFS_TYPE expected_af[1] = {SCALAPACK_PPORFS_VALUE(5.0, -3.0)};
        SCALAPACK_PPORFS_TYPE expected_b[1] = {SCALAPACK_PPORFS_VALUE(3.0, 4.0)};
        SCALAPACK_PPORFS_TYPE expected_x[1] = {SCALAPACK_PPORFS_VALUE(-7.0, 9.0)};
        SCALAPACK_PPORFS_REAL_TYPE ferr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_REAL_TYPE berr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_REAL_TYPE expected_error[1] = {SCALAPACK_PPORFS_REAL_VALUE(0.0)};
        SCALAPACK_PPORFS_WORK_TYPE work[4] = {
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPORFS_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPORFS_CALL(&uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPORFS_LABEL " n=0 info");
        pporfs_assert_array_close(a, expected_a, 1, SCALAPACK_PPORFS_LABEL " n=0 a");
        pporfs_assert_array_close(af, expected_af, 1, SCALAPACK_PPORFS_LABEL " n=0 af");
        pporfs_assert_array_close(b, expected_b, 1, SCALAPACK_PPORFS_LABEL " n=0 b");
        pporfs_assert_array_close(x, expected_x, 1, SCALAPACK_PPORFS_LABEL " n=0 x");
        pporfs_assert_real_array_close(ferr, expected_error, 1, SCALAPACK_PPORFS_LABEL " n=0 ferr");
        pporfs_assert_real_array_close(berr, expected_error, 1, SCALAPACK_PPORFS_LABEL " n=0 berr");
    }

    TEST_CASE(SCALAPACK_PPORFS_LABEL ": invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int iaf = 1;
        int jaf = 1;
        int descaf[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PPORFS_TYPE a[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE af[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE b[1] = {SCALAPACK_PPORFS_VALUE(8.0, 4.0)};
        SCALAPACK_PPORFS_TYPE x[1] = {SCALAPACK_PPORFS_VALUE(2.0, 1.0)};
        SCALAPACK_PPORFS_REAL_TYPE ferr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_REAL_TYPE berr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_WORK_TYPE work[4] = {
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPORFS_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPORFS_CALL(&uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPORFS_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PPORFS_LABEL ": negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int iaf = 1;
        int jaf = 1;
        int descaf[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PPORFS_TYPE a[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE af[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE b[1] = {SCALAPACK_PPORFS_VALUE(8.0, 0.0)};
        SCALAPACK_PPORFS_TYPE x[1] = {SCALAPACK_PPORFS_VALUE(2.0, 0.0)};
        SCALAPACK_PPORFS_REAL_TYPE ferr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_REAL_TYPE berr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_WORK_TYPE work[4] = {
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPORFS_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPORFS_CALL(&uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPORFS_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPORFS_LABEL ": negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int iaf = 1;
        int jaf = 1;
        int descaf[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = 0;
        SCALAPACK_PPORFS_TYPE a[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE af[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE b[1] = {SCALAPACK_PPORFS_VALUE(8.0, 0.0)};
        SCALAPACK_PPORFS_TYPE x[1] = {SCALAPACK_PPORFS_VALUE(2.0, 0.0)};
        SCALAPACK_PPORFS_REAL_TYPE ferr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_REAL_TYPE berr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_WORK_TYPE work[4] = {
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPORFS_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPORFS_CALL(&uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_PPORFS_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_PPORFS_LABEL ": descriptor offsets are ignored for 1x1 refinement");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int iaf = 19;
        int jaf = 17;
        int descaf[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int ib = 13;
        int jb = 11;
        int descb[9] = {51, 52, 53, 54, 55, 56, 57, 58, 59};
        int ix = 9;
        int jx = 7;
        int descx[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PPORFS_TYPE a[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE af[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE b[1] = {SCALAPACK_PPORFS_VALUE(8.0, 0.0)};
        SCALAPACK_PPORFS_TYPE x[1] = {SCALAPACK_PPORFS_VALUE(2.0, 0.0)};
        SCALAPACK_PPORFS_TYPE expected_x[1] = {SCALAPACK_PPORFS_VALUE(2.0, 0.0)};
        SCALAPACK_PPORFS_REAL_TYPE ferr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_REAL_TYPE berr[1] = {SCALAPACK_PPORFS_REAL_VALUE(-1.0)};
        SCALAPACK_PPORFS_REAL_TYPE expected_error[1] = {SCALAPACK_PPORFS_REAL_VALUE(0.0)};
        SCALAPACK_PPORFS_WORK_TYPE work[4] = {
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPORFS_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPORFS_CALL(&uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPORFS_LABEL " descriptor-offset info");
        pporfs_assert_array_close(x, expected_x, 1, SCALAPACK_PPORFS_LABEL " descriptor-offset x");
        pporfs_assert_real_array_close(ferr, expected_error, 1, SCALAPACK_PPORFS_LABEL " descriptor-offset ferr");
        pporfs_assert_real_array_close(berr, expected_error, 1, SCALAPACK_PPORFS_LABEL " descriptor-offset berr");
    }

    TEST_CASE(SCALAPACK_PPORFS_LABEL ": multiple right-hand sides retain exact solutions");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 2;
        int ia = 1;
        int ja = 1;
        int desca[9] = {0};
        int iaf = 1;
        int jaf = 1;
        int descaf[9] = {0};
        int ib = 1;
        int jb = 1;
        int descb[9] = {0};
        int ix = 1;
        int jx = 1;
        int descx[9] = {0};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PPORFS_TYPE a[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE af[1] = {SCALAPACK_PPORFS_VALUE(4.0, 0.0)};
        SCALAPACK_PPORFS_TYPE b[2] = {
            SCALAPACK_PPORFS_VALUE(8.0, 0.0),
            SCALAPACK_PPORFS_VALUE(12.0, 0.0),
        };
        SCALAPACK_PPORFS_TYPE x[2] = {
            SCALAPACK_PPORFS_VALUE(2.0, 0.0),
            SCALAPACK_PPORFS_VALUE(3.0, 0.0),
        };
        SCALAPACK_PPORFS_TYPE expected_x[2] = {
            SCALAPACK_PPORFS_VALUE(2.0, 0.0),
            SCALAPACK_PPORFS_VALUE(3.0, 0.0),
        };
        SCALAPACK_PPORFS_REAL_TYPE ferr[2] = {
            SCALAPACK_PPORFS_REAL_VALUE(-1.0),
            SCALAPACK_PPORFS_REAL_VALUE(-1.0),
        };
        SCALAPACK_PPORFS_REAL_TYPE berr[2] = {
            SCALAPACK_PPORFS_REAL_VALUE(-1.0),
            SCALAPACK_PPORFS_REAL_VALUE(-1.0),
        };
        SCALAPACK_PPORFS_REAL_TYPE expected_error[2] = {
            SCALAPACK_PPORFS_REAL_VALUE(0.0),
            SCALAPACK_PPORFS_REAL_VALUE(0.0),
        };
        SCALAPACK_PPORFS_WORK_TYPE work[4] = {
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
            SCALAPACK_PPORFS_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPORFS_AUX_TYPE aux[4] = {0, 0, 0, 0};

        SCALAPACK_PPORFS_CALL(&uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              ferr, berr, work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPORFS_LABEL " multi-rhs info");
        pporfs_assert_array_close(x, expected_x, 2, SCALAPACK_PPORFS_LABEL " multi-rhs x");
        pporfs_assert_real_array_close(ferr, expected_error, 2, SCALAPACK_PPORFS_LABEL " multi-rhs ferr");
        pporfs_assert_real_array_close(berr, expected_error, 2, SCALAPACK_PPORFS_LABEL " multi-rhs berr");
    }
}

int main(void) {
    srand(42);
    test_pporfs_basic();
    print_test_summary(SCALAPACK_PPORFS_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
