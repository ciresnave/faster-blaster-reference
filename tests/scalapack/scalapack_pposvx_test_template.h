#ifndef SCALAPACK_PPOSVX_FN
#error SCALAPACK_PPOSVX_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_LABEL
#error SCALAPACK_PPOSVX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_TYPE
#error SCALAPACK_PPOSVX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_REAL_TYPE
#error SCALAPACK_PPOSVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_WORK_TYPE
#error SCALAPACK_PPOSVX_WORK_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_AUX_TYPE
#error SCALAPACK_PPOSVX_AUX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_VALUE
#error SCALAPACK_PPOSVX_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_ASSERT_EQ
#error SCALAPACK_PPOSVX_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_ASSERT_REAL_EQ
#error SCALAPACK_PPOSVX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PPOSVX_CALL
#error SCALAPACK_PPOSVX_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pposvx_assert_array_close(const SCALAPACK_PPOSVX_TYPE *actual, const SCALAPACK_PPOSVX_TYPE *expected,
                                      int length, const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PPOSVX_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pposvx_basic(void) {
    TEST_SUITE(SCALAPACK_PPOSVX_LABEL " basic");

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": n=0 quick-return preserves guards");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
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
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, -2.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(5.0, -3.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(3.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(-7.0, 9.0)};
        SCALAPACK_PPOSVX_TYPE expected_a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, -2.0)};
        SCALAPACK_PPOSVX_TYPE expected_af[1] = {SCALAPACK_PPOSVX_VALUE(5.0, -3.0)};
        SCALAPACK_PPOSVX_TYPE expected_b[1] = {SCALAPACK_PPOSVX_VALUE(3.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE expected_x[1] = {SCALAPACK_PPOSVX_VALUE(-7.0, 9.0)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = -1.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {-1.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {-1.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {-1.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOSVX_LABEL " n=0 info");
        pposvx_assert_array_close(a, expected_a, 1, SCALAPACK_PPOSVX_LABEL " n=0 a");
        pposvx_assert_array_close(af, expected_af, 1, SCALAPACK_PPOSVX_LABEL " n=0 af");
        pposvx_assert_array_close(b, expected_b, 1, SCALAPACK_PPOSVX_LABEL " n=0 b");
        pposvx_assert_array_close(x, expected_x, 1, SCALAPACK_PPOSVX_LABEL " n=0 x");
    }

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": invalid fact reports argument error");
    {
        char fact = 'X';
        char uplo = 'L';
        char equed = 'N';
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
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(8.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = 0.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {1.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PPOSVX_LABEL " invalid fact info");
    }

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": invalid uplo reports argument error");
    {
        char fact = 'N';
        char uplo = 'X';
        char equed = '?';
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
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(8.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = 0.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {0.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PPOSVX_LABEL " invalid uplo info");
    }

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": negative order reports argument error");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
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
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(8.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = 0.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {0.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_PPOSVX_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": negative nrhs reports argument error");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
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
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(8.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = 0.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {0.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(-4, info, SCALAPACK_PPOSVX_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": descriptor offsets are ignored for 1x1 solve");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
        int n = 1;
        int nrhs = 1;
        int ia = 42;
        int ja = 24;
        int desca[9] = {71, 72, 73, 74, 75, 76, 77, 78, 79};
        int iaf = 31;
        int jaf = 33;
        int descaf[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        int ib = 17;
        int jb = 19;
        int descb[9] = {51, 52, 53, 54, 55, 56, 57, 58, 59};
        int ix = 27;
        int jx = 29;
        int descx[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(-9.0, 1.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(8.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE expected_af[1] = {SCALAPACK_PPOSVX_VALUE(2.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE expected_x[1] = {SCALAPACK_PPOSVX_VALUE(2.0, 1.0)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = 0.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {0.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOSVX_LABEL " solve info");
        ASSERT_TRUE(equed == 'N', SCALAPACK_PPOSVX_LABEL " equed after solve");
        SCALAPACK_PPOSVX_ASSERT_REAL_EQ(s[0], 1.0, SCALAPACK_PPOSVX_LABEL " scale[0]");
        pposvx_assert_array_close(af, expected_af, 1, SCALAPACK_PPOSVX_LABEL " factor");
        pposvx_assert_array_close(x, expected_x, 1, SCALAPACK_PPOSVX_LABEL " solve");
        ASSERT_TRUE(rcond > 0.0F, SCALAPACK_PPOSVX_LABEL " reciprocal condition positive");
        ASSERT_TRUE(rcond <= 1.0F, SCALAPACK_PPOSVX_LABEL " reciprocal condition bounded");
        ASSERT_TRUE(ferr[0] >= 0.0F, SCALAPACK_PPOSVX_LABEL " forward error nonnegative");
        ASSERT_TRUE(berr[0] >= 0.0F, SCALAPACK_PPOSVX_LABEL " backward error nonnegative");
    }

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": reuses a caller-supplied factorization");
    {
        char fact = 'F';
        char uplo = 'L';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 13;
        int ja = 15;
        int desca[9] = {37, 38, 39, 40, 41, 42, 43, 44, 45};
        int iaf = 21;
        int jaf = 23;
        int descaf[9] = {27, 28, 29, 30, 31, 32, 33, 34, 35};
        int ib = 31;
        int jb = 33;
        int descb[9] = {17, 18, 19, 20, 21, 22, 23, 24, 25};
        int ix = 41;
        int jx = 43;
        int descx[9] = {7, 8, 9, 10, 11, 12, 13, 14, 15};
        int lwork = 4;
        int laux = 4;
        int info = -1;
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(4.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(2.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(10.0, 5.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE expected_af[1] = {SCALAPACK_PPOSVX_VALUE(2.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE expected_x[1] = {SCALAPACK_PPOSVX_VALUE(2.5, 1.25)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = 0.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {1.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PPOSVX_LABEL " reuse info");
        pposvx_assert_array_close(af, expected_af, 1, SCALAPACK_PPOSVX_LABEL " reused factor");
        pposvx_assert_array_close(x, expected_x, 1, SCALAPACK_PPOSVX_LABEL " reused solve");
    }

    TEST_CASE(SCALAPACK_PPOSVX_LABEL ": non positive definite diagonal reports failure");
    {
        char fact = 'N';
        char uplo = 'L';
        char equed = '?';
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
        SCALAPACK_PPOSVX_TYPE a[1] = {SCALAPACK_PPOSVX_VALUE(0.0, 0.0)};
        SCALAPACK_PPOSVX_TYPE af[1] = {SCALAPACK_PPOSVX_VALUE(-5.0, 2.0)};
        SCALAPACK_PPOSVX_TYPE b[1] = {SCALAPACK_PPOSVX_VALUE(8.0, 4.0)};
        SCALAPACK_PPOSVX_TYPE x[1] = {SCALAPACK_PPOSVX_VALUE(13.0, -3.0)};
        SCALAPACK_PPOSVX_TYPE expected_x[1] = {SCALAPACK_PPOSVX_VALUE(13.0, -3.0)};
        SCALAPACK_PPOSVX_WORK_TYPE work[4] = {
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
            SCALAPACK_PPOSVX_VALUE(0.0, 0.0),
        };
        SCALAPACK_PPOSVX_AUX_TYPE aux[4] = {0, 0, 0, 0};
        SCALAPACK_PPOSVX_REAL_TYPE rcond = 0.0;
        SCALAPACK_PPOSVX_REAL_TYPE ferr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE berr[1] = {0.0};
        SCALAPACK_PPOSVX_REAL_TYPE s[1] = {0.0};

        SCALAPACK_PPOSVX_CALL(&fact, &uplo, &n, &nrhs,
                              a, &ia, &ja, desca,
                              af, &iaf, &jaf, descaf,
                              &equed, s,
                              b, &ib, &jb, descb,
                              x, &ix, &jx, descx,
                              &rcond, ferr, berr,
                              work, &lwork, aux, &laux, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PPOSVX_LABEL " non positive definite info");
        pposvx_assert_array_close(x, expected_x, 1, SCALAPACK_PPOSVX_LABEL " failure x");
    }
}

int main(void) {
    srand(42);
    test_pposvx_basic();
    print_test_summary(SCALAPACK_PPOSVX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}