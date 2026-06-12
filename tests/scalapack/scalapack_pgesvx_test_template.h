#ifndef SCALAPACK_PGESVX_LABEL
#error SCALAPACK_PGESVX_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESVX_TYPE
#error SCALAPACK_PGESVX_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESVX_REAL_TYPE
#error SCALAPACK_PGESVX_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESVX_VALUE
#error SCALAPACK_PGESVX_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESVX_ASSERT_EQ
#error SCALAPACK_PGESVX_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESVX_ASSERT_REAL_EQ
#error SCALAPACK_PGESVX_ASSERT_REAL_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_PGESVX_CALL
#error SCALAPACK_PGESVX_CALL must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void pgesvx_assert_vector_eq(const SCALAPACK_PGESVX_TYPE *actual,
                                    const SCALAPACK_PGESVX_TYPE *expected,
                                    int length,
                                    const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_PGESVX_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_pgesvx_basic(void) {
    TEST_SUITE(SCALAPACK_PGESVX_LABEL " basic");

    TEST_CASE(SCALAPACK_PGESVX_LABEL ": n=0 quick return preserves buffers and defaults");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = '?';
        int n = 0;
        int nrhs = 1;
        int ia = 4;
        int ja = 6;
        int iaf = 5;
        int jaf = 7;
        int ib = 8;
        int jb = 9;
        int ix = 10;
        int jx = 11;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {7};
        int iwork[1] = {13};
        int info = -123;
        SCALAPACK_PGESVX_TYPE a[1] = {SCALAPACK_PGESVX_VALUE(1.0, -2.0)};
        SCALAPACK_PGESVX_TYPE expected_a[1] = {SCALAPACK_PGESVX_VALUE(1.0, -2.0)};
        SCALAPACK_PGESVX_TYPE af[1] = {SCALAPACK_PGESVX_VALUE(3.0, -4.0)};
        SCALAPACK_PGESVX_TYPE expected_af[1] = {SCALAPACK_PGESVX_VALUE(3.0, -4.0)};
        SCALAPACK_PGESVX_TYPE b[1] = {SCALAPACK_PGESVX_VALUE(5.0, -6.0)};
        SCALAPACK_PGESVX_TYPE expected_b[1] = {SCALAPACK_PGESVX_VALUE(5.0, -6.0)};
        SCALAPACK_PGESVX_TYPE x[1] = {SCALAPACK_PGESVX_VALUE(7.0, -8.0)};
        SCALAPACK_PGESVX_TYPE expected_x[1] = {SCALAPACK_PGESVX_VALUE(7.0, -8.0)};
        SCALAPACK_PGESVX_REAL_TYPE r[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE c[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE rcond = (SCALAPACK_PGESVX_REAL_TYPE)(-1.0);
        SCALAPACK_PGESVX_REAL_TYPE ferr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)(-2.0)};
        SCALAPACK_PGESVX_REAL_TYPE berr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)(-3.0)};
        SCALAPACK_PGESVX_TYPE work[4] = {
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGESVX_REAL_TYPE rwork[4] = {
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0
        };

        SCALAPACK_PGESVX_CALL(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv,
                              &equed, r, c, b, &ib, &jb, descb, x, &ix, &jx, descx, &rcond, ferr, berr,
                              work, rwork, iwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGESVX_LABEL " n=0 info");
        ASSERT_TRUE(equed == 'N', SCALAPACK_PGESVX_LABEL " n=0 equed reset");
        ASSERT_EQ_INT(7, ipiv[0], SCALAPACK_PGESVX_LABEL " n=0 ipiv preserved");
        SCALAPACK_PGESVX_ASSERT_REAL_EQ(rcond, (SCALAPACK_PGESVX_REAL_TYPE)1.0, SCALAPACK_PGESVX_LABEL " n=0 rcond");
        pgesvx_assert_vector_eq(a, expected_a, 1, SCALAPACK_PGESVX_LABEL " n=0 a");
        pgesvx_assert_vector_eq(af, expected_af, 1, SCALAPACK_PGESVX_LABEL " n=0 af");
        pgesvx_assert_vector_eq(b, expected_b, 1, SCALAPACK_PGESVX_LABEL " n=0 b");
        pgesvx_assert_vector_eq(x, expected_x, 1, SCALAPACK_PGESVX_LABEL " n=0 x");
    }

    TEST_CASE(SCALAPACK_PGESVX_LABEL ": invalid fact is rejected");
    {
        char fact = 'Q';
        char trans = 'N';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int iaf = 1;
        int jaf = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {5};
        int iwork[1] = {0};
        int info = 0;
        SCALAPACK_PGESVX_TYPE a[1] = {SCALAPACK_PGESVX_VALUE(4.0, 0.0)};
        SCALAPACK_PGESVX_TYPE af[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_TYPE b[1] = {SCALAPACK_PGESVX_VALUE(8.0, 0.0)};
        SCALAPACK_PGESVX_TYPE x[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_REAL_TYPE r[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE c[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE rcond = (SCALAPACK_PGESVX_REAL_TYPE)0.0;
        SCALAPACK_PGESVX_REAL_TYPE ferr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_REAL_TYPE berr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_TYPE work[4] = {
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGESVX_REAL_TYPE rwork[4] = {
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0
        };

        SCALAPACK_PGESVX_CALL(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv,
                              &equed, r, c, b, &ib, &jb, descb, x, &ix, &jx, descx, &rcond, ferr, berr,
                              work, rwork, iwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_PGESVX_LABEL " invalid fact info");
    }

    TEST_CASE(SCALAPACK_PGESVX_LABEL ": invalid trans is rejected");
    {
        char fact = 'N';
        char trans = 'Q';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int iaf = 1;
        int jaf = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {5};
        int iwork[1] = {0};
        int info = 0;
        SCALAPACK_PGESVX_TYPE a[1] = {SCALAPACK_PGESVX_VALUE(4.0, 0.0)};
        SCALAPACK_PGESVX_TYPE af[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_TYPE b[1] = {SCALAPACK_PGESVX_VALUE(8.0, 0.0)};
        SCALAPACK_PGESVX_TYPE x[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_REAL_TYPE r[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE c[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE rcond = (SCALAPACK_PGESVX_REAL_TYPE)0.0;
        SCALAPACK_PGESVX_REAL_TYPE ferr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_REAL_TYPE berr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_TYPE work[4] = {
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGESVX_REAL_TYPE rwork[4] = {
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0
        };

        SCALAPACK_PGESVX_CALL(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv,
                              &equed, r, c, b, &ib, &jb, descb, x, &ix, &jx, descx, &rcond, ferr, berr,
                              work, rwork, iwork, &info);

        ASSERT_EQ_INT(-2, info, SCALAPACK_PGESVX_LABEL " invalid trans info");
    }

    TEST_CASE(SCALAPACK_PGESVX_LABEL ": negative n is rejected");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = 'N';
        int n = -1;
        int nrhs = 1;
        int ia = 1;
        int ja = 1;
        int iaf = 1;
        int jaf = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {5};
        int iwork[1] = {0};
        int info = 0;
        SCALAPACK_PGESVX_TYPE a[1] = {SCALAPACK_PGESVX_VALUE(4.0, 0.0)};
        SCALAPACK_PGESVX_TYPE af[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_TYPE b[1] = {SCALAPACK_PGESVX_VALUE(8.0, 0.0)};
        SCALAPACK_PGESVX_TYPE x[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_REAL_TYPE r[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE c[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE rcond = (SCALAPACK_PGESVX_REAL_TYPE)0.0;
        SCALAPACK_PGESVX_REAL_TYPE ferr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_REAL_TYPE berr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_TYPE work[4] = {
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGESVX_REAL_TYPE rwork[4] = {
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0
        };

        SCALAPACK_PGESVX_CALL(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv,
                              &equed, r, c, b, &ib, &jb, descb, x, &ix, &jx, descx, &rcond, ferr, berr,
                              work, rwork, iwork, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_PGESVX_LABEL " negative n info");
    }

    TEST_CASE(SCALAPACK_PGESVX_LABEL ": negative nrhs is rejected");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = 'N';
        int n = 1;
        int nrhs = -1;
        int ia = 1;
        int ja = 1;
        int iaf = 1;
        int jaf = 1;
        int ib = 1;
        int jb = 1;
        int ix = 1;
        int jx = 1;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {5};
        int iwork[1] = {0};
        int info = 0;
        SCALAPACK_PGESVX_TYPE a[1] = {SCALAPACK_PGESVX_VALUE(4.0, 0.0)};
        SCALAPACK_PGESVX_TYPE af[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_TYPE b[1] = {SCALAPACK_PGESVX_VALUE(8.0, 0.0)};
        SCALAPACK_PGESVX_TYPE x[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_REAL_TYPE r[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE c[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE rcond = (SCALAPACK_PGESVX_REAL_TYPE)0.0;
        SCALAPACK_PGESVX_REAL_TYPE ferr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_REAL_TYPE berr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_TYPE work[4] = {
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGESVX_REAL_TYPE rwork[4] = {
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0
        };

        SCALAPACK_PGESVX_CALL(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv,
                              &equed, r, c, b, &ib, &jb, descb, x, &ix, &jx, descx, &rcond, ferr, berr,
                              work, rwork, iwork, &info);

        ASSERT_EQ_INT(-4, info, SCALAPACK_PGESVX_LABEL " negative nrhs info");
    }

    TEST_CASE(SCALAPACK_PGESVX_LABEL ": descriptor offsets preserve exact 1x1 solve");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 7;
        int ja = 9;
        int iaf = 11;
        int jaf = 13;
        int ib = 15;
        int jb = 17;
        int ix = 19;
        int jx = 21;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {0};
        int iwork[1] = {0};
        int info = -123;
        SCALAPACK_PGESVX_TYPE a[1] = {SCALAPACK_PGESVX_VALUE(4.0, 0.0)};
        SCALAPACK_PGESVX_TYPE af[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_TYPE b[1] = {SCALAPACK_PGESVX_VALUE(8.0, 0.0)};
        SCALAPACK_PGESVX_TYPE x[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_REAL_TYPE r[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE c[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE rcond = (SCALAPACK_PGESVX_REAL_TYPE)0.0;
        SCALAPACK_PGESVX_REAL_TYPE ferr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_REAL_TYPE berr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_TYPE work[4] = {
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGESVX_REAL_TYPE rwork[4] = {
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0
        };

        SCALAPACK_PGESVX_CALL(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv,
                              &equed, r, c, b, &ib, &jb, descb, x, &ix, &jx, descx, &rcond, ferr, berr,
                              work, rwork, iwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_PGESVX_LABEL " exact solve info");
        ASSERT_TRUE(equed == 'N', SCALAPACK_PGESVX_LABEL " exact solve equed");
        ASSERT_EQ_INT(1, ipiv[0], SCALAPACK_PGESVX_LABEL " exact solve pivot");
        SCALAPACK_PGESVX_ASSERT_EQ(x[0], SCALAPACK_PGESVX_VALUE(2.0, 0.0), SCALAPACK_PGESVX_LABEL " exact solve x");
        ASSERT_TRUE(rcond > (SCALAPACK_PGESVX_REAL_TYPE)0.0, SCALAPACK_PGESVX_LABEL " exact solve rcond positive");
        ASSERT_TRUE(ferr[0] >= (SCALAPACK_PGESVX_REAL_TYPE)0.0, SCALAPACK_PGESVX_LABEL " exact solve ferr nonnegative");
        ASSERT_TRUE(berr[0] >= (SCALAPACK_PGESVX_REAL_TYPE)0.0, SCALAPACK_PGESVX_LABEL " exact solve berr nonnegative");
    }

    TEST_CASE(SCALAPACK_PGESVX_LABEL ": singular matrix reports first pivot");
    {
        char fact = 'N';
        char trans = 'N';
        char equed = 'N';
        int n = 1;
        int nrhs = 1;
        int ia = 3;
        int ja = 5;
        int iaf = 7;
        int jaf = 9;
        int ib = 11;
        int jb = 13;
        int ix = 15;
        int jx = 17;
        int desca[9] = {0};
        int descaf[9] = {0};
        int descb[9] = {0};
        int descx[9] = {0};
        int ipiv[1] = {0};
        int iwork[1] = {0};
        int info = 0;
        SCALAPACK_PGESVX_TYPE a[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_TYPE af[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_TYPE b[1] = {SCALAPACK_PGESVX_VALUE(1.0, 0.0)};
        SCALAPACK_PGESVX_TYPE x[1] = {SCALAPACK_PGESVX_VALUE(0.0, 0.0)};
        SCALAPACK_PGESVX_REAL_TYPE r[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE c[1] = {(SCALAPACK_PGESVX_REAL_TYPE)1.0};
        SCALAPACK_PGESVX_REAL_TYPE rcond = (SCALAPACK_PGESVX_REAL_TYPE)0.0;
        SCALAPACK_PGESVX_REAL_TYPE ferr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_REAL_TYPE berr[1] = {(SCALAPACK_PGESVX_REAL_TYPE)0.0};
        SCALAPACK_PGESVX_TYPE work[4] = {
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0),
            SCALAPACK_PGESVX_VALUE(0.0, 0.0)
        };
        SCALAPACK_PGESVX_REAL_TYPE rwork[4] = {
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0,
            (SCALAPACK_PGESVX_REAL_TYPE)0.0
        };

        SCALAPACK_PGESVX_CALL(&fact, &trans, &n, &nrhs, a, &ia, &ja, desca, af, &iaf, &jaf, descaf, ipiv,
                              &equed, r, c, b, &ib, &jb, descb, x, &ix, &jx, descx, &rcond, ferr, berr,
                              work, rwork, iwork, &info);

        ASSERT_EQ_INT(1, info, SCALAPACK_PGESVX_LABEL " singular info");
    }
}

int main(void) {
    srand(42);
    test_pgesvx_basic();
    print_test_summary(SCALAPACK_PGESVX_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}