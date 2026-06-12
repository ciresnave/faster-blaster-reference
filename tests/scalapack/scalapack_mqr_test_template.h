#ifndef SCALAPACK_MQR_LABEL
#error SCALAPACK_MQR_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_MQR_TYPE
#error SCALAPACK_MQR_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_MQR_VALUE
#error SCALAPACK_MQR_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_MQR_ASSERT_EQ
#error SCALAPACK_MQR_ASSERT_EQ must be defined before including this template.
#endif

#ifndef SCALAPACK_MQR_ASSERT_QUERY_WORK
#error SCALAPACK_MQR_ASSERT_QUERY_WORK must be defined before including this template.
#endif

#ifndef SCALAPACK_MQR_CALL
#error SCALAPACK_MQR_CALL must be defined before including this template.
#endif

#ifndef SCALAPACK_MQR_TRANS_APPLY
#error SCALAPACK_MQR_TRANS_APPLY must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>

static void mqr_assert_vector_eq(const SCALAPACK_MQR_TYPE *actual,
                                 const SCALAPACK_MQR_TYPE *expected,
                                 int length,
                                 const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];

        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        SCALAPACK_MQR_ASSERT_EQ(actual[index], expected[index], label);
    }
}

static void test_mqr_basic(void) {
    TEST_SUITE(SCALAPACK_MQR_LABEL " basic");

    TEST_CASE(SCALAPACK_MQR_LABEL ": left m=0 quick-return preserves data");
    {
        char side = 'L';
        char trans = 'N';
        int m = 0;
        int n = 1;
        int k = 0;
        int ia = 4;
        int ja = 6;
        int ic = 8;
        int jc = 10;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(9.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(8.0, 0.0)};
        SCALAPACK_MQR_TYPE c[1] = {SCALAPACK_MQR_VALUE(7.0, 0.0)};
        SCALAPACK_MQR_TYPE work[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_a[1] = {SCALAPACK_MQR_VALUE(9.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_tau[1] = {SCALAPACK_MQR_VALUE(8.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_c[1] = {SCALAPACK_MQR_VALUE(7.0, 0.0)};

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_MQR_LABEL " left m=0 info");
        mqr_assert_vector_eq(a, expected_a, 1, SCALAPACK_MQR_LABEL " left m=0 a");
        mqr_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_MQR_LABEL " left m=0 tau");
        mqr_assert_vector_eq(c, expected_c, 1, SCALAPACK_MQR_LABEL " left m=0 c");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": right n=0 quick-return preserves data");
    {
        char side = 'R';
        char trans = 'N';
        int m = 1;
        int n = 0;
        int k = 0;
        int ia = 3;
        int ja = 5;
        int ic = 7;
        int jc = 9;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 1;
        int info = -123;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(4.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(5.0, 0.0)};
        SCALAPACK_MQR_TYPE c[1] = {SCALAPACK_MQR_VALUE(6.0, 0.0)};
        SCALAPACK_MQR_TYPE work[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_a[1] = {SCALAPACK_MQR_VALUE(4.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_tau[1] = {SCALAPACK_MQR_VALUE(5.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_c[1] = {SCALAPACK_MQR_VALUE(6.0, 0.0)};

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_MQR_LABEL " right n=0 info");
        mqr_assert_vector_eq(a, expected_a, 1, SCALAPACK_MQR_LABEL " right n=0 a");
        mqr_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_MQR_LABEL " right n=0 tau");
        mqr_assert_vector_eq(c, expected_c, 1, SCALAPACK_MQR_LABEL " right n=0 c");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": workspace query returns positive size");
    {
        char side = 'L';
        char trans = SCALAPACK_MQR_TRANS_APPLY;
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = -1;
        int info = -123;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(-2.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(2.0, 0.0)};
        SCALAPACK_MQR_TYPE c[1] = {SCALAPACK_MQR_VALUE(5.0, 0.0)};
        SCALAPACK_MQR_TYPE work[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_a[1] = {SCALAPACK_MQR_VALUE(-2.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_tau[1] = {SCALAPACK_MQR_VALUE(2.0, 0.0)};
        SCALAPACK_MQR_TYPE expected_c[1] = {SCALAPACK_MQR_VALUE(5.0, 0.0)};

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_MQR_LABEL " query info");
        SCALAPACK_MQR_ASSERT_QUERY_WORK(work[0], SCALAPACK_MQR_LABEL " query work");
        mqr_assert_vector_eq(a, expected_a, 1, SCALAPACK_MQR_LABEL " query a");
        mqr_assert_vector_eq(tau, expected_tau, 1, SCALAPACK_MQR_LABEL " query tau");
        mqr_assert_vector_eq(c, expected_c, 1, SCALAPACK_MQR_LABEL " query c");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": invalid side is rejected");
    {
        char side = 'X';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 0;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(1.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};
        SCALAPACK_MQR_TYPE c[1] = {SCALAPACK_MQR_VALUE(1.0, 0.0)};
        SCALAPACK_MQR_TYPE work[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(-1, info, SCALAPACK_MQR_LABEL " invalid side info");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": negative row count is rejected");
    {
        char side = 'L';
        char trans = 'N';
        int m = -1;
        int n = 1;
        int k = 0;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 1;
        int info = 0;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(1.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};
        SCALAPACK_MQR_TYPE c[1] = {SCALAPACK_MQR_VALUE(1.0, 0.0)};
        SCALAPACK_MQR_TYPE work[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(-3, info, SCALAPACK_MQR_LABEL " negative m info");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": k larger than the reflector order is rejected");
    {
        char side = 'R';
        char trans = 'N';
        int m = 2;
        int n = 1;
        int k = 2;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 2;
        int info = 0;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(1.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[2] = {
            SCALAPACK_MQR_VALUE(0.0, 0.0),
            SCALAPACK_MQR_VALUE(0.0, 0.0)
        };
        SCALAPACK_MQR_TYPE c[2] = {
            SCALAPACK_MQR_VALUE(2.0, 0.0),
            SCALAPACK_MQR_VALUE(3.0, 0.0)
        };
        SCALAPACK_MQR_TYPE work[2] = {
            SCALAPACK_MQR_VALUE(0.0, 0.0),
            SCALAPACK_MQR_VALUE(0.0, 0.0)
        };

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(-5, info, SCALAPACK_MQR_LABEL " k bound info");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": too-small workspace is rejected");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 1;
        int ja = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 0;
        int info = 0;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(-2.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(2.0, 0.0)};
        SCALAPACK_MQR_TYPE c[1] = {SCALAPACK_MQR_VALUE(5.0, 0.0)};
        SCALAPACK_MQR_TYPE work[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(-12, info, SCALAPACK_MQR_LABEL " lwork info");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": k zero leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 1;
        int n = 2;
        int k = 0;
        int ia = 2;
        int ja = 4;
        int ic = 6;
        int jc = 8;
        int desca[9] = {0};
        int descc[9] = {0};
        int lwork = 2;
        int info = -123;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};
        SCALAPACK_MQR_TYPE c[2] = {
            SCALAPACK_MQR_VALUE(2.0, 0.0),
            SCALAPACK_MQR_VALUE(3.0, 0.0)
        };
        SCALAPACK_MQR_TYPE work[2] = {
            SCALAPACK_MQR_VALUE(0.0, 0.0),
            SCALAPACK_MQR_VALUE(0.0, 0.0)
        };
        SCALAPACK_MQR_TYPE expected_c[2] = {
            SCALAPACK_MQR_VALUE(2.0, 0.0),
            SCALAPACK_MQR_VALUE(3.0, 0.0)
        };

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_MQR_LABEL " k=0 info");
        mqr_assert_vector_eq(c, expected_c, 2, SCALAPACK_MQR_LABEL " k=0 c");
    }

    TEST_CASE(SCALAPACK_MQR_LABEL ": descriptor offsets preserve scalar reflector application");
    {
        char side = 'L';
        char trans = SCALAPACK_MQR_TRANS_APPLY;
        int m = 1;
        int n = 1;
        int k = 1;
        int ia = 5;
        int ja = 7;
        int ic = 9;
        int jc = 11;
        int desca[9] = {9, 8, 7, 6, 5, 4, 3, 2, 1};
        int descc[9] = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        int lwork = 1;
        int info = -123;
        SCALAPACK_MQR_TYPE a[1] = {SCALAPACK_MQR_VALUE(-2.0, 0.0)};
        SCALAPACK_MQR_TYPE tau[1] = {SCALAPACK_MQR_VALUE(2.0, 0.0)};
        SCALAPACK_MQR_TYPE c[1] = {SCALAPACK_MQR_VALUE(5.0, 0.0)};
        SCALAPACK_MQR_TYPE work[1] = {SCALAPACK_MQR_VALUE(0.0, 0.0)};

        SCALAPACK_MQR_CALL(&side, &trans, &m, &n, &k,
                           a, &ia, &ja, desca, tau,
                           c, &ic, &jc, descc,
                           work, &lwork, &info);

        ASSERT_EQ_INT(0, info, SCALAPACK_MQR_LABEL " scalar info");
        SCALAPACK_MQR_ASSERT_EQ(c[0], SCALAPACK_MQR_VALUE(-5.0, 0.0), SCALAPACK_MQR_LABEL " scalar c");
    }
}

int main(void) {
    srand(42);
    test_mqr_basic();
    print_test_summary(SCALAPACK_MQR_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

#undef SCALAPACK_MQR_TRANS_APPLY
#undef SCALAPACK_MQR_CALL
#undef SCALAPACK_MQR_ASSERT_QUERY_WORK
#undef SCALAPACK_MQR_ASSERT_EQ
#undef SCALAPACK_MQR_VALUE
#undef SCALAPACK_MQR_TYPE
#undef SCALAPACK_MQR_LABEL
