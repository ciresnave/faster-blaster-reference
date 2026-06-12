#ifndef ORG2L_LABEL
#error "ORG2L_LABEL must be defined before including org2l_real_test_template.h"
#endif

#ifndef ORG2L_SCALAR_TYPE
#error "ORG2L_SCALAR_TYPE must be defined before including org2l_real_test_template.h"
#endif

#ifndef ORG2L_CALL
#error "ORG2L_CALL must be defined before including org2l_real_test_template.h"
#endif

#ifndef GEQL2_CALL
#error "GEQL2_CALL must be defined before including org2l_real_test_template.h"
#endif

#ifndef ORG2L_ZERO
#error "ORG2L_ZERO must be defined before including org2l_real_test_template.h"
#endif

#ifndef ORG2L_ONE
#error "ORG2L_ONE must be defined before including org2l_real_test_template.h"
#endif

#ifndef ORG2L_SENTINEL
#error "ORG2L_SENTINEL must be defined before including org2l_real_test_template.h"
#endif

#ifndef ORG2L_ASSERT_EQ
#error "ORG2L_ASSERT_EQ must be defined before including org2l_real_test_template.h"
#endif

static void ORG2L_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int k = 0;
    int lda = 1;
    int info = 123;
    ORG2L_SCALAR_TYPE a[1] = {ORG2L_ZERO};
    ORG2L_SCALAR_TYPE tau[1] = {ORG2L_ZERO};
    ORG2L_SCALAR_TYPE work[1] = {ORG2L_ZERO};

    TEST_CASE(ORG2L_LABEL ": invalid m sets info=-1");
    ORG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -1, ORG2L_LABEL " invalid m info");
}

static void ORG2L_TEST_INVALID_N(void) {
    int m = 1;
    int n = 2;
    int k = 0;
    int lda = 1;
    int info = 123;
    ORG2L_SCALAR_TYPE a[1] = {ORG2L_ZERO};
    ORG2L_SCALAR_TYPE tau[1] = {ORG2L_ZERO};
    ORG2L_SCALAR_TYPE work[1] = {ORG2L_ZERO};

    TEST_CASE(ORG2L_LABEL ": invalid n sets info=-2");
    ORG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -2, ORG2L_LABEL " invalid n info");
}

static void ORG2L_TEST_INVALID_K(void) {
    int m = 3;
    int n = 2;
    int k = 3;
    int lda = 3;
    int info = 123;
    ORG2L_SCALAR_TYPE a[6] = {
        ORG2L_ZERO, ORG2L_ZERO, ORG2L_ZERO,
        ORG2L_ZERO, ORG2L_ZERO, ORG2L_ZERO
    };
    ORG2L_SCALAR_TYPE tau[2] = {ORG2L_ZERO, ORG2L_ZERO};
    ORG2L_SCALAR_TYPE work[2] = {ORG2L_ZERO, ORG2L_ZERO};

    TEST_CASE(ORG2L_LABEL ": invalid k sets info=-3");
    ORG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -3, ORG2L_LABEL " invalid k info");
}

static void ORG2L_TEST_INVALID_LDA(void) {
    int m = 2;
    int n = 1;
    int k = 0;
    int lda = 1;
    int info = 123;
    ORG2L_SCALAR_TYPE a[2] = {ORG2L_ZERO, ORG2L_ZERO};
    ORG2L_SCALAR_TYPE tau[1] = {ORG2L_ZERO};
    ORG2L_SCALAR_TYPE work[1] = {ORG2L_ZERO};

    TEST_CASE(ORG2L_LABEL ": invalid lda sets info=-5");
    ORG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -5, ORG2L_LABEL " invalid lda info");
}

static void ORG2L_TEST_QUICK_RETURN(void) {
    int m = 3;
    int n = 0;
    int k = 0;
    int lda = 3;
    int info = -77;
    ORG2L_SCALAR_TYPE a[1] = {ORG2L_SENTINEL};
    ORG2L_SCALAR_TYPE tau[1] = {ORG2L_SENTINEL};
    ORG2L_SCALAR_TYPE work[1] = {ORG2L_SENTINEL};

    TEST_CASE(ORG2L_LABEL ": n=0 quick return preserves buffers");
    ORG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, 0, ORG2L_LABEL " quick return info");
    ORG2L_ASSERT_EQ(a[0], ORG2L_SENTINEL, ORG2L_LABEL " quick return A");
    ORG2L_ASSERT_EQ(tau[0], ORG2L_SENTINEL, ORG2L_LABEL " quick return tau");
    ORG2L_ASSERT_EQ(work[0], ORG2L_SENTINEL, ORG2L_LABEL " quick return work");
}

static void ORG2L_TEST_K_ZERO_IDENTITY(void) {
    int m = 3;
    int n = 2;
    int k = 0;
    int lda = 3;
    int info = -77;
    ORG2L_SCALAR_TYPE a[6] = {
        ORG2L_SENTINEL, ORG2L_SENTINEL, ORG2L_SENTINEL,
        ORG2L_SENTINEL, ORG2L_SENTINEL, ORG2L_SENTINEL
    };
    ORG2L_SCALAR_TYPE tau[1] = {ORG2L_SENTINEL};
    ORG2L_SCALAR_TYPE work[2] = {ORG2L_SENTINEL, ORG2L_SENTINEL};
    const ORG2L_SCALAR_TYPE expected[6] = {
        ORG2L_ZERO, ORG2L_ONE, ORG2L_ZERO,
        ORG2L_ZERO, ORG2L_ZERO, ORG2L_ONE
    };

    TEST_CASE(ORG2L_LABEL ": k=0 produces trailing identity columns");
    ORG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, 0, ORG2L_LABEL " k=0 info");
    for (int index = 0; index < 6; ++index) {
        ORG2L_ASSERT_EQ(a[index], expected[index], ORG2L_LABEL " k=0 identity entry");
    }
}

static void ORG2L_TEST_ORTHOGONALITY(void) {
    int m = 3;
    int n = 3;
    int k = 3;
    int lda = 3;
    int info = -77;
    ORG2L_SCALAR_TYPE a[9] = {
        (ORG2L_SCALAR_TYPE)4.0, (ORG2L_SCALAR_TYPE)1.0, ORG2L_ZERO,
        (ORG2L_SCALAR_TYPE)1.0, (ORG2L_SCALAR_TYPE)4.0, (ORG2L_SCALAR_TYPE)1.0,
        ORG2L_ZERO, (ORG2L_SCALAR_TYPE)1.0, (ORG2L_SCALAR_TYPE)4.0
    };
    ORG2L_SCALAR_TYPE tau[3] = {ORG2L_ZERO, ORG2L_ZERO, ORG2L_ZERO};
    ORG2L_SCALAR_TYPE work[3] = {ORG2L_ZERO, ORG2L_ZERO, ORG2L_ZERO};
    int geql2_info = -77;

    TEST_CASE(ORG2L_LABEL ": 3x3 result is orthogonal");
    GEQL2_CALL(&m, &n, a, &lda, tau, work, &geql2_info);
    ASSERT_EQ_INT(geql2_info, 0, ORG2L_LABEL " geql2 setup info");

    ORG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, 0, ORG2L_LABEL " org2l info");
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            ORG2L_SCALAR_TYPE dot = ORG2L_ZERO;
            ORG2L_SCALAR_TYPE expect = (row == col) ? ORG2L_ONE : ORG2L_ZERO;
            for (int idx = 0; idx < 3; ++idx) {
                dot += a[idx + row * 3] * a[idx + col * 3];
            }
            ORG2L_ASSERT_EQ(dot, expect, ORG2L_LABEL " orthogonality");
        }
    }
}

static void ORG2L_RUN_REAL_TESTS(void) {
    TEST_SUITE(ORG2L_LABEL " basic");
    ORG2L_TEST_INVALID_M();
    ORG2L_TEST_INVALID_N();
    ORG2L_TEST_INVALID_K();
    ORG2L_TEST_INVALID_LDA();
    ORG2L_TEST_QUICK_RETURN();
    ORG2L_TEST_K_ZERO_IDENTITY();
    ORG2L_TEST_ORTHOGONALITY();
}
