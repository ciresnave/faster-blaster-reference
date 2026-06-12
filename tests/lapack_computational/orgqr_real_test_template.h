#ifndef ORGQR_LABEL
#error "ORGQR_LABEL must be defined before including orgqr_real_test_template.h"
#endif

#ifndef ORGQR_SCALAR_TYPE
#error "ORGQR_SCALAR_TYPE must be defined before including orgqr_real_test_template.h"
#endif

#ifndef ORGQR_CALL
#error "ORGQR_CALL must be defined before including orgqr_real_test_template.h"
#endif

#ifndef GEQRF_CALL
#error "GEQRF_CALL must be defined before including orgqr_real_test_template.h"
#endif

#ifndef ORGQR_ZERO
#error "ORGQR_ZERO must be defined before including orgqr_real_test_template.h"
#endif

#ifndef ORGQR_ONE
#error "ORGQR_ONE must be defined before including orgqr_real_test_template.h"
#endif

#ifndef ORGQR_SENTINEL
#error "ORGQR_SENTINEL must be defined before including orgqr_real_test_template.h"
#endif

#ifndef ORGQR_ASSERT_EQ
#error "ORGQR_ASSERT_EQ must be defined before including orgqr_real_test_template.h"
#endif

static void ORGQR_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int info = 123;
    ORGQR_SCALAR_TYPE a[1] = {ORGQR_ZERO};
    ORGQR_SCALAR_TYPE tau[1] = {ORGQR_ZERO};
    ORGQR_SCALAR_TYPE work[1] = {ORGQR_ZERO};

    TEST_CASE(ORGQR_LABEL ": invalid m sets info=-1");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -1, ORGQR_LABEL " invalid m info");
}

static void ORGQR_TEST_INVALID_N(void) {
    int m = 1;
    int n = 2;
    int k = 0;
    int lda = 1;
    int lwork = 2;
    int info = 123;
    ORGQR_SCALAR_TYPE a[1] = {ORGQR_ZERO};
    ORGQR_SCALAR_TYPE tau[1] = {ORGQR_ZERO};
    ORGQR_SCALAR_TYPE work[2] = {ORGQR_ZERO, ORGQR_ZERO};

    TEST_CASE(ORGQR_LABEL ": invalid n sets info=-2");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -2, ORGQR_LABEL " invalid n info");
}

static void ORGQR_TEST_INVALID_K(void) {
    int m = 2;
    int n = 2;
    int k = 3;
    int lda = 2;
    int lwork = 2;
    int info = 123;
    ORGQR_SCALAR_TYPE a[4] = {ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE tau[2] = {ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE work[2] = {ORGQR_ZERO, ORGQR_ZERO};

    TEST_CASE(ORGQR_LABEL ": invalid k sets info=-3");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -3, ORGQR_LABEL " invalid k info");
}

static void ORGQR_TEST_INVALID_LDA(void) {
    int m = 2;
    int n = 1;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int info = 123;
    ORGQR_SCALAR_TYPE a[2] = {ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE tau[1] = {ORGQR_ZERO};
    ORGQR_SCALAR_TYPE work[1] = {ORGQR_ZERO};

    TEST_CASE(ORGQR_LABEL ": invalid lda sets info=-5");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -5, ORGQR_LABEL " invalid lda info");
}

static void ORGQR_TEST_INVALID_LWORK(void) {
    int m = 2;
    int n = 2;
    int k = 0;
    int lda = 2;
    int lwork = 1;
    int info = 123;
    ORGQR_SCALAR_TYPE a[4] = {ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE tau[2] = {ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE work[1] = {ORGQR_ZERO};

    TEST_CASE(ORGQR_LABEL ": invalid lwork sets info=-8");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -8, ORGQR_LABEL " invalid lwork info");
}

static void ORGQR_TEST_WORK_QUERY(void) {
    int m = 2;
    int n = 2;
    int k = 0;
    int lda = 2;
    int lwork = -1;
    int info = -77;
    ORGQR_SCALAR_TYPE a[4] = {ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE tau[2] = {ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE work[1] = {ORGQR_ZERO};

    TEST_CASE(ORGQR_LABEL ": workspace query returns positive size");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORGQR_LABEL " workspace query info");
    ASSERT_TRUE(work[0] >= ORGQR_ONE, ORGQR_LABEL " workspace query size");
}

static void ORGQR_TEST_QUICK_RETURN(void) {
    int m = 0;
    int n = 0;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int info = -77;
    ORGQR_SCALAR_TYPE a[1] = {ORGQR_SENTINEL};
    ORGQR_SCALAR_TYPE tau[1] = {ORGQR_SENTINEL};
    ORGQR_SCALAR_TYPE work[1] = {ORGQR_SENTINEL};

    TEST_CASE(ORGQR_LABEL ": quick return preserves buffers");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORGQR_LABEL " quick return info");
    ORGQR_ASSERT_EQ(a[0], ORGQR_SENTINEL, ORGQR_LABEL " quick return A");
    ORGQR_ASSERT_EQ(tau[0], ORGQR_SENTINEL, ORGQR_LABEL " quick return tau");
    ORGQR_ASSERT_EQ(work[0], ORGQR_SENTINEL, ORGQR_LABEL " quick return work");
}

static void ORGQR_TEST_K_ZERO_IDENTITY(void) {
    int m = 3;
    int n = 2;
    int k = 0;
    int lda = 3;
    int lwork = 2;
    int info = -77;
    ORGQR_SCALAR_TYPE a[6] = {
        ORGQR_SENTINEL, ORGQR_SENTINEL, ORGQR_SENTINEL,
        ORGQR_SENTINEL, ORGQR_SENTINEL, ORGQR_SENTINEL
    };
    ORGQR_SCALAR_TYPE tau[1] = {ORGQR_SENTINEL};
    ORGQR_SCALAR_TYPE work[2] = {ORGQR_SENTINEL, ORGQR_SENTINEL};
    const ORGQR_SCALAR_TYPE expected[6] = {
        ORGQR_ONE, ORGQR_ZERO, ORGQR_ZERO,
        ORGQR_ZERO, ORGQR_ONE, ORGQR_ZERO
    };

    TEST_CASE(ORGQR_LABEL ": k=0 produces leading identity columns");
    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORGQR_LABEL " k=0 info");
    for (int index = 0; index < 6; ++index) {
        ORGQR_ASSERT_EQ(a[index], expected[index], ORGQR_LABEL " k=0 identity entry");
    }
}

static void ORGQR_TEST_ORTHOGONALITY(void) {
    int m = 2;
    int n = 2;
    int k = 2;
    int lda = 2;
    int geqrf_lwork = 4;
    int lwork = 4;
    int geqrf_info = -77;
    int info = -77;
    ORGQR_SCALAR_TYPE a[4] = {
        ORGQR_ONE, (ORGQR_SCALAR_TYPE)3.0,
        (ORGQR_SCALAR_TYPE)2.0, (ORGQR_SCALAR_TYPE)4.0
    };
    ORGQR_SCALAR_TYPE tau[2] = {ORGQR_ZERO, ORGQR_ZERO};
    ORGQR_SCALAR_TYPE work[4] = {ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO, ORGQR_ZERO};

    TEST_CASE(ORGQR_LABEL ": 2x2 result has orthonormal columns");
    GEQRF_CALL(&m, &n, a, &lda, tau, work, &geqrf_lwork, &geqrf_info);
    ASSERT_EQ_INT(geqrf_info, 0, ORGQR_LABEL " geqrf setup info");

    ORGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORGQR_LABEL " orgqr info");

    ORGQR_SCALAR_TYPE col1_sq = a[0] * a[0] + a[1] * a[1];
    ORGQR_SCALAR_TYPE col2_sq = a[2] * a[2] + a[3] * a[3];
    ORGQR_SCALAR_TYPE dot_12 = a[0] * a[2] + a[1] * a[3];
    ORGQR_ASSERT_EQ(col1_sq, ORGQR_ONE, ORGQR_LABEL " col1 norm");
    ORGQR_ASSERT_EQ(col2_sq, ORGQR_ONE, ORGQR_LABEL " col2 norm");
    ORGQR_ASSERT_EQ(dot_12, ORGQR_ZERO, ORGQR_LABEL " col dot");
}

static void ORGQR_RUN_REAL_TESTS(void) {
    TEST_SUITE(ORGQR_LABEL " basic");
    ORGQR_TEST_INVALID_M();
    ORGQR_TEST_INVALID_N();
    ORGQR_TEST_INVALID_K();
    ORGQR_TEST_INVALID_LDA();
    ORGQR_TEST_INVALID_LWORK();
    ORGQR_TEST_WORK_QUERY();
    ORGQR_TEST_QUICK_RETURN();
    ORGQR_TEST_K_ZERO_IDENTITY();
    ORGQR_TEST_ORTHOGONALITY();
}
