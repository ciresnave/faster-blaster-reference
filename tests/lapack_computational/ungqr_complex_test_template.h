#ifndef UNGQR_LABEL
#error "UNGQR_LABEL must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_COMPLEX_TYPE
#error "UNGQR_COMPLEX_TYPE must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_REAL_TYPE
#error "UNGQR_REAL_TYPE must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_CALL
#error "UNGQR_CALL must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef GEQRF_CALL
#error "GEQRF_CALL must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_COMPLEX_ZERO
#error "UNGQR_COMPLEX_ZERO must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_COMPLEX_ONE
#error "UNGQR_COMPLEX_ONE must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_COMPLEX_SENTINEL
#error "UNGQR_COMPLEX_SENTINEL must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_ASSERT_COMPLEX_EQ
#error "UNGQR_ASSERT_COMPLEX_EQ must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_ASSERT_REAL_EQ
#error "UNGQR_ASSERT_REAL_EQ must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_REAL_FROM_DOUBLE
#error "UNGQR_REAL_FROM_DOUBLE must be defined before including ungqr_complex_test_template.h"
#endif

#ifndef UNGQR_CABS
#error "UNGQR_CABS must be defined before including ungqr_complex_test_template.h"
#endif

static void UNGQR_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int info = 123;
    UNGQR_COMPLEX_TYPE a[1] = {UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE tau[1] = {UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE work[1] = {UNGQR_COMPLEX_ZERO};

    TEST_CASE(UNGQR_LABEL ": invalid m sets info=-1");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -1, UNGQR_LABEL " invalid m info");
}

static void UNGQR_TEST_INVALID_N(void) {
    int m = 1;
    int n = 2;
    int k = 0;
    int lda = 1;
    int lwork = 2;
    int info = 123;
    UNGQR_COMPLEX_TYPE a[1] = {UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE tau[1] = {UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE work[2] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};

    TEST_CASE(UNGQR_LABEL ": invalid n sets info=-2");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -2, UNGQR_LABEL " invalid n info");
}

static void UNGQR_TEST_INVALID_K(void) {
    int m = 2;
    int n = 2;
    int k = 3;
    int lda = 2;
    int lwork = 2;
    int info = 123;
    UNGQR_COMPLEX_TYPE a[4] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE tau[2] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE work[2] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};

    TEST_CASE(UNGQR_LABEL ": invalid k sets info=-3");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -3, UNGQR_LABEL " invalid k info");
}

static void UNGQR_TEST_INVALID_LDA(void) {
    int m = 2;
    int n = 1;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int info = 123;
    UNGQR_COMPLEX_TYPE a[2] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE tau[1] = {UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE work[1] = {UNGQR_COMPLEX_ZERO};

    TEST_CASE(UNGQR_LABEL ": invalid lda sets info=-5");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -5, UNGQR_LABEL " invalid lda info");
}

static void UNGQR_TEST_INVALID_LWORK(void) {
    int m = 2;
    int n = 2;
    int k = 0;
    int lda = 2;
    int lwork = 1;
    int info = 123;
    UNGQR_COMPLEX_TYPE a[4] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE tau[2] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE work[1] = {UNGQR_COMPLEX_ZERO};

    TEST_CASE(UNGQR_LABEL ": invalid lwork sets info=-8");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -8, UNGQR_LABEL " invalid lwork info");
}

static void UNGQR_TEST_WORK_QUERY(void) {
    int m = 2;
    int n = 2;
    int k = 0;
    int lda = 2;
    int lwork = -1;
    int info = -77;
    UNGQR_COMPLEX_TYPE a[4] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE tau[2] = {UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE work[1] = {UNGQR_COMPLEX_ZERO};

    TEST_CASE(UNGQR_LABEL ": workspace query returns positive size");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, UNGQR_LABEL " workspace query info");
    ASSERT_TRUE(creal(work[0]) >= UNGQR_REAL_FROM_DOUBLE(1.0), UNGQR_LABEL " workspace query size");
}

static void UNGQR_TEST_QUICK_RETURN(void) {
    int m = 0;
    int n = 0;
    int k = 0;
    int lda = 1;
    int lwork = 1;
    int info = -77;
    UNGQR_COMPLEX_TYPE a[1] = {UNGQR_COMPLEX_SENTINEL};
    UNGQR_COMPLEX_TYPE tau[1] = {UNGQR_COMPLEX_SENTINEL};
    UNGQR_COMPLEX_TYPE work[1] = {UNGQR_COMPLEX_SENTINEL};

    TEST_CASE(UNGQR_LABEL ": quick return preserves buffers");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, UNGQR_LABEL " quick return info");
    UNGQR_ASSERT_COMPLEX_EQ(a[0], UNGQR_COMPLEX_SENTINEL, UNGQR_LABEL " quick return A");
    UNGQR_ASSERT_COMPLEX_EQ(tau[0], UNGQR_COMPLEX_SENTINEL, UNGQR_LABEL " quick return tau");
    UNGQR_ASSERT_COMPLEX_EQ(work[0], UNGQR_COMPLEX_SENTINEL, UNGQR_LABEL " quick return work");
}

static void UNGQR_TEST_K_ZERO_IDENTITY(void) {
    int m = 3;
    int n = 2;
    int k = 0;
    int lda = 3;
    int lwork = 2;
    int info = -77;
    UNGQR_COMPLEX_TYPE a[6] = {
        UNGQR_COMPLEX_SENTINEL, UNGQR_COMPLEX_SENTINEL, UNGQR_COMPLEX_SENTINEL,
        UNGQR_COMPLEX_SENTINEL, UNGQR_COMPLEX_SENTINEL, UNGQR_COMPLEX_SENTINEL
    };
    UNGQR_COMPLEX_TYPE tau[1] = {UNGQR_COMPLEX_SENTINEL};
    UNGQR_COMPLEX_TYPE work[2] = {UNGQR_COMPLEX_SENTINEL, UNGQR_COMPLEX_SENTINEL};
    const UNGQR_COMPLEX_TYPE expected[6] = {
        UNGQR_COMPLEX_ONE, UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ZERO,
        UNGQR_COMPLEX_ZERO, UNGQR_COMPLEX_ONE, UNGQR_COMPLEX_ZERO
    };

    TEST_CASE(UNGQR_LABEL ": k=0 produces leading identity columns");
    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, UNGQR_LABEL " k=0 info");
    for (int index = 0; index < 6; ++index) {
        UNGQR_ASSERT_COMPLEX_EQ(a[index], expected[index], UNGQR_LABEL " k=0 identity entry");
    }
}

static void UNGQR_TEST_ONE_BY_ONE_UNITARY(void) {
    int m = 1;
    int n = 1;
    int k = 1;
    int lda = 1;
    int geqrf_lwork = 1;
    int lwork = 1;
    int geqrf_info = -77;
    int info = -77;
    UNGQR_COMPLEX_TYPE a[1] = {(UNGQR_REAL_TYPE)3.0 + (UNGQR_REAL_TYPE)4.0 * _Complex_I};
    UNGQR_COMPLEX_TYPE tau[1] = {UNGQR_COMPLEX_ZERO};
    UNGQR_COMPLEX_TYPE work[1] = {UNGQR_COMPLEX_ZERO};

    TEST_CASE(UNGQR_LABEL ": 1x1 result is unitary after geqrf");
    GEQRF_CALL(&m, &n, a, &lda, tau, work, &geqrf_lwork, &geqrf_info);
    ASSERT_EQ_INT(geqrf_info, 0, UNGQR_LABEL " geqrf setup info");

    UNGQR_CALL(&m, &n, &k, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, UNGQR_LABEL " ungqr info");

    UNGQR_REAL_TYPE magnitude = UNGQR_CABS(a[0]);
    UNGQR_ASSERT_REAL_EQ(magnitude * magnitude, UNGQR_REAL_FROM_DOUBLE(1.0), UNGQR_LABEL " unit magnitude");
}

static void UNGQR_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(UNGQR_LABEL " basic");
    UNGQR_TEST_INVALID_M();
    UNGQR_TEST_INVALID_N();
    UNGQR_TEST_INVALID_K();
    UNGQR_TEST_INVALID_LDA();
    UNGQR_TEST_INVALID_LWORK();
    UNGQR_TEST_WORK_QUERY();
    UNGQR_TEST_QUICK_RETURN();
    UNGQR_TEST_K_ZERO_IDENTITY();
    UNGQR_TEST_ONE_BY_ONE_UNITARY();
}
