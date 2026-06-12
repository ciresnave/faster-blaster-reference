#ifndef ORMQR_LABEL
#error "ORMQR_LABEL must be defined before including ormqr_real_test_template.h"
#endif

#ifndef ORMQR_SCALAR_TYPE
#error "ORMQR_SCALAR_TYPE must be defined before including ormqr_real_test_template.h"
#endif

#ifndef ORMQR_CALL
#error "ORMQR_CALL must be defined before including ormqr_real_test_template.h"
#endif

#ifndef GEQRF_CALL
#error "GEQRF_CALL must be defined before including ormqr_real_test_template.h"
#endif

#ifndef ORMQR_ZERO
#error "ORMQR_ZERO must be defined before including ormqr_real_test_template.h"
#endif

#ifndef ORMQR_ONE
#error "ORMQR_ONE must be defined before including ormqr_real_test_template.h"
#endif

#ifndef ORMQR_SENTINEL
#error "ORMQR_SENTINEL must be defined before including ormqr_real_test_template.h"
#endif

#ifndef ORMQR_ASSERT_EQ
#error "ORMQR_ASSERT_EQ must be defined before including ormqr_real_test_template.h"
#endif

static void ORMQR_TEST_INVALID_SIDE(void) {
    char side = '?';
    char trans = 'N';
    int m = 1;
    int n = 1;
    int k = 0;
    int lda = 1;
    int ldc = 1;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid side sets info=-1");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -1, ORMQR_LABEL " invalid side info");
}

static void ORMQR_TEST_INVALID_TRANS(void) {
    char side = 'L';
    char trans = '?';
    int m = 1;
    int n = 1;
    int k = 0;
    int lda = 1;
    int ldc = 1;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid trans sets info=-2");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -2, ORMQR_LABEL " invalid trans info");
}

static void ORMQR_TEST_INVALID_M(void) {
    char side = 'L';
    char trans = 'N';
    int m = -1;
    int n = 1;
    int k = 0;
    int lda = 1;
    int ldc = 1;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid m sets info=-3");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -3, ORMQR_LABEL " invalid m info");
}

static void ORMQR_TEST_INVALID_N(void) {
    char side = 'L';
    char trans = 'N';
    int m = 1;
    int n = -1;
    int k = 0;
    int lda = 1;
    int ldc = 1;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid n sets info=-4");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -4, ORMQR_LABEL " invalid n info");
}

static void ORMQR_TEST_INVALID_K(void) {
    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 1;
    int k = 3;
    int lda = 2;
    int ldc = 2;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[4] = {ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[2] = {ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[2] = {ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid k sets info=-5");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -5, ORMQR_LABEL " invalid k info");
}

static void ORMQR_TEST_INVALID_LDA(void) {
    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 1;
    int k = 1;
    int lda = 1;
    int ldc = 2;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[2] = {ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[2] = {ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid lda sets info=-7");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -7, ORMQR_LABEL " invalid lda info");
}

static void ORMQR_TEST_INVALID_LDC(void) {
    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 1;
    int k = 1;
    int lda = 2;
    int ldc = 1;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[4] = {ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[2] = {ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid ldc sets info=-10");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -10, ORMQR_LABEL " invalid ldc info");
}

static void ORMQR_TEST_INVALID_LWORK(void) {
    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int k = 0;
    int lda = 2;
    int ldc = 2;
    int lwork = 1;
    int info = 123;
    ORMQR_SCALAR_TYPE a[4] = {ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[4] = {ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": invalid lwork sets info=-12");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, -12, ORMQR_LABEL " invalid lwork info");
}

static void ORMQR_TEST_WORK_QUERY(void) {
    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 3;
    int k = 0;
    int lda = 2;
    int ldc = 2;
    int lwork = -1;
    int info = -77;
    ORMQR_SCALAR_TYPE a[6] = {
        ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO,
        ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO
    };
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[6] = {
        ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO,
        ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO
    };
    ORMQR_SCALAR_TYPE work[1] = {ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": workspace query returns required size");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORMQR_LABEL " workspace query info");
    ORMQR_ASSERT_EQ(work[0], (ORMQR_SCALAR_TYPE)3.0, ORMQR_LABEL " workspace query size");
}

static void ORMQR_TEST_K_ZERO_PRESERVES_C(void) {
    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int k = 0;
    int lda = 2;
    int ldc = 2;
    int lwork = 2;
    int info = -77;
    ORMQR_SCALAR_TYPE a[4] = {ORMQR_SENTINEL, ORMQR_SENTINEL, ORMQR_SENTINEL, ORMQR_SENTINEL};
    ORMQR_SCALAR_TYPE tau[1] = {ORMQR_SENTINEL};
    ORMQR_SCALAR_TYPE c[4] = {
        ORMQR_SENTINEL,
        (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + ORMQR_ONE),
        (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + (ORMQR_SCALAR_TYPE)2.0),
        (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + (ORMQR_SCALAR_TYPE)3.0)
    };
    ORMQR_SCALAR_TYPE expected_c[4] = {
        ORMQR_SENTINEL,
        (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + ORMQR_ONE),
        (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + (ORMQR_SCALAR_TYPE)2.0),
        (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + (ORMQR_SCALAR_TYPE)3.0)
    };
    ORMQR_SCALAR_TYPE work[2] = {ORMQR_SENTINEL, (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + ORMQR_ONE)};
    ORMQR_SCALAR_TYPE expected_work[2] = {ORMQR_SENTINEL, (ORMQR_SCALAR_TYPE)(ORMQR_SENTINEL + ORMQR_ONE)};

    TEST_CASE(ORMQR_LABEL ": k=0 quick return preserves C and work");
    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORMQR_LABEL " k=0 info");
    for (int index = 0; index < 4; ++index) {
        ORMQR_ASSERT_EQ(c[index], expected_c[index], ORMQR_LABEL " k=0 C entry");
    }
    ORMQR_ASSERT_EQ(work[0], expected_work[0], ORMQR_LABEL " k=0 work[0]");
    ORMQR_ASSERT_EQ(work[1], expected_work[1], ORMQR_LABEL " k=0 work[1]");
}

static void ORMQR_TEST_LEFT_APPLIES_Q_TO_IDENTITY(void) {
    char side = 'L';
    char trans = 'N';
    int m = 2;
    int n = 2;
    int k = 2;
    int lda = 2;
    int ldc = 2;
    int geqrf_lwork = 4;
    int lwork = 4;
    int geqrf_info = -77;
    int info = -77;
    ORMQR_SCALAR_TYPE a[4] = {
        ORMQR_ONE,
        (ORMQR_SCALAR_TYPE)3.0,
        (ORMQR_SCALAR_TYPE)2.0,
        (ORMQR_SCALAR_TYPE)4.0
    };
    ORMQR_SCALAR_TYPE tau[2] = {ORMQR_ZERO, ORMQR_ZERO};
    ORMQR_SCALAR_TYPE c[4] = {ORMQR_ONE, ORMQR_ZERO, ORMQR_ZERO, ORMQR_ONE};
    ORMQR_SCALAR_TYPE work[4] = {ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO, ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": left/no-trans applies orthogonal Q to identity");
    GEQRF_CALL(&m, &n, a, &lda, tau, work, &geqrf_lwork, &geqrf_info);
    ASSERT_EQ_INT(geqrf_info, 0, ORMQR_LABEL " geqrf setup info");

    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORMQR_LABEL " ormqr info");

    ORMQR_SCALAR_TYPE col1_sq = c[0] * c[0] + c[1] * c[1];
    ORMQR_SCALAR_TYPE col2_sq = c[2] * c[2] + c[3] * c[3];
    ORMQR_SCALAR_TYPE dot_12 = c[0] * c[2] + c[1] * c[3];
    ORMQR_ASSERT_EQ(col1_sq, ORMQR_ONE, ORMQR_LABEL " col1 norm");
    ORMQR_ASSERT_EQ(col2_sq, ORMQR_ONE, ORMQR_LABEL " col2 norm");
    ORMQR_ASSERT_EQ(dot_12, ORMQR_ZERO, ORMQR_LABEL " col dot");
}

static void ORMQR_TEST_LEFT_NO_TRANS_RESPECTS_MULTI_REFLECTOR_ORDER(void) {
    char side = 'L';
    char trans = 'N';
    int m = 3;
    int n = 2;
    int k = 2;
    int lda = 3;
    int ldc = 3;
    int lwork = 2;
    int info = -77;
    ORMQR_SCALAR_TYPE a[6] = {
        ORMQR_ZERO, (ORMQR_SCALAR_TYPE)1.0, ORMQR_ZERO,
        ORMQR_ZERO, ORMQR_ZERO, (ORMQR_SCALAR_TYPE)2.0,
    };
    ORMQR_SCALAR_TYPE tau[2] = {(ORMQR_SCALAR_TYPE)1.0, (ORMQR_SCALAR_TYPE)0.4};
    ORMQR_SCALAR_TYPE c[6] = {
        (ORMQR_SCALAR_TYPE)1.0, (ORMQR_SCALAR_TYPE)3.0, (ORMQR_SCALAR_TYPE)5.0,
        (ORMQR_SCALAR_TYPE)2.0, (ORMQR_SCALAR_TYPE)4.0, (ORMQR_SCALAR_TYPE)6.0,
    };
    ORMQR_SCALAR_TYPE expected[6] = {
        (ORMQR_SCALAR_TYPE)1.0, (ORMQR_SCALAR_TYPE)3.0, (ORMQR_SCALAR_TYPE)5.0,
        (ORMQR_SCALAR_TYPE)2.0, (ORMQR_SCALAR_TYPE)4.0, (ORMQR_SCALAR_TYPE)6.0,
    };
    ORMQR_SCALAR_TYPE work[2] = {ORMQR_ZERO, ORMQR_ZERO};

    TEST_CASE(ORMQR_LABEL ": left/no-trans applies multiple reflectors in LAPACK order");

    for (int column = 0; column < n; ++column) {
        ORMQR_SCALAR_TYPE projection = (expected[1 + column * ldc] + (ORMQR_SCALAR_TYPE)2.0 * expected[2 + column * ldc]) * tau[1];

        expected[1 + column * ldc] -= projection;
        expected[2 + column * ldc] -= projection * (ORMQR_SCALAR_TYPE)2.0;
    }

    for (int column = 0; column < n; ++column) {
        ORMQR_SCALAR_TYPE projection = (expected[0 + column * ldc] + expected[1 + column * ldc]) * tau[0];

        expected[0 + column * ldc] -= projection;
        expected[1 + column * ldc] -= projection;
    }

    ORMQR_CALL(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORMQR_LABEL " multi-reflector info");
    for (int index = 0; index < 6; ++index) {
        ORMQR_ASSERT_EQ(c[index], expected[index], ORMQR_LABEL " multi-reflector entry");
    }
}

static void ORMQR_RUN_REAL_TESTS(void) {
    TEST_SUITE(ORMQR_LABEL " basic");
    ORMQR_TEST_INVALID_SIDE();
    ORMQR_TEST_INVALID_TRANS();
    ORMQR_TEST_INVALID_M();
    ORMQR_TEST_INVALID_N();
    ORMQR_TEST_INVALID_K();
    ORMQR_TEST_INVALID_LDA();
    ORMQR_TEST_INVALID_LDC();
    ORMQR_TEST_INVALID_LWORK();
    ORMQR_TEST_WORK_QUERY();
    ORMQR_TEST_K_ZERO_PRESERVES_C();
    ORMQR_TEST_LEFT_APPLIES_Q_TO_IDENTITY();
    ORMQR_TEST_LEFT_NO_TRANS_RESPECTS_MULTI_REFLECTOR_ORDER();
}
