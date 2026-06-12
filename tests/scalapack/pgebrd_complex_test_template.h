#if defined(PGEBRD_LABEL) && defined(PGEBRD_REAL_TYPE) && defined(PGEBRD_SCALAR_TYPE) && defined(PGEBRD_CALL) && defined(PGEBRD_MAKE) && defined(PGEBRD_ASSERT_EQ) && defined(PGEBRD_ASSERT_REAL_EQ)

static void PGEBRD_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = 123;
    PGEBRD_REAL_TYPE d[1] = {0};
    PGEBRD_REAL_TYPE e[1] = {0};
    PGEBRD_SCALAR_TYPE a[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE tauq[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE taup[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE work[1] = {PGEBRD_MAKE(0.0, 0.0)};

    TEST_CASE(PGEBRD_LABEL ": invalid m sets info=-1");
    PGEBRD_CALL(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
    ASSERT_EQ_INT(info, -1, PGEBRD_LABEL " invalid m info");
}

static void PGEBRD_TEST_INVALID_N(void) {
    int m = 1;
    int n = -1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = 123;
    PGEBRD_REAL_TYPE d[1] = {0};
    PGEBRD_REAL_TYPE e[1] = {0};
    PGEBRD_SCALAR_TYPE a[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE tauq[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE taup[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE work[1] = {PGEBRD_MAKE(0.0, 0.0)};

    TEST_CASE(PGEBRD_LABEL ": invalid n sets info=-2");
    PGEBRD_CALL(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
    ASSERT_EQ_INT(info, -2, PGEBRD_LABEL " invalid n info");
}

static void PGEBRD_TEST_INVALID_LWORK(void) {
    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 0;
    int info = 123;
    PGEBRD_REAL_TYPE d[1] = {0};
    PGEBRD_REAL_TYPE e[1] = {0};
    PGEBRD_SCALAR_TYPE a[1] = {PGEBRD_MAKE(1.0, 0.0)};
    PGEBRD_SCALAR_TYPE tauq[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE taup[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE work[1] = {PGEBRD_MAKE(0.0, 0.0)};

    TEST_CASE(PGEBRD_LABEL ": invalid lwork sets info=-10");
    PGEBRD_CALL(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
    ASSERT_EQ_INT(info, -10, PGEBRD_LABEL " invalid lwork info");
}

static void PGEBRD_TEST_WORKSPACE_QUERY(void) {
    int m = 3;
    int n = 2;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = -1;
    int info = 123;
    PGEBRD_REAL_TYPE d[2] = {0, 0};
    PGEBRD_REAL_TYPE e[2] = {0, 0};
    PGEBRD_SCALAR_TYPE a[6] = {
        PGEBRD_MAKE(0.0, 0.0), PGEBRD_MAKE(0.0, 0.0), PGEBRD_MAKE(0.0, 0.0),
        PGEBRD_MAKE(0.0, 0.0), PGEBRD_MAKE(0.0, 0.0), PGEBRD_MAKE(0.0, 0.0),
    };
    PGEBRD_SCALAR_TYPE tauq[2] = {PGEBRD_MAKE(0.0, 0.0), PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE taup[2] = {PGEBRD_MAKE(0.0, 0.0), PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE work[1] = {PGEBRD_MAKE(-1.0, 3.0)};

    TEST_CASE(PGEBRD_LABEL ": workspace query reports positive size");
    PGEBRD_CALL(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, PGEBRD_LABEL " workspace query info");
    PGEBRD_ASSERT_REAL_EQ(PGEBRD_WORK_REAL(work[0]), 1.0, PGEBRD_LABEL " workspace query size");
    PGEBRD_ASSERT_REAL_EQ(PGEBRD_WORK_IMAG(work[0]), 0.0, PGEBRD_LABEL " workspace query imag");
}

static void PGEBRD_TEST_ZERO_M_QUICK_RETURN(void) {
    int m = 0;
    int n = 2;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = 123;
    PGEBRD_SCALAR_TYPE a[1] = {PGEBRD_MAKE(1.0, -2.0)};
    PGEBRD_REAL_TYPE d[1] = {PGEBRD_NEG_ZERO};
    PGEBRD_REAL_TYPE e[1] = {INFINITY};
    PGEBRD_SCALAR_TYPE tauq[1] = {PGEBRD_MAKE(-3.0, 4.0)};
    PGEBRD_SCALAR_TYPE taup[1] = {PGEBRD_MAKE(5.0, -6.0)};
    PGEBRD_SCALAR_TYPE work[1] = {PGEBRD_MAKE(7.0, 8.0)};
    const PGEBRD_SCALAR_TYPE expected_a[1] = {PGEBRD_MAKE(1.0, -2.0)};
    const PGEBRD_REAL_TYPE expected_d[1] = {PGEBRD_NEG_ZERO};
    const PGEBRD_REAL_TYPE expected_e[1] = {INFINITY};
    const PGEBRD_SCALAR_TYPE expected_tauq[1] = {PGEBRD_MAKE(-3.0, 4.0)};
    const PGEBRD_SCALAR_TYPE expected_taup[1] = {PGEBRD_MAKE(5.0, -6.0)};
    const PGEBRD_SCALAR_TYPE expected_work[1] = {PGEBRD_MAKE(7.0, 8.0)};

    TEST_CASE(PGEBRD_LABEL ": m=0 quick return preserves guards");
    PGEBRD_CALL(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, PGEBRD_LABEL " m=0 info");
    ASSERT_TRUE(PGEBRD_COMPARE_ARRAY(a, expected_a, 1), PGEBRD_LABEL " preserves a");
    ASSERT_TRUE(PGEBRD_COMPARE_REAL_ARRAY(d, expected_d, 1), PGEBRD_LABEL " preserves d");
    ASSERT_TRUE(PGEBRD_COMPARE_REAL_ARRAY(e, expected_e, 1), PGEBRD_LABEL " preserves e");
    ASSERT_TRUE(PGEBRD_COMPARE_ARRAY(tauq, expected_tauq, 1), PGEBRD_LABEL " preserves tauq");
    ASSERT_TRUE(PGEBRD_COMPARE_ARRAY(taup, expected_taup, 1), PGEBRD_LABEL " preserves taup");
    ASSERT_TRUE(PGEBRD_COMPARE_ARRAY(work, expected_work, 1), PGEBRD_LABEL " preserves work");
}

static void PGEBRD_TEST_EXACT_1X1(void) {
    int m = 1;
    int n = 1;
    int ia = 1;
    int ja = 1;
    int desca[9] = {0};
    int lwork = 1;
    int info = 123;
    PGEBRD_SCALAR_TYPE a[1] = {PGEBRD_MAKE(-3.0, 0.0)};
    PGEBRD_REAL_TYPE d[1] = {0};
    PGEBRD_REAL_TYPE e[1] = {7.0};
    PGEBRD_SCALAR_TYPE tauq[1] = {PGEBRD_MAKE(0.0, 0.0)};
    PGEBRD_SCALAR_TYPE taup[1] = {PGEBRD_MAKE(5.0, -6.0)};
    PGEBRD_SCALAR_TYPE work[1] = {PGEBRD_MAKE(7.0, 8.0)};

    TEST_CASE(PGEBRD_LABEL ": exact 1x1 bidiagonal reduction");
    PGEBRD_CALL(&m, &n, a, &ia, &ja, desca, d, e, tauq, taup, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, PGEBRD_LABEL " 1x1 info");
    PGEBRD_ASSERT_REAL_EQ(d[0], 3.0, PGEBRD_LABEL " 1x1 d");
    PGEBRD_ASSERT_EQ(a[0], PGEBRD_MAKE(3.0, 0.0), PGEBRD_LABEL " 1x1 a");
    PGEBRD_ASSERT_EQ(tauq[0], PGEBRD_MAKE(2.0, 0.0), PGEBRD_LABEL " 1x1 tauq");
    PGEBRD_ASSERT_EQ(taup[0], PGEBRD_MAKE(0.0, 0.0), PGEBRD_LABEL " 1x1 taup");
    PGEBRD_ASSERT_REAL_EQ(e[0], 7.0, PGEBRD_LABEL " 1x1 e unchanged");
}

static void PGEBRD_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGEBRD_LABEL " basic");
    PGEBRD_TEST_INVALID_M();
    PGEBRD_TEST_INVALID_N();
    PGEBRD_TEST_INVALID_LWORK();
    PGEBRD_TEST_WORKSPACE_QUERY();
    PGEBRD_TEST_ZERO_M_QUICK_RETURN();
    PGEBRD_TEST_EXACT_1X1();
}

#endif
