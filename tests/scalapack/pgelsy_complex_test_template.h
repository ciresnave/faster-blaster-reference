#if defined(PGELSY_LABEL) && defined(PGELSY_TYPE) && defined(PGELSY_REAL_TYPE) && defined(PGELSY_CALL) && defined(PGELSY_VALUE) && defined(PGELSY_QUERY_VALUE) && defined(PGELSY_ASSERT_VALUE_EQ)

static void PGELSY_TEST_INVALID_M(void) {
    int m = -1;
    int n = 1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int jpvt[1] = {0};
    PGELSY_TYPE a[1] = {0};
    PGELSY_TYPE b[1] = {0};
    PGELSY_TYPE work[16] = {0};
    PGELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    PGELSY_REAL_TYPE rcond = (PGELSY_REAL_TYPE)-1;
    int lwork = 16;
    int info = 123;

    TEST_CASE(PGELSY_LABEL ": negative m is rejected");
    PGELSY_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, -1, PGELSY_LABEL " invalid m info");
}

static void PGELSY_TEST_INVALID_N(void) {
    int m = 1;
    int n = -1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int jpvt[1] = {0};
    PGELSY_TYPE a[1] = {0};
    PGELSY_TYPE b[1] = {0};
    PGELSY_TYPE work[16] = {0};
    PGELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    PGELSY_REAL_TYPE rcond = (PGELSY_REAL_TYPE)-1;
    int lwork = 16;
    int info = 123;

    TEST_CASE(PGELSY_LABEL ": negative n is rejected");
    PGELSY_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, -2, PGELSY_LABEL " invalid n info");
}

static void PGELSY_TEST_INVALID_LWORK(void) {
    int m = 1;
    int n = 1;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int jpvt[1] = {0};
    PGELSY_TYPE a[1] = {0};
    PGELSY_TYPE b[1] = {0};
    PGELSY_TYPE work[1] = {0};
    PGELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    PGELSY_REAL_TYPE rcond = (PGELSY_REAL_TYPE)-1;
    int lwork = 0;
    int info = 123;

    TEST_CASE(PGELSY_LABEL ": short lwork is rejected");
    PGELSY_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, -12, PGELSY_LABEL " invalid lwork info");
}

static void PGELSY_TEST_WORKSPACE_QUERY(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int jpvt[2] = {0, 0};
    PGELSY_TYPE a[4] = {0};
    PGELSY_TYPE b[2] = {0};
    PGELSY_TYPE work[1] = {0};
    PGELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    PGELSY_REAL_TYPE rcond = (PGELSY_REAL_TYPE)-1;
    int lwork = -1;
    int info = 123;

    TEST_CASE(PGELSY_LABEL ": workspace query reports positive sizes");
    PGELSY_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, 0, PGELSY_LABEL " workspace query info");
    ASSERT_TRUE(PGELSY_QUERY_VALUE(work) > (PGELSY_REAL_TYPE)0, PGELSY_LABEL " workspace query size");
}

static void PGELSY_TEST_ZERO_SIZE(void) {
    int m = 0;
    int n = 0;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int jpvt[1] = {0};
    PGELSY_TYPE a[1] = {0};
    PGELSY_TYPE b[1] = {PGELSY_VALUE(7.0, 0.0)};
    PGELSY_TYPE work[1] = {0};
    PGELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    PGELSY_REAL_TYPE rcond = (PGELSY_REAL_TYPE)-1;
    int lwork = 1;
    int info = 123;

    TEST_CASE(PGELSY_LABEL ": zero-size quick return preserves B");
    PGELSY_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, 0, PGELSY_LABEL " zero-size info");
    ASSERT_EQ_INT(rank, 0, PGELSY_LABEL " zero-size rank");
    PGELSY_ASSERT_VALUE_EQ(b[0], PGELSY_VALUE(7.0, 0.0), 1e-6);
}

static void PGELSY_TEST_EXACT_SOLVE(void) {
    int m = 2;
    int n = 2;
    int nrhs = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int jpvt[2] = {0, 0};
    PGELSY_TYPE a[4] = {
        PGELSY_VALUE(2.0, 0.0), PGELSY_VALUE(0.0, 0.0),
        PGELSY_VALUE(0.0, 0.0), PGELSY_VALUE(3.0, 0.0)
    };
    PGELSY_TYPE b[2] = {PGELSY_VALUE(2.0, 0.0), PGELSY_VALUE(1.5, 0.0)};
    PGELSY_TYPE work[64] = {0};
    PGELSY_REAL_TYPE rwork[16] = {0};
    int rank = -1;
    PGELSY_REAL_TYPE rcond = (PGELSY_REAL_TYPE)-1;
    int lwork = 64;
    int info = 123;

    TEST_CASE(PGELSY_LABEL ": exact 2x2 solve reports rank");
    PGELSY_CALL(&m, &n, &nrhs, a, &ia, &ja, desca, b, &ib, &jb, descb, jpvt, &rcond, &rank, work, &lwork, rwork,
                &info);
    ASSERT_EQ_INT(info, 0, PGELSY_LABEL " exact solve info");
    ASSERT_EQ_INT(rank, 2, PGELSY_LABEL " exact solve rank");
    PGELSY_ASSERT_VALUE_EQ(b[0], PGELSY_VALUE(1.0, 0.0), 1e-4);
    PGELSY_ASSERT_VALUE_EQ(b[1], PGELSY_VALUE(0.5, 0.0), 1e-4);
}

static void PGELSY_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGELSY_LABEL " basic");
    PGELSY_TEST_INVALID_M();
    PGELSY_TEST_INVALID_N();
    PGELSY_TEST_INVALID_LWORK();
    PGELSY_TEST_WORKSPACE_QUERY();
    PGELSY_TEST_ZERO_SIZE();
    PGELSY_TEST_EXACT_SOLVE();
}

#endif
