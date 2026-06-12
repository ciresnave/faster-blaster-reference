#if defined(PGBSV_LABEL) && defined(PGBSV_SCALAR_TYPE) && defined(PGBSV_CALL) && defined(PGBSV_ZERO) && defined(PGBSV_TWO) && defined(PGBSV_FOUR) && defined(PGBSV_EIGHT) && defined(PGBSV_SENTINEL) && defined(PGBSV_ASSERT_EQ)

static void PGBSV_TEST_INVALID_N(void) {
    int n = -1;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int iab = 1;
    int jab = 1;
    int ib = 1;
    int jb = 1;
    int descab[9] = {0};
    int descb[9] = {0};
    int info = 123;
    int ipiv[1] = {77};
    PGBSV_SCALAR_TYPE ab[1] = {PGBSV_FOUR};
    PGBSV_SCALAR_TYPE b[1] = {PGBSV_EIGHT};

    TEST_CASE(PGBSV_LABEL ": invalid n sets info=-1");
    PGBSV_CALL(&n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
    ASSERT_EQ_INT(info, -1, PGBSV_LABEL " invalid n info");
}

static void PGBSV_TEST_ZERO_SIZE(void) {
    int n = 0;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int iab = 1;
    int jab = 1;
    int ib = 1;
    int jb = 1;
    int descab[9] = {0};
    int descb[9] = {0};
    int info = 123;
    int ipiv[1] = {77};
    PGBSV_SCALAR_TYPE ab[1] = {PGBSV_SENTINEL};
    PGBSV_SCALAR_TYPE b[1] = {PGBSV_SENTINEL};

    TEST_CASE(PGBSV_LABEL ": n=0 quick return leaves buffers unchanged");
    PGBSV_CALL(&n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
    ASSERT_EQ_INT(info, 0, PGBSV_LABEL " n=0 info");
    ASSERT_EQ_INT(ipiv[0], 77, PGBSV_LABEL " n=0 pivot unchanged");
    PGBSV_ASSERT_EQ(ab[0], PGBSV_SENTINEL, PGBSV_LABEL " n=0 ab unchanged");
    PGBSV_ASSERT_EQ(b[0], PGBSV_SENTINEL, PGBSV_LABEL " n=0 b unchanged");
}

static void PGBSV_TEST_EXACT_1X1_SOLVE(void) {
    int n = 1;
    int kl = 0;
    int ku = 0;
    int nrhs = 1;
    int iab = 1;
    int jab = 1;
    int ib = 1;
    int jb = 1;
    int descab[9] = {0};
    int descb[9] = {0};
    int info = 123;
    int ipiv[1] = {0};
    PGBSV_SCALAR_TYPE ab[1] = {PGBSV_FOUR};
    PGBSV_SCALAR_TYPE b[1] = {PGBSV_EIGHT};

    TEST_CASE(PGBSV_LABEL ": exact 1x1 band solve");
    PGBSV_CALL(&n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
    ASSERT_EQ_INT(info, 0, PGBSV_LABEL " 1x1 info");
    ASSERT_EQ_INT(ipiv[0], 1, PGBSV_LABEL " 1x1 pivot");
    PGBSV_ASSERT_EQ(b[0], PGBSV_TWO, PGBSV_LABEL " 1x1 solution");
}

static void PGBSV_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGBSV_LABEL " basic");
    PGBSV_TEST_INVALID_N();
    PGBSV_TEST_ZERO_SIZE();
    PGBSV_TEST_EXACT_1X1_SOLVE();
}

#endif
