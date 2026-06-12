#if defined(PGBTRS_LABEL) && defined(PGBTRS_SCALAR_TYPE) && defined(PGBTRS_CALL) && defined(PGBTRS_TWO) && defined(PGBTRS_FOUR) && defined(PGBTRS_EIGHT) && defined(PGBTRS_SENTINEL) && defined(PGBTRS_ASSERT_EQ)

static void PGBTRS_TEST_INVALID_TRANS(void) {
    char trans = 'X';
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
    int ipiv[1] = {1};
    PGBTRS_SCALAR_TYPE ab[1] = {PGBTRS_FOUR};
    PGBTRS_SCALAR_TYPE b[1] = {PGBTRS_EIGHT};

    TEST_CASE(PGBTRS_LABEL ": invalid trans sets info=-1");
    PGBTRS_CALL(&trans, &n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
    ASSERT_EQ_INT(info, -1, PGBTRS_LABEL " invalid trans info");
}

static void PGBTRS_TEST_ZERO_SIZE(void) {
    char trans = 'N';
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
    PGBTRS_SCALAR_TYPE ab[1] = {PGBTRS_SENTINEL};
    PGBTRS_SCALAR_TYPE b[1] = {PGBTRS_SENTINEL};

    TEST_CASE(PGBTRS_LABEL ": n=0 quick return leaves buffers unchanged");
    PGBTRS_CALL(&trans, &n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
    ASSERT_EQ_INT(info, 0, PGBTRS_LABEL " n=0 info");
    ASSERT_EQ_INT(ipiv[0], 77, PGBTRS_LABEL " n=0 pivot unchanged");
    PGBTRS_ASSERT_EQ(ab[0], PGBTRS_SENTINEL, PGBTRS_LABEL " n=0 ab unchanged");
    PGBTRS_ASSERT_EQ(b[0], PGBTRS_SENTINEL, PGBTRS_LABEL " n=0 b unchanged");
}

static void PGBTRS_TEST_EXACT_1X1_SOLVE(void) {
    char trans = 'N';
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
    int ipiv[1] = {1};
    PGBTRS_SCALAR_TYPE ab[1] = {PGBTRS_FOUR};
    PGBTRS_SCALAR_TYPE b[1] = {PGBTRS_EIGHT};

    TEST_CASE(PGBTRS_LABEL ": exact 1x1 band solve");
    PGBTRS_CALL(&trans, &n, &kl, &ku, &nrhs, ab, &iab, &jab, descab, ipiv, b, &ib, &jb, descb, &info);
    ASSERT_EQ_INT(info, 0, PGBTRS_LABEL " 1x1 info");
    PGBTRS_ASSERT_EQ(b[0], PGBTRS_TWO, PGBTRS_LABEL " 1x1 solution");
}

static void PGBTRS_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGBTRS_LABEL " basic");
    PGBTRS_TEST_INVALID_TRANS();
    PGBTRS_TEST_ZERO_SIZE();
    PGBTRS_TEST_EXACT_1X1_SOLVE();
}

#endif
