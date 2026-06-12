#if defined(PGBTRF_LABEL) && defined(PGBTRF_SCALAR_TYPE) && defined(PGBTRF_CALL) && defined(PGBTRF_FOUR) && defined(PGBTRF_SENTINEL) && defined(PGBTRF_ASSERT_EQ)

static void PGBTRF_TEST_INVALID_N(void) {
    int n = -1;
    int kl = 0;
    int ku = 0;
    int iab = 1;
    int jab = 1;
    int descab[9] = {0};
    int info = 123;
    int ipiv[1] = {77};
    PGBTRF_SCALAR_TYPE ab[1] = {PGBTRF_FOUR};

    TEST_CASE(PGBTRF_LABEL ": invalid n sets info=-1");
    PGBTRF_CALL(&n, &kl, &ku, ab, &iab, &jab, descab, ipiv, &info);
    ASSERT_EQ_INT(info, -1, PGBTRF_LABEL " invalid n info");
}

static void PGBTRF_TEST_ZERO_SIZE(void) {
    int n = 0;
    int kl = 0;
    int ku = 0;
    int iab = 1;
    int jab = 1;
    int descab[9] = {0};
    int info = 123;
    int ipiv[1] = {77};
    PGBTRF_SCALAR_TYPE ab[1] = {PGBTRF_SENTINEL};

    TEST_CASE(PGBTRF_LABEL ": n=0 quick return leaves buffers unchanged");
    PGBTRF_CALL(&n, &kl, &ku, ab, &iab, &jab, descab, ipiv, &info);
    ASSERT_EQ_INT(info, 0, PGBTRF_LABEL " n=0 info");
    ASSERT_EQ_INT(ipiv[0], 77, PGBTRF_LABEL " n=0 pivot unchanged");
    PGBTRF_ASSERT_EQ(ab[0], PGBTRF_SENTINEL, PGBTRF_LABEL " n=0 ab unchanged");
}

static void PGBTRF_TEST_EXACT_1X1_FACTOR(void) {
    int n = 1;
    int kl = 0;
    int ku = 0;
    int iab = 1;
    int jab = 1;
    int descab[9] = {0};
    int info = 123;
    int ipiv[1] = {0};
    PGBTRF_SCALAR_TYPE ab[1] = {PGBTRF_FOUR};

    TEST_CASE(PGBTRF_LABEL ": exact 1x1 band LU factorization");
    PGBTRF_CALL(&n, &kl, &ku, ab, &iab, &jab, descab, ipiv, &info);
    ASSERT_EQ_INT(info, 0, PGBTRF_LABEL " 1x1 info");
    ASSERT_EQ_INT(ipiv[0], 1, PGBTRF_LABEL " 1x1 pivot");
    PGBTRF_ASSERT_EQ(ab[0], PGBTRF_FOUR, PGBTRF_LABEL " 1x1 factor");
}

static void PGBTRF_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGBTRF_LABEL " basic");
    PGBTRF_TEST_INVALID_N();
    PGBTRF_TEST_ZERO_SIZE();
    PGBTRF_TEST_EXACT_1X1_FACTOR();
}

#endif
