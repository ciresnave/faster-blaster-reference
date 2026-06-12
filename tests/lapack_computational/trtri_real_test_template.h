#if defined(TRTRI_LABEL) && defined(TRTRI_SCALAR_TYPE) && defined(TRTRI_CALL) && defined(TRTRI_ZERO) && defined(TRTRI_ONE) && defined(TRTRI_HALF) && defined(TRTRI_TWO) && defined(TRTRI_THREE) && defined(TRTRI_FOUR) && defined(TRTRI_ASSERT_EQ)

static void TRTRI_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = 123;
    TRTRI_SCALAR_TYPE a[1] = {TRTRI_TWO};

    TEST_CASE(TRTRI_LABEL ": invalid uplo sets info=-1");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -1, TRTRI_LABEL " invalid uplo info");
}

static void TRTRI_TEST_INVALID_DIAG(void) {
    char uplo = 'U';
    char diag = 'X';
    int n = 1;
    int lda = 1;
    int info = 123;
    TRTRI_SCALAR_TYPE a[1] = {TRTRI_TWO};

    TEST_CASE(TRTRI_LABEL ": invalid diag sets info=-2");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -2, TRTRI_LABEL " invalid diag info");
}

static void TRTRI_TEST_INVALID_N(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = -1;
    int lda = 1;
    int info = 123;
    TRTRI_SCALAR_TYPE a[1] = {TRTRI_TWO};

    TEST_CASE(TRTRI_LABEL ": invalid n sets info=-3");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -3, TRTRI_LABEL " invalid n info");
}

static void TRTRI_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int lda = 1;
    int info = 123;
    TRTRI_SCALAR_TYPE a[2] = {TRTRI_TWO, TRTRI_ONE};

    TEST_CASE(TRTRI_LABEL ": invalid lda sets info=-5");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -5, TRTRI_LABEL " invalid lda info");
}

static void TRTRI_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int lda = 1;
    int info = -77;
    TRTRI_SCALAR_TYPE a[1] = {TRTRI_TWO};

    TEST_CASE(TRTRI_LABEL ": n=0 quick return leaves info=0");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " n=0 info");
}

static void TRTRI_TEST_SINGULAR_DIAGONAL(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = -77;
    TRTRI_SCALAR_TYPE a[1] = {TRTRI_ZERO};

    TEST_CASE(TRTRI_LABEL ": singular diagonal reports info=1");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 1, TRTRI_LABEL " singular info");
}

static void TRTRI_TEST_EXACT_ONE_BY_ONE(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 1;
    int lda = 1;
    int info = -77;
    TRTRI_SCALAR_TYPE a[1] = {TRTRI_TWO};

    TEST_CASE(TRTRI_LABEL ": exact 1x1 triangular inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " 1x1 info");
    TRTRI_ASSERT_EQ(a[0], TRTRI_HALF, TRTRI_LABEL " 1x1 inverse");
}

static void TRTRI_TEST_EXACT_UPPER_TWO_BY_TWO(void) {
    char uplo = 'U';
    char diag = 'N';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_SCALAR_TYPE a[4] = {
        TRTRI_TWO, TRTRI_ZERO,
        TRTRI_ONE, TRTRI_FOUR,
    };

    TEST_CASE(TRTRI_LABEL ": exact upper 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " upper 2x2 info");
    TRTRI_ASSERT_EQ(a[0], TRTRI_HALF, TRTRI_LABEL " upper 2x2 a00");
    TRTRI_ASSERT_EQ(a[1], TRTRI_ZERO, TRTRI_LABEL " upper 2x2 a10");
    TRTRI_ASSERT_EQ(a[2], -TRTRI_ONE / (TRTRI_TWO * TRTRI_FOUR), TRTRI_LABEL " upper 2x2 a01");
    TRTRI_ASSERT_EQ(a[3], TRTRI_ONE / TRTRI_FOUR, TRTRI_LABEL " upper 2x2 a11");
}

static void TRTRI_TEST_EXACT_UPPER_UNIT_TWO_BY_TWO(void) {
    char uplo = 'U';
    char diag = 'U';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_SCALAR_TYPE a[4] = {
        TRTRI_ONE, TRTRI_ZERO,
        TRTRI_THREE, TRTRI_ONE,
    };

    TEST_CASE(TRTRI_LABEL ": exact upper unit 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " upper unit 2x2 info");
    TRTRI_ASSERT_EQ(a[0], TRTRI_ONE, TRTRI_LABEL " upper unit 2x2 a00");
    TRTRI_ASSERT_EQ(a[1], TRTRI_ZERO, TRTRI_LABEL " upper unit 2x2 a10");
    TRTRI_ASSERT_EQ(a[2], -TRTRI_THREE, TRTRI_LABEL " upper unit 2x2 a01");
    TRTRI_ASSERT_EQ(a[3], TRTRI_ONE, TRTRI_LABEL " upper unit 2x2 a11");
}

static void TRTRI_TEST_EXACT_LOWER_TWO_BY_TWO(void) {
    char uplo = 'L';
    char diag = 'N';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_SCALAR_TYPE a[4] = {
        TRTRI_TWO, TRTRI_ONE,
        TRTRI_ZERO, TRTRI_FOUR,
    };

    TEST_CASE(TRTRI_LABEL ": exact lower non-unit 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " lower 2x2 info");
    TRTRI_ASSERT_EQ(a[0], TRTRI_HALF, TRTRI_LABEL " lower 2x2 a00");
    TRTRI_ASSERT_EQ(a[1], -TRTRI_ONE / (TRTRI_TWO * TRTRI_FOUR), TRTRI_LABEL " lower 2x2 a10");
    TRTRI_ASSERT_EQ(a[2], TRTRI_ZERO, TRTRI_LABEL " lower 2x2 a01");
    TRTRI_ASSERT_EQ(a[3], TRTRI_ONE / TRTRI_FOUR, TRTRI_LABEL " lower 2x2 a11");
}

static void TRTRI_TEST_EXACT_LOWER_UNIT_TWO_BY_TWO(void) {
    char uplo = 'L';
    char diag = 'U';
    int n = 2;
    int lda = 2;
    int info = -77;
    TRTRI_SCALAR_TYPE a[4] = {
        TRTRI_ONE, TRTRI_THREE,
        TRTRI_ZERO, TRTRI_ONE,
    };

    TEST_CASE(TRTRI_LABEL ": exact lower unit 2x2 inverse");
    TRTRI_CALL(&uplo, &diag, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, TRTRI_LABEL " lower unit 2x2 info");
    TRTRI_ASSERT_EQ(a[0], TRTRI_ONE, TRTRI_LABEL " lower unit 2x2 a00");
    TRTRI_ASSERT_EQ(a[1], -TRTRI_THREE, TRTRI_LABEL " lower unit 2x2 a10");
    TRTRI_ASSERT_EQ(a[2], TRTRI_ZERO, TRTRI_LABEL " lower unit 2x2 a01");
    TRTRI_ASSERT_EQ(a[3], TRTRI_ONE, TRTRI_LABEL " lower unit 2x2 a11");
}

static void TRTRI_RUN_REAL_TESTS(void) {
    TEST_SUITE(TRTRI_LABEL " basic");
    TRTRI_TEST_INVALID_UPLO();
    TRTRI_TEST_INVALID_DIAG();
    TRTRI_TEST_INVALID_N();
    TRTRI_TEST_INVALID_LDA();
    TRTRI_TEST_ZERO_SIZE();
    TRTRI_TEST_SINGULAR_DIAGONAL();
    TRTRI_TEST_EXACT_ONE_BY_ONE();
    TRTRI_TEST_EXACT_UPPER_TWO_BY_TWO();
    TRTRI_TEST_EXACT_UPPER_UNIT_TWO_BY_TWO();
    TRTRI_TEST_EXACT_LOWER_TWO_BY_TWO();
    TRTRI_TEST_EXACT_LOWER_UNIT_TWO_BY_TWO();
}

#endif