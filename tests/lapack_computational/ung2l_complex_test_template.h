#if defined(UNG2L_LABEL) && defined(UNG2L_MATRIX_TYPE) && defined(UNG2L_CALL) && defined(UNG2L_ZERO) && defined(UNG2L_ONE) && defined(UNG2L_I) && defined(UNG2L_NEG_I) && defined(UNG2L_SENTINEL) && defined(UNG2L_ASSERT_EQ)

static void UNG2L_TEST_INVALID_M(void) {
    int m = -1;
    int n = 0;
    int k = 0;
    int lda = 1;
    int info = 123;
    UNG2L_MATRIX_TYPE a[1] = {UNG2L_ZERO};
    UNG2L_MATRIX_TYPE tau[1] = {UNG2L_ZERO};
    UNG2L_MATRIX_TYPE work[1] = {UNG2L_ZERO};

    TEST_CASE(UNG2L_LABEL ": invalid m sets info=-1");
    UNG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -1, UNG2L_LABEL " invalid m info");
}

static void UNG2L_TEST_INVALID_N(void) {
    int m = 1;
    int n = 2;
    int k = 0;
    int lda = 1;
    int info = 123;
    UNG2L_MATRIX_TYPE a[1] = {UNG2L_ZERO};
    UNG2L_MATRIX_TYPE tau[1] = {UNG2L_ZERO};
    UNG2L_MATRIX_TYPE work[2] = {UNG2L_ZERO, UNG2L_ZERO};

    TEST_CASE(UNG2L_LABEL ": invalid n sets info=-2");
    UNG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -2, UNG2L_LABEL " invalid n info");
}

static void UNG2L_TEST_INVALID_K(void) {
    int m = 2;
    int n = 1;
    int k = 2;
    int lda = 2;
    int info = 123;
    UNG2L_MATRIX_TYPE a[2] = {UNG2L_ZERO, UNG2L_ZERO};
    UNG2L_MATRIX_TYPE tau[2] = {UNG2L_ZERO, UNG2L_ZERO};
    UNG2L_MATRIX_TYPE work[1] = {UNG2L_ZERO};

    TEST_CASE(UNG2L_LABEL ": invalid k sets info=-3");
    UNG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -3, UNG2L_LABEL " invalid k info");
}

static void UNG2L_TEST_INVALID_LDA(void) {
    int m = 2;
    int n = 1;
    int k = 1;
    int lda = 1;
    int info = 123;
    UNG2L_MATRIX_TYPE a[2] = {UNG2L_ZERO, UNG2L_ZERO};
    UNG2L_MATRIX_TYPE tau[1] = {UNG2L_ONE};
    UNG2L_MATRIX_TYPE work[1] = {UNG2L_ZERO};

    TEST_CASE(UNG2L_LABEL ": invalid lda sets info=-5");
    UNG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, -5, UNG2L_LABEL " invalid lda info");
}

static void UNG2L_TEST_ZERO_SIZE(void) {
    int m = 3;
    int n = 0;
    int k = 0;
    int lda = 3;
    int info = 123;
    UNG2L_MATRIX_TYPE a[1] = {UNG2L_SENTINEL};
    UNG2L_MATRIX_TYPE tau[1] = {UNG2L_ZERO};
    UNG2L_MATRIX_TYPE work[1] = {UNG2L_SENTINEL};

    TEST_CASE(UNG2L_LABEL ": n=0 quick return leaves info=0");
    UNG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, 0, UNG2L_LABEL " n=0 info");
    UNG2L_ASSERT_EQ(a[0], UNG2L_SENTINEL, UNG2L_LABEL " n=0 a unchanged");
}

static void UNG2L_TEST_K_ZERO_IDENTITY_TAIL(void) {
    int m = 3;
    int n = 2;
    int k = 0;
    int lda = 3;
    int info = 123;
    UNG2L_MATRIX_TYPE a[6] = {
        UNG2L_SENTINEL, UNG2L_SENTINEL, UNG2L_SENTINEL,
        UNG2L_SENTINEL, UNG2L_SENTINEL, UNG2L_SENTINEL,
    };
    UNG2L_MATRIX_TYPE tau[1] = {UNG2L_ZERO};
    UNG2L_MATRIX_TYPE work[2] = {UNG2L_SENTINEL, UNG2L_SENTINEL};

    TEST_CASE(UNG2L_LABEL ": k=0 yields trailing identity columns");
    UNG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, 0, UNG2L_LABEL " k=0 info");
    UNG2L_ASSERT_EQ(a[0], UNG2L_ZERO, UNG2L_LABEL " k=0 col0 row0");
    UNG2L_ASSERT_EQ(a[1], UNG2L_ONE, UNG2L_LABEL " k=0 col0 row1");
    UNG2L_ASSERT_EQ(a[2], UNG2L_ZERO, UNG2L_LABEL " k=0 col0 row2");
    UNG2L_ASSERT_EQ(a[3], UNG2L_ZERO, UNG2L_LABEL " k=0 col1 row0");
    UNG2L_ASSERT_EQ(a[4], UNG2L_ZERO, UNG2L_LABEL " k=0 col1 row1");
    UNG2L_ASSERT_EQ(a[5], UNG2L_ONE, UNG2L_LABEL " k=0 col1 row2");
}

static void UNG2L_TEST_EXACT_SINGLE_REFLECTOR(void) {
    int m = 2;
    int n = 1;
    int k = 1;
    int lda = 2;
    int info = 123;
    UNG2L_MATRIX_TYPE a[2] = {UNG2L_I, UNG2L_SENTINEL};
    UNG2L_MATRIX_TYPE tau[1] = {UNG2L_ONE};
    UNG2L_MATRIX_TYPE work[1] = {UNG2L_SENTINEL};

    TEST_CASE(UNG2L_LABEL ": exact 2x1 Householder column");
    UNG2L_CALL(&m, &n, &k, a, &lda, tau, work, &info);
    ASSERT_EQ_INT(info, 0, UNG2L_LABEL " reflector info");
    UNG2L_ASSERT_EQ(a[0], UNG2L_NEG_I, UNG2L_LABEL " reflector row0");
    UNG2L_ASSERT_EQ(a[1], UNG2L_ZERO, UNG2L_LABEL " reflector row1");
}

static void UNG2L_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(UNG2L_LABEL " basic");
    UNG2L_TEST_INVALID_M();
    UNG2L_TEST_INVALID_N();
    UNG2L_TEST_INVALID_K();
    UNG2L_TEST_INVALID_LDA();
    UNG2L_TEST_ZERO_SIZE();
    UNG2L_TEST_K_ZERO_IDENTITY_TAIL();
    UNG2L_TEST_EXACT_SINGLE_REFLECTOR();
}

#endif
