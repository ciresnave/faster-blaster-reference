#if defined(PGGHRD_LABEL) && defined(PGGHRD_REAL_TYPE) && defined(PGGHRD_CALL) && defined(PGGHRD_ASSERT_REAL_EQ) && defined(PGGHRD_ABS)

static void PGGHRD_TEST_INVALID_COMPQ(void) {
    char compq = 'X';
    char compz = 'N';
    int n = 1;
    int ilo = 1;
    int ihi = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int iq = 1;
    int jq = 1;
    int iz = 1;
    int jz = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int descq[9] = {0};
    int descz[9] = {0};
    PGGHRD_REAL_TYPE a[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE b[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE q[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE z[1] = {(PGGHRD_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(PGGHRD_LABEL ": invalid compq is rejected");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, -1, PGGHRD_LABEL " invalid compq info");
}

static void PGGHRD_TEST_INVALID_COMPZ(void) {
    char compq = 'N';
    char compz = 'X';
    int n = 1;
    int ilo = 1;
    int ihi = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int iq = 1;
    int jq = 1;
    int iz = 1;
    int jz = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int descq[9] = {0};
    int descz[9] = {0};
    PGGHRD_REAL_TYPE a[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE b[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE q[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE z[1] = {(PGGHRD_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(PGGHRD_LABEL ": invalid compz is rejected");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, -2, PGGHRD_LABEL " invalid compz info");
}

static void PGGHRD_TEST_NEGATIVE_N(void) {
    char compq = 'N';
    char compz = 'N';
    int n = -1;
    int ilo = 1;
    int ihi = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int iq = 1;
    int jq = 1;
    int iz = 1;
    int jz = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int descq[9] = {0};
    int descz[9] = {0};
    PGGHRD_REAL_TYPE a[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE b[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE q[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE z[1] = {(PGGHRD_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(PGGHRD_LABEL ": negative n is rejected");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, -3, PGGHRD_LABEL " negative n info");
}

static void PGGHRD_TEST_ZERO_SIZE(void) {
    char compq = 'N';
    char compz = 'N';
    int n = 0;
    int ilo = 1;
    int ihi = 0;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int iq = 1;
    int jq = 1;
    int iz = 1;
    int jz = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int descq[9] = {0};
    int descz[9] = {0};
    PGGHRD_REAL_TYPE a[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE b[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE q[1] = {(PGGHRD_REAL_TYPE)7};
    PGGHRD_REAL_TYPE z[1] = {(PGGHRD_REAL_TYPE)9};
    int info = -1;

    TEST_CASE(PGGHRD_LABEL ": zero-size quick return succeeds");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, 0, PGGHRD_LABEL " zero-size info");
    PGGHRD_ASSERT_REAL_EQ(q[0], (PGGHRD_REAL_TYPE)7, 1e-6);
    PGGHRD_ASSERT_REAL_EQ(z[0], (PGGHRD_REAL_TYPE)9, 1e-6);
}

static void PGGHRD_TEST_INIT_QZ_1X1(void) {
    char compq = 'I';
    char compz = 'I';
    int n = 1;
    int ilo = 1;
    int ihi = 1;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int iq = 1;
    int jq = 1;
    int iz = 1;
    int jz = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int descq[9] = {0};
    int descz[9] = {0};
    PGGHRD_REAL_TYPE a[1] = {(PGGHRD_REAL_TYPE)2};
    PGGHRD_REAL_TYPE b[1] = {(PGGHRD_REAL_TYPE)3};
    PGGHRD_REAL_TYPE q[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE z[1] = {(PGGHRD_REAL_TYPE)0};
    int info = -1;

    TEST_CASE(PGGHRD_LABEL ": 1x1 input initializes Q and Z");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, 0, PGGHRD_LABEL " 1x1 info");
    PGGHRD_ASSERT_REAL_EQ(q[0], (PGGHRD_REAL_TYPE)1, 1e-6);
    PGGHRD_ASSERT_REAL_EQ(z[0], (PGGHRD_REAL_TYPE)1, 1e-6);
    PGGHRD_ASSERT_REAL_EQ(a[0], (PGGHRD_REAL_TYPE)2, 1e-6);
    PGGHRD_ASSERT_REAL_EQ(b[0], (PGGHRD_REAL_TYPE)3, 1e-6);
}

static void PGGHRD_TEST_SIMPLE_REDUCTION(void) {
    char compq = 'N';
    char compz = 'N';
    int n = 3;
    int ilo = 1;
    int ihi = 3;
    int ia = 1;
    int ja = 1;
    int ib = 1;
    int jb = 1;
    int iq = 1;
    int jq = 1;
    int iz = 1;
    int jz = 1;
    int desca[9] = {0};
    int descb[9] = {0};
    int descq[9] = {0};
    int descz[9] = {0};
    PGGHRD_REAL_TYPE a[9] = {
        (PGGHRD_REAL_TYPE)1, (PGGHRD_REAL_TYPE)4, (PGGHRD_REAL_TYPE)7,
        (PGGHRD_REAL_TYPE)2, (PGGHRD_REAL_TYPE)5, (PGGHRD_REAL_TYPE)8,
        (PGGHRD_REAL_TYPE)3, (PGGHRD_REAL_TYPE)6, (PGGHRD_REAL_TYPE)9
    };
    PGGHRD_REAL_TYPE b[9] = {
        (PGGHRD_REAL_TYPE)5, (PGGHRD_REAL_TYPE)0, (PGGHRD_REAL_TYPE)0,
        (PGGHRD_REAL_TYPE)0, (PGGHRD_REAL_TYPE)4, (PGGHRD_REAL_TYPE)0,
        (PGGHRD_REAL_TYPE)0, (PGGHRD_REAL_TYPE)0, (PGGHRD_REAL_TYPE)3
    };
    PGGHRD_REAL_TYPE q[1] = {(PGGHRD_REAL_TYPE)0};
    PGGHRD_REAL_TYPE z[1] = {(PGGHRD_REAL_TYPE)0};
    int info = -1;

    TEST_CASE(PGGHRD_LABEL ": simple pair reduces to Hessenberg-triangular form");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, 0, PGGHRD_LABEL " reduction info");
    PGGHRD_ASSERT_REAL_EQ(PGGHRD_ABS(a[2]), (PGGHRD_REAL_TYPE)0, 1e-4);
    PGGHRD_ASSERT_REAL_EQ(PGGHRD_ABS(b[1]), (PGGHRD_REAL_TYPE)0, 1e-4);
    PGGHRD_ASSERT_REAL_EQ(PGGHRD_ABS(b[2]), (PGGHRD_REAL_TYPE)0, 1e-4);
    PGGHRD_ASSERT_REAL_EQ(PGGHRD_ABS(b[5]), (PGGHRD_REAL_TYPE)0, 1e-4);
}

static void PGGHRD_RUN_REAL_TESTS(void) {
    TEST_SUITE(PGGHRD_LABEL " basic");
    PGGHRD_TEST_INVALID_COMPQ();
    PGGHRD_TEST_INVALID_COMPZ();
    PGGHRD_TEST_NEGATIVE_N();
    PGGHRD_TEST_ZERO_SIZE();
    PGGHRD_TEST_INIT_QZ_1X1();
    PGGHRD_TEST_SIMPLE_REDUCTION();
}

#endif