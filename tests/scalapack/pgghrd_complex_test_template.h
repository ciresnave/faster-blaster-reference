#if defined(PGGHRD_LABEL) && defined(PGGHRD_REAL_TYPE) && defined(PGGHRD_COMPLEX_TYPE) && defined(PGGHRD_CALL) && defined(PGGHRD_VALUE) && defined(PGGHRD_ABS) && defined(PGGHRD_REAL_PART) && defined(PGGHRD_IMAG_PART)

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
    PGGHRD_COMPLEX_TYPE a[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE b[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE q[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE z[1] = {PGGHRD_VALUE(0.0, 0.0)};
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
    PGGHRD_COMPLEX_TYPE a[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE b[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE q[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE z[1] = {PGGHRD_VALUE(0.0, 0.0)};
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
    PGGHRD_COMPLEX_TYPE a[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE b[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE q[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE z[1] = {PGGHRD_VALUE(0.0, 0.0)};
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
    PGGHRD_COMPLEX_TYPE a[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE b[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE q[1] = {PGGHRD_VALUE(7.0, 0.0)};
    PGGHRD_COMPLEX_TYPE z[1] = {PGGHRD_VALUE(9.0, 0.0)};
    int info = -1;

    TEST_CASE(PGGHRD_LABEL ": zero-size quick return succeeds");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, 0, PGGHRD_LABEL " zero-size info");
    ASSERT_EQ_DBL((double)PGGHRD_REAL_PART(q[0]), 7.0, 1e-6, PGGHRD_LABEL " zero-size Q preservation");
    ASSERT_EQ_DBL((double)PGGHRD_REAL_PART(z[0]), 9.0, 1e-6, PGGHRD_LABEL " zero-size Z preservation");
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
    PGGHRD_COMPLEX_TYPE a[1] = {PGGHRD_VALUE(2.0, 0.0)};
    PGGHRD_COMPLEX_TYPE b[1] = {PGGHRD_VALUE(3.0, 0.0)};
    PGGHRD_COMPLEX_TYPE q[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE z[1] = {PGGHRD_VALUE(0.0, 0.0)};
    int info = -1;

    TEST_CASE(PGGHRD_LABEL ": 1x1 input initializes Q and Z");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, 0, PGGHRD_LABEL " 1x1 info");
    ASSERT_EQ_DBL((double)PGGHRD_REAL_PART(q[0]), 1.0, 1e-6, PGGHRD_LABEL " Q real init");
    ASSERT_EQ_DBL((double)PGGHRD_IMAG_PART(q[0]), 0.0, 1e-6, PGGHRD_LABEL " Q imag init");
    ASSERT_EQ_DBL((double)PGGHRD_REAL_PART(z[0]), 1.0, 1e-6, PGGHRD_LABEL " Z real init");
    ASSERT_EQ_DBL((double)PGGHRD_IMAG_PART(z[0]), 0.0, 1e-6, PGGHRD_LABEL " Z imag init");
    ASSERT_EQ_DBL((double)PGGHRD_ABS(a[0]), 2.0, 1e-6, PGGHRD_LABEL " preserves |A(1,1)|");
    ASSERT_EQ_DBL((double)PGGHRD_ABS(b[0]), 3.0, 1e-6, PGGHRD_LABEL " preserves |B(1,1)|");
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
    PGGHRD_COMPLEX_TYPE a[9] = {
        PGGHRD_VALUE(1.0, 0.0), PGGHRD_VALUE(4.0, 1.0), PGGHRD_VALUE(7.0, 2.0),
        PGGHRD_VALUE(2.0, -1.0), PGGHRD_VALUE(5.0, 0.0), PGGHRD_VALUE(8.0, 1.0),
        PGGHRD_VALUE(3.0, 0.0), PGGHRD_VALUE(6.0, -1.0), PGGHRD_VALUE(9.0, 0.0)
    };
    PGGHRD_COMPLEX_TYPE b[9] = {
        PGGHRD_VALUE(5.0, 0.0), PGGHRD_VALUE(0.0, 0.0), PGGHRD_VALUE(0.0, 0.0),
        PGGHRD_VALUE(0.0, 0.0), PGGHRD_VALUE(4.0, 0.0), PGGHRD_VALUE(0.0, 0.0),
        PGGHRD_VALUE(0.0, 0.0), PGGHRD_VALUE(0.0, 0.0), PGGHRD_VALUE(3.0, 0.0)
    };
    PGGHRD_COMPLEX_TYPE q[1] = {PGGHRD_VALUE(0.0, 0.0)};
    PGGHRD_COMPLEX_TYPE z[1] = {PGGHRD_VALUE(0.0, 0.0)};
    int info = -1;

    TEST_CASE(PGGHRD_LABEL ": simple pair reduces to Hessenberg-triangular form");
    PGGHRD_CALL(&compq, &compz, &n, &ilo, &ihi, a, &ia, &ja, desca, b, &ib, &jb, descb, q, &iq, &jq, descq, z,
                &iz, &jz, descz, &info);
    ASSERT_EQ_INT(info, 0, PGGHRD_LABEL " reduction info");
    ASSERT_EQ_DBL((double)PGGHRD_ABS(a[2]), 0.0, 1e-4, PGGHRD_LABEL " zeros A(3,1)");
    ASSERT_EQ_DBL((double)PGGHRD_ABS(b[1]), 0.0, 1e-4, PGGHRD_LABEL " zeros B(2,1)");
    ASSERT_EQ_DBL((double)PGGHRD_ABS(b[2]), 0.0, 1e-4, PGGHRD_LABEL " zeros B(3,1)");
    ASSERT_EQ_DBL((double)PGGHRD_ABS(b[5]), 0.0, 1e-4, PGGHRD_LABEL " zeros B(3,2)");
}

static void PGGHRD_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(PGGHRD_LABEL " basic");
    PGGHRD_TEST_INVALID_COMPQ();
    PGGHRD_TEST_INVALID_COMPZ();
    PGGHRD_TEST_NEGATIVE_N();
    PGGHRD_TEST_ZERO_SIZE();
    PGGHRD_TEST_INIT_QZ_1X1();
    PGGHRD_TEST_SIMPLE_REDUCTION();
}

#endif