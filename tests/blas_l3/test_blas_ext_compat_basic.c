#include "../test_common.h"

static float _Complex fc(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double _Complex zc(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

extern void simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb);
extern void dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb);
extern void cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                      int lda, int ldb);
extern void zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                      int lda, int ldb);
extern void somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda, float *b,
                      int ldb);
extern void domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                      double *b, int ldb);
extern void comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                      int lda, float _Complex *b, int ldb);
extern void zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, const double _Complex *a,
                      int lda, double _Complex *b, int ldb);

extern int sgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk);
extern int dgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk);
extern int cgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk);
extern int zgemm_pack_get_size(const char *identifier, const int *pm, const int *pn, const int *pk);
extern void sgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const float *alpha, const float *src, const int *pld, float *dest);
extern void dgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const double *alpha, const double *src, const int *pld, double *dest);
extern void cgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const float _Complex *alpha, const float _Complex *src, const int *pld,
                       float _Complex *dest);
extern void zgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const double _Complex *alpha, const double _Complex *src, const int *pld,
                       double _Complex *dest);
extern void sgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const float *a, const int *lda, const float *b, const int *ldb, const float *beta,
                          float *c, const int *ldc);
extern void dgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const double *a, const int *lda, const double *b, const int *ldb, const double *beta,
                          double *c, const int *ldc);
extern void cgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const float _Complex *a, const int *lda, const float _Complex *b, const int *ldb,
                          const float _Complex *beta, float _Complex *c, const int *ldc);
extern void zgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const double _Complex *a, const int *lda, const double _Complex *b, const int *ldb,
                          const double _Complex *beta, double _Complex *c, const int *ldc);
extern void *sgemm_ptr(void);
extern void *dgemm_ptr(void);
extern void *cgemm_ptr(void);
extern void *zgemm_ptr(void);

extern void sgemm3m_batch(char transa, char transb, int m, int n, int k, float alpha, const float *a, int lda,
                          const float *b, int ldb, float beta, float *c, int ldc, int batch_count);
extern void dgemm3m_batch(char transa, char transb, int m, int n, int k, double alpha, const double *a, int lda,
                          const double *b, int ldb, double beta, double *c, int ldc, int batch_count);
extern void cgemm3m_batch(char transa, char transb, int m, int n, int k, float _Complex alpha,
                          const float _Complex *a, int lda, const float _Complex *b, int ldb, float _Complex beta,
                          float _Complex *c, int ldc, int batch_count);
extern void zgemm3m_batch(char transa, char transb, int m, int n, int k, double _Complex alpha,
                          const double _Complex *a, int lda, const double _Complex *b, int ldb,
                          double _Complex beta, double _Complex *c, int ldc, int batch_count);

extern int cblas_sgemm_pack_get_size(int identifier, int m, int n, int k);
extern int cblas_dgemm_pack_get_size(int identifier, int m, int n, int k);
extern int cblas_cgemm_pack_get_size(int identifier, int m, int n, int k);
extern int cblas_zgemm_pack_get_size(int identifier, int m, int n, int k);
extern void cblas_sgemm_compute(int order, int transa, int transb, int m, int n, int k, const float *a, int lda,
                                const float *b, int ldb, float beta, float *c, int ldc);
extern void cblas_dgemm_compute(int order, int transa, int transb, int m, int n, int k, const double *a, int lda,
                                const double *b, int ldb, double beta, double *c, int ldc);
extern void cblas_cgemm_compute(int order, int transa, int transb, int m, int n, int k, const float _Complex *a,
                                int lda, const float _Complex *b, int ldb, float _Complex beta, float _Complex *c,
                                int ldc);
extern void cblas_zgemm_compute(int order, int transa, int transb, int m, int n, int k, const double _Complex *a,
                                int lda, const double _Complex *b, int ldb, double _Complex beta, double _Complex *c,
                                int ldc);
extern void cblas_sgemm_batch(int order, char transa, char transb, int m, int n, int k, float alpha, const float *a,
                              int lda, const float *b, int ldb, float beta, float *c, int ldc, int batch_count);
extern void cblas_dgemm_batch(int order, char transa, char transb, int m, int n, int k, double alpha,
                              const double *a, int lda, const double *b, int ldb, double beta, double *c, int ldc,
                              int batch_count);
extern void cblas_cgemm_batch(int order, char transa, char transb, int m, int n, int k, float _Complex alpha,
                              const float _Complex *a, int lda, const float _Complex *b, int ldb,
                              float _Complex beta, float _Complex *c, int ldc, int batch_count);
extern void cblas_zgemm_batch(int order, char transa, char transb, int m, int n, int k, double _Complex alpha,
                              const double _Complex *a, int lda, const double _Complex *b, int ldb,
                              double _Complex beta, double _Complex *c, int ldc, int batch_count);

static void test_matcopy_compat(void) {
    TEST_CASE("compat matcopy symbols");

    float sf[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    simatcopy('R', 'T', 2, 2, 2.0F, sf, 2, 2);
    ASSERT_TRUE(compare_float_array_ieee(sf, (float[4]){2.0F, 6.0F, 4.0F, 8.0F}, 4, 1e-6F), "simatcopy");

    double sd[4] = {1.0, 2.0, 3.0, 4.0};
    dimatcopy('R', 'T', 2, 2, 2.0, sd, 2, 2);
    ASSERT_TRUE(compare_double_array_ieee(sd, (double[4]){2.0, 6.0, 4.0, 8.0}, 4, 1e-12), "dimatcopy");

    float _Complex sc[4] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F)};
    cimatcopy('R', 'N', 2, 2, fc(2.0F, 0.0F), sc, 2, 2);
    ASSERT_TRUE(compare_complex_float_array_ieee(
                    sc, (float _Complex[4]){fc(2.0F, 0.0F), fc(4.0F, 0.0F), fc(6.0F, 0.0F), fc(8.0F, 0.0F)}, 4, 1e-5F),
                "cimatcopy");

    double _Complex sz[4] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0)};
    zimatcopy('R', 'N', 2, 2, zc(2.0, 0.0), sz, 2, 2);
    ASSERT_TRUE(compare_complex_double_array_ieee(
                    sz, (double _Complex[4]){zc(2.0, 0.0), zc(4.0, 0.0), zc(6.0, 0.0), zc(8.0, 0.0)}, 4, 1e-12),
                "zimatcopy");

    float som_a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float som_b[4] = {0.0F};
    somatcopy('R', 'N', 2, 2, 1.0F, som_a, 2, som_b, 2);
    ASSERT_TRUE(compare_float_array_ieee(som_b, som_a, 4, 1e-6F), "somatcopy");

    double dom_a[4] = {1.0, 2.0, 3.0, 4.0};
    double dom_b[4] = {0.0};
    domatcopy('R', 'N', 2, 2, 1.0, dom_a, 2, dom_b, 2);
    ASSERT_TRUE(compare_double_array_ieee(dom_b, dom_a, 4, 1e-12), "domatcopy");

    float _Complex com_a[4] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F)};
    float _Complex com_b[4] = {0.0F};
    comatcopy('R', 'N', 2, 2, fc(1.0F, 0.0F), com_a, 2, com_b, 2);
    ASSERT_TRUE(compare_complex_float_array_ieee(com_b, com_a, 4, 1e-5F), "comatcopy");

    double _Complex zom_a[4] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0)};
    double _Complex zom_b[4] = {0.0};
    zomatcopy('R', 'N', 2, 2, zc(1.0, 0.0), zom_a, 2, zom_b, 2);
    ASSERT_TRUE(compare_complex_double_array_ieee(zom_b, zom_a, 4, 1e-12), "zomatcopy");
}

static void test_gemm_compute_pack_ptr(void) {
    TEST_CASE("compat gemm compute/pack/ptr symbols");

    int m = 2;
    int n = 2;
    int k = 2;
    int lda = 2;
    int ldb = 2;
    int ldc = 2;
    int pld = 2;
    char id = 'A';
    char trans = 'N';
    char nchar = 'N';

    float sa[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float sb[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float sc[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float sbeta = 0.0F;
    float salpha = 2.0F;
    float spacked[4] = {0.0F};

    ASSERT_TRUE(sgemm_pack_get_size(&id, &m, &n, &k) > 0, "sgemm_pack_get_size");
    sgemm_pack(&id, &trans, &m, &n, &k, &salpha, sa, &pld, spacked);
    ASSERT_EQ_FLT(spacked[0], 2.0F, 1e-6F, "sgemm_pack");
    sgemm_compute(&nchar, &nchar, &m, &n, &k, sa, &lda, sb, &ldb, &sbeta, sc, &ldc);
    ASSERT_EQ_FLT(sc[0], 2.0F, 1e-6F, "sgemm_compute");
    ASSERT_TRUE(sgemm_ptr() != NULL, "sgemm_ptr");

    double da[4] = {1.0, 0.0, 0.0, 1.0};
    double db[4] = {2.0, 0.0, 0.0, 2.0};
    double dc[4] = {0.0, 0.0, 0.0, 0.0};
    double dbeta = 0.0;
    double dalpha = 2.0;
    double dpacked[4] = {0.0};

    ASSERT_TRUE(dgemm_pack_get_size(&id, &m, &n, &k) > 0, "dgemm_pack_get_size");
    dgemm_pack(&id, &trans, &m, &n, &k, &dalpha, da, &pld, dpacked);
    ASSERT_EQ_DBL(dpacked[0], 2.0, 1e-12, "dgemm_pack");
    dgemm_compute(&nchar, &nchar, &m, &n, &k, da, &lda, db, &ldb, &dbeta, dc, &ldc);
    ASSERT_EQ_DBL(dc[0], 2.0, 1e-12, "dgemm_compute");
    ASSERT_TRUE(dgemm_ptr() != NULL, "dgemm_ptr");

    float _Complex ca[4] = {fc(1.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, 0.0F)};
    float _Complex cb[4] = {fc(2.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(2.0F, 0.0F)};
    float _Complex cc[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float _Complex cbeta = fc(0.0F, 0.0F);
    float _Complex calpha = fc(2.0F, 0.0F);
    float _Complex cpacked[4] = {0.0F};

    ASSERT_TRUE(cgemm_pack_get_size(&id, &m, &n, &k) > 0, "cgemm_pack_get_size");
    cgemm_pack(&id, &trans, &m, &n, &k, &calpha, ca, &pld, cpacked);
    ASSERT_TRUE(cabsf(cpacked[0] - fc(2.0F, 0.0F)) < 1e-5F, "cgemm_pack");
    cgemm_compute(&nchar, &nchar, &m, &n, &k, ca, &lda, cb, &ldb, &cbeta, cc, &ldc);
    ASSERT_TRUE(cabsf(cc[0] - fc(2.0F, 0.0F)) < 1e-5F, "cgemm_compute");
    ASSERT_TRUE(cgemm_ptr() != NULL, "cgemm_ptr");

    double _Complex za[4] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
    double _Complex zb[4] = {zc(2.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(2.0, 0.0)};
    double _Complex zc_out[4] = {0.0, 0.0, 0.0, 0.0};
    double _Complex zbeta = zc(0.0, 0.0);
    double _Complex zalpha = zc(2.0, 0.0);
    double _Complex zpacked[4] = {0.0};

    ASSERT_TRUE(zgemm_pack_get_size(&id, &m, &n, &k) > 0, "zgemm_pack_get_size");
    zgemm_pack(&id, &trans, &m, &n, &k, &zalpha, za, &pld, zpacked);
    ASSERT_TRUE(cabs(zpacked[0] - zc(2.0, 0.0)) < 1e-12, "zgemm_pack");
    zgemm_compute(&nchar, &nchar, &m, &n, &k, za, &lda, zb, &ldb, &zbeta, zc_out, &ldc);
    ASSERT_TRUE(cabs(zc_out[0] - zc(2.0, 0.0)) < 1e-12, "zgemm_compute");
    ASSERT_TRUE(zgemm_ptr() != NULL, "zgemm_ptr");
}

static void test_gemm3m_batch_and_cblas_aliases(void) {
    TEST_CASE("compat gemm3m batch and cblas aliases");

    float sa[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float sb[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float sc[4] = {0.0F};
    sgemm3m_batch('N', 'N', 2, 2, 2, 1.0F, sa, 2, sb, 2, 0.0F, sc, 2, 1);
    ASSERT_EQ_FLT(sc[0], 2.0F, 1e-6F, "sgemm3m_batch");
    cblas_sgemm_batch(101, 'N', 'N', 2, 2, 2, 1.0F, sa, 2, sb, 2, 0.0F, sc, 2, 1);
    ASSERT_EQ_FLT(sc[0], 2.0F, 1e-6F, "cblas_sgemm_batch");

    double da[4] = {1.0, 0.0, 0.0, 1.0};
    double db[4] = {2.0, 0.0, 0.0, 2.0};
    double dc[4] = {0.0};
    dgemm3m_batch('N', 'N', 2, 2, 2, 1.0, da, 2, db, 2, 0.0, dc, 2, 1);
    ASSERT_EQ_DBL(dc[0], 2.0, 1e-12, "dgemm3m_batch");
    cblas_dgemm_batch(101, 'N', 'N', 2, 2, 2, 1.0, da, 2, db, 2, 0.0, dc, 2, 1);
    ASSERT_EQ_DBL(dc[0], 2.0, 1e-12, "cblas_dgemm_batch");

    float _Complex ca[4] = {fc(1.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, 0.0F)};
    float _Complex cb[4] = {fc(2.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(2.0F, 0.0F)};
    float _Complex cc[4] = {0.0F};
    cgemm3m_batch('N', 'N', 2, 2, 2, fc(1.0F, 0.0F), ca, 2, cb, 2, fc(0.0F, 0.0F), cc, 2, 1);
    ASSERT_TRUE(cabsf(cc[0] - fc(2.0F, 0.0F)) < 1e-5F, "cgemm3m_batch");
    cblas_cgemm_batch(101, 'N', 'N', 2, 2, 2, fc(1.0F, 0.0F), ca, 2, cb, 2, fc(0.0F, 0.0F), cc, 2, 1);
    ASSERT_TRUE(cabsf(cc[0] - fc(2.0F, 0.0F)) < 1e-5F, "cblas_cgemm_batch");

    double _Complex za[4] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, 0.0)};
    double _Complex zb[4] = {zc(2.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(2.0, 0.0)};
    double _Complex zc_vals[4] = {0.0};
    zgemm3m_batch('N', 'N', 2, 2, 2, zc(1.0, 0.0), za, 2, zb, 2, zc(0.0, 0.0), zc_vals, 2, 1);
    ASSERT_TRUE(cabs(zc_vals[0] - zc(2.0, 0.0)) < 1e-12, "zgemm3m_batch");
    cblas_zgemm_batch(101, 'N', 'N', 2, 2, 2, zc(1.0, 0.0), za, 2, zb, 2, zc(0.0, 0.0), zc_vals, 2, 1);
    ASSERT_TRUE(cabs(zc_vals[0] - zc(2.0, 0.0)) < 1e-12, "cblas_zgemm_batch");

    ASSERT_TRUE(cblas_sgemm_pack_get_size('A', 2, 2, 2) > 0, "cblas_sgemm_pack_get_size");
    ASSERT_TRUE(cblas_dgemm_pack_get_size('A', 2, 2, 2) > 0, "cblas_dgemm_pack_get_size");
    ASSERT_TRUE(cblas_cgemm_pack_get_size('A', 2, 2, 2) > 0, "cblas_cgemm_pack_get_size");
    ASSERT_TRUE(cblas_zgemm_pack_get_size('A', 2, 2, 2) > 0, "cblas_zgemm_pack_get_size");

    float cc2[4] = {0.0F};
    cblas_sgemm_compute(101, 111, 111, 2, 2, 2, sa, 2, sb, 2, 0.0F, cc2, 2);
    ASSERT_EQ_FLT(cc2[0], 2.0F, 1e-6F, "cblas_sgemm_compute");
}

static void test_compat_quick_returns_are_no_ops(void) {
    TEST_CASE("compat quick-return paths are no-ops");

    float imat[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    float imat_expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    simatcopy('R', 'N', 0, 2, 2.0F, imat, 2, 2);
    ASSERT_TRUE(compare_float_array_ieee(imat, imat_expected, 4, 0.0F), "simatcopy zero rows no-op");

    int m = 2;
    int n = 3;
    int k = 0;
    int pld = 2;
    char id = 'A';
    char trans = 'N';
    float alpha = 2.0F;
    float pack_src[4] = {1.0F, -2.0F, 0.5F, 3.0F};
    float pack_dest[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    float pack_expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    sgemm_pack(&id, &trans, &m, &n, &k, &alpha, pack_src, &pld, pack_dest);
    ASSERT_TRUE(compare_float_array_ieee(pack_dest, pack_expected, 4, 0.0F), "sgemm_pack zero-k no-op");

    float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float b[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float c_compute[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    float c_compute_expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    cblas_sgemm_compute(101, 111, 111, 2, 0, 2, a, 2, b, 2, -0.5F, c_compute, 2);
    ASSERT_TRUE(compare_float_array_ieee(c_compute, c_compute_expected, 4, 0.0F), "cblas_sgemm_compute n=0 no-op");

    float c_batch[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    float c_batch_expected[4] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN};
    cblas_sgemm_batch(101, 'N', 'N', 2, 2, 2, 1.0F, a, 2, b, 2, 0.0F, c_batch, 2, 0);
    ASSERT_TRUE(compare_float_array_ieee(c_batch, c_batch_expected, 4, 0.0F), "cblas_sgemm_batch zero-batch no-op");

    double da[4] = {1.0, 0.0, 0.0, 1.0};
    double db[4] = {2.0, 0.0, 0.0, 2.0};
    double dc_batch[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
    double dc_batch_expected[4] = {NAN, -0.0, INFINITY, DBL_TRUE_MIN};
    cblas_dgemm_batch(101, 'N', 'N', 2, 2, 2, 1.0, da, 2, db, 2, 0.0, dc_batch, 2, 0);
    ASSERT_TRUE(compare_double_array_ieee(dc_batch, dc_batch_expected, 4, 0.0), "cblas_dgemm_batch zero-batch no-op");

    float _Complex ca[4] = {fc(1.0F, 0.5F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, -0.5F)};
    float _Complex cb[4] = {fc(2.0F, -1.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(2.0F, 1.0F)};
    float _Complex cc[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN), fc(0.0F, -0.0F)};
    float _Complex cc_expected[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN), fc(0.0F, -0.0F)};
    cblas_cgemm_batch(101, 'N', 'N', 2, 2, 2, fc(1.0F, 0.0F), ca, 2, cb, 2, fc(0.0F, 0.0F), cc, 2, 0);
    ASSERT_TRUE(compare_complex_float_array_ieee(cc, cc_expected, 4, 0.0F), "cblas_cgemm_batch zero-batch no-op");

    double _Complex za[4] = {zc(1.0, 0.5), zc(0.0, 0.0), zc(0.0, 0.0), zc(1.0, -0.5)};
    double _Complex zb[4] = {zc(2.0, -1.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(2.0, 1.0)};
    double _Complex zc_batch[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0)};
    double _Complex zc_batch_expected[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0)};
    cblas_zgemm_batch(101, 'N', 'N', 2, 2, 2, zc(1.0, 0.0), za, 2, zb, 2, zc(0.0, 0.0), zc_batch, 2, 0);
    ASSERT_TRUE(compare_complex_double_array_ieee(zc_batch, zc_batch_expected, 4, 0.0),
                "cblas_zgemm_batch zero-batch no-op");
}

static void test_compat_batch_k_zero_scales_output_by_beta(void) {
    TEST_CASE("compat batch wrappers scale output by beta when k=0");

    float sa[1] = {1.0F};
    float sb[2] = {2.0F, 3.0F};
    float sc[4] = {NAN, -0.0F, INFINITY, -INFINITY};
    float sc_expected[4] = {NAN, 0.0F, -INFINITY, INFINITY};
    sgemm3m_batch('N', 'N', 2, 2, 0, 1.0F, sa, 1, sb, 1, -0.5F, sc, 2, 1);
    ASSERT_TRUE(compare_float_array_ieee(sc, sc_expected, 4, 0.0F), "sgemm3m_batch k=0 scales by beta");

    double da[1] = {1.0};
    double db[2] = {2.0, 3.0};
    double dc[4] = {NAN, -0.0, INFINITY, -INFINITY};
    double dc_expected[4] = {NAN, 0.0, -INFINITY, INFINITY};
    dgemm3m_batch('N', 'N', 2, 2, 0, 1.0, da, 1, db, 1, -0.5, dc, 2, 1);
    ASSERT_TRUE(compare_double_array_ieee(dc, dc_expected, 4, 0.0), "dgemm3m_batch k=0 scales by beta");

    float _Complex ca[1] = {fc(1.0F, 0.0F)};
    float _Complex cb[2] = {fc(2.0F, 0.0F), fc(3.0F, 0.0F)};
    float _Complex cc[4] = {fc(1.0F, -0.0F), fc(-2.0F, 2.0F), fc(-3.0F, -4.0F), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
    float _Complex cc_expected[4] = {fc(0.0F, 1.0F), fc(-2.0F, -2.0F), fc(4.0F, -3.0F), fc(FLT_TRUE_MIN, FLT_TRUE_MIN)};
    cgemm3m_batch('N', 'N', 2, 2, 0, fc(1.0F, 0.0F), ca, 1, cb, 1, fc(0.0F, 1.0F), cc, 2, 1);
    ASSERT_TRUE(compare_complex_float_array_ieee(cc, cc_expected, 4, 0.0F), "cgemm3m_batch k=0 scales by beta");

    double _Complex za[1] = {zc(1.0, 0.0)};
    double _Complex zb[2] = {zc(2.0, 0.0), zc(3.0, 0.0)};
    double _Complex zc_vals[4] = {zc(1.0, -0.0), zc(-2.0, 2.0), zc(-3.0, -4.0), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN)};
    double _Complex zc_expected[4] = {zc(0.0, 1.0), zc(-2.0, -2.0), zc(4.0, -3.0), zc(DBL_TRUE_MIN, DBL_TRUE_MIN)};
    zgemm3m_batch('N', 'N', 2, 2, 0, zc(1.0, 0.0), za, 1, zb, 1, zc(0.0, 1.0), zc_vals, 2, 1);
    ASSERT_TRUE(compare_complex_double_array_ieee(zc_vals, zc_expected, 4, 0.0), "zgemm3m_batch k=0 scales by beta");
}

int main(void) {
    TEST_SUITE("blas_ext_compat_basic");
    test_matcopy_compat();
    test_gemm_compute_pack_ptr();
    test_gemm3m_batch_and_cblas_aliases();
    test_compat_quick_returns_are_no_ops();
    test_compat_batch_k_zero_scales_output_by_beta();
    print_test_summary("blas_ext_compat_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
