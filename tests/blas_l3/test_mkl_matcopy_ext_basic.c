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

extern void mkl_simatcopy(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda, int ldb);
extern void mkl_dimatcopy(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda, int ldb);
extern void mkl_cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                          int lda, int ldb);
extern void mkl_zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                          int lda, int ldb);

extern void mkl_simatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, float *ab, int lda,
                                int ldb, int batch_size);
extern void mkl_dimatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, double *ab, int lda,
                                int ldb, int batch_size);
extern void mkl_cimatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                float _Complex *ab, int lda, int ldb, int batch_size);
extern void mkl_zimatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                double _Complex *ab, int lda, int ldb, int batch_size);

extern void mkl_simatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, float *ab,
                                        int lda, int ldb, long long stride_ab, int batch_size);
extern void mkl_dimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, double *ab,
                                        int lda, int ldb, long long stride_ab, int batch_size);
extern void mkl_cimatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                        float _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size);
extern void mkl_zimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                        double _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size);

extern void mkl_somatcopy(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                          float *b, int ldb);
extern void mkl_domatcopy(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                          double *b, int ldb);
extern void mkl_comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha,
                          const float _Complex *a, int lda, float _Complex *b, int ldb);
extern void mkl_zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha,
                          const double _Complex *a, int lda, double _Complex *b, int ldb);

extern void mkl_somatcopy2(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                           int stridea, float *b, int ldb, int strideb);
extern void mkl_domatcopy2(char ordering, char trans, int rows, int cols, double alpha, const double *a, int lda,
                           int stridea, double *b, int ldb, int strideb);
extern void mkl_comatcopy2(char ordering, char trans, int rows, int cols, float _Complex alpha,
                           const float _Complex *a, int lda, int stridea, float _Complex *b, int ldb,
                           int strideb);
extern void mkl_zomatcopy2(char ordering, char trans, int rows, int cols, double _Complex alpha,
                           const double _Complex *a, int lda, int stridea, double _Complex *b, int ldb,
                           int strideb);

extern void mkl_somatcopy_batch(char ordering, char trans, int rows, int cols, float alpha, const float *a, int lda,
                                float *b, int ldb, int batch_size);
extern void mkl_domatcopy_batch(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                int lda, double *b, int ldb, int batch_size);
extern void mkl_comatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                const float _Complex *a, int lda, float _Complex *b, int ldb, int batch_size);
extern void mkl_zomatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                const double _Complex *a, int lda, double _Complex *b, int ldb, int batch_size);

extern void mkl_somatcopy_batch_strided(char ordering, char trans, int rows, int cols, float alpha, const float *a,
                                        int lda, long long stridea, float *b, int ldb, long long strideb,
                                        int batch_size);
extern void mkl_domatcopy_batch_strided(char ordering, char trans, int rows, int cols, double alpha, const double *a,
                                        int lda, long long stridea, double *b, int ldb, long long strideb,
                                        int batch_size);
extern void mkl_comatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                        const float _Complex *a, int lda, long long stridea, float _Complex *b,
                                        int ldb, long long strideb, int batch_size);
extern void mkl_zomatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                        const double _Complex *a, int lda, long long stridea, double _Complex *b,
                                        int ldb, long long strideb, int batch_size);

extern void mkl_somatadd(char ordering, char transa, char transb, int rows, int cols, float alpha, const float *a,
                         int lda, float beta, const float *b, int ldb, float *c, int ldc);
extern void mkl_domatadd(char ordering, char transa, char transb, int rows, int cols, double alpha, const double *a,
                         int lda, double beta, const double *b, int ldb, double *c, int ldc);
extern void mkl_comatadd(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
                         const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
                         float _Complex *c, int ldc);
extern void mkl_zomatadd(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
                         const double _Complex *a, int lda, double _Complex beta, const double _Complex *b, int ldb,
                         double _Complex *c, int ldc);

static void test_float_symbols(void) {
    TEST_CASE("mkl float matcopy symbols");

    float sim[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    mkl_simatcopy('R', 'T', 2, 2, 2.0F, sim, 2, 2);
    ASSERT_TRUE(compare_float_array(sim, (float[4]){2.0F, 6.0F, 4.0F, 8.0F}, 4, 1e-6F), "mkl_simatcopy");

    float sim_batch[8] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F};
    mkl_simatcopy_batch('R', 'N', 2, 2, 1.5F, sim_batch, 2, 2, 2);
    ASSERT_EQ_FLT(sim_batch[0], 1.5F, 1e-6F, "mkl_simatcopy_batch first");
    ASSERT_EQ_FLT(sim_batch[7], 12.0F, 1e-6F, "mkl_simatcopy_batch last");

    float sim_strided[10] = {1.0F, 2.0F, 3.0F, 4.0F, 0.0F, 5.0F, 6.0F, 7.0F, 8.0F, 0.0F};
    mkl_simatcopy_batch_strided('R', 'N', 2, 2, 2.0F, sim_strided, 2, 2, 5, 2);
    ASSERT_EQ_FLT(sim_strided[0], 2.0F, 1e-6F, "mkl_simatcopy_batch_strided first");
    ASSERT_EQ_FLT(sim_strided[8], 16.0F, 1e-6F, "mkl_simatcopy_batch_strided second batch");

    float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    mkl_somatcopy('R', 'N', 2, 2, 0.5F, a, 2, b, 2);
    ASSERT_TRUE(compare_float_array(b, (float[4]){0.5F, 1.0F, 1.5F, 2.0F}, 4, 1e-6F), "mkl_somatcopy");

    float b2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    mkl_somatcopy2('R', 'N', 2, 2, 1.0F, a, 2, 1, b2, 2, 1);
    ASSERT_TRUE(compare_float_array(b2, a, 4, 1e-6F), "mkl_somatcopy2");

    float a_batch[8] = {1.0F, 2.0F, 3.0F, 4.0F, 10.0F, 20.0F, 30.0F, 40.0F};
    float b_batch[8] = {0.0F};
    mkl_somatcopy_batch('R', 'N', 2, 2, 1.0F, a_batch, 2, b_batch, 2, 2);
    ASSERT_EQ_FLT(b_batch[0], 1.0F, 1e-6F, "mkl_somatcopy_batch first");
    ASSERT_EQ_FLT(b_batch[7], 40.0F, 1e-6F, "mkl_somatcopy_batch second batch");

    float a_batch_strided[10] = {1.0F, 2.0F, 3.0F, 4.0F, 0.0F, 5.0F, 6.0F, 7.0F, 8.0F, 0.0F};
    float b_batch_strided[10] = {0.0F};
    mkl_somatcopy_batch_strided('R', 'N', 2, 2, 1.0F, a_batch_strided, 2, 5, b_batch_strided, 2, 5, 2);
    ASSERT_EQ_FLT(b_batch_strided[0], 1.0F, 1e-6F, "mkl_somatcopy_batch_strided first");
    ASSERT_EQ_FLT(b_batch_strided[8], 8.0F, 1e-6F, "mkl_somatcopy_batch_strided second batch");

    float c[4] = {0.0F};
    float add_a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float add_b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
    mkl_somatadd('R', 'N', 'N', 2, 2, 2.0F, add_a, 2, 3.0F, add_b, 2, c, 2);
    ASSERT_TRUE(compare_float_array(c, (float[4]){17.0F, 22.0F, 27.0F, 32.0F}, 4, 1e-6F), "mkl_somatadd");
}

static void test_double_symbols(void) {
    TEST_CASE("mkl double matcopy symbols");

    double dim[4] = {1.0, 2.0, 3.0, 4.0};
    mkl_dimatcopy('R', 'T', 2, 2, 2.0, dim, 2, 2);
    ASSERT_TRUE(compare_double_array(dim, (double[4]){2.0, 6.0, 4.0, 8.0}, 4, 1e-12), "mkl_dimatcopy");

    double dim_batch[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    mkl_dimatcopy_batch('R', 'N', 2, 2, 1.25, dim_batch, 2, 2, 2);
    ASSERT_EQ_DBL(dim_batch[0], 1.25, 1e-12, "mkl_dimatcopy_batch first");
    ASSERT_EQ_DBL(dim_batch[7], 10.0, 1e-12, "mkl_dimatcopy_batch last");

    double dim_strided[10] = {1.0, 2.0, 3.0, 4.0, 0.0, 5.0, 6.0, 7.0, 8.0, 0.0};
    mkl_dimatcopy_batch_strided('R', 'N', 2, 2, 2.0, dim_strided, 2, 2, 5, 2);
    ASSERT_EQ_DBL(dim_strided[0], 2.0, 1e-12, "mkl_dimatcopy_batch_strided first");
    ASSERT_EQ_DBL(dim_strided[8], 16.0, 1e-12, "mkl_dimatcopy_batch_strided second batch");

    double a[4] = {1.0, 2.0, 3.0, 4.0};
    double b[4] = {0.0, 0.0, 0.0, 0.0};
    mkl_domatcopy('R', 'N', 2, 2, 0.5, a, 2, b, 2);
    ASSERT_TRUE(compare_double_array(b, (double[4]){0.5, 1.0, 1.5, 2.0}, 4, 1e-12), "mkl_domatcopy");

    double b2[4] = {0.0, 0.0, 0.0, 0.0};
    mkl_domatcopy2('R', 'N', 2, 2, 1.0, a, 2, 1, b2, 2, 1);
    ASSERT_TRUE(compare_double_array(b2, a, 4, 1e-12), "mkl_domatcopy2");

    double a_batch[8] = {1.0, 2.0, 3.0, 4.0, 10.0, 20.0, 30.0, 40.0};
    double b_batch[8] = {0.0};
    mkl_domatcopy_batch('R', 'N', 2, 2, 1.0, a_batch, 2, b_batch, 2, 2);
    ASSERT_EQ_DBL(b_batch[0], 1.0, 1e-12, "mkl_domatcopy_batch first");
    ASSERT_EQ_DBL(b_batch[7], 40.0, 1e-12, "mkl_domatcopy_batch second batch");

    double a_batch_strided[10] = {1.0, 2.0, 3.0, 4.0, 0.0, 5.0, 6.0, 7.0, 8.0, 0.0};
    double b_batch_strided[10] = {0.0};
    mkl_domatcopy_batch_strided('R', 'N', 2, 2, 1.0, a_batch_strided, 2, 5, b_batch_strided, 2, 5, 2);
    ASSERT_EQ_DBL(b_batch_strided[0], 1.0, 1e-12, "mkl_domatcopy_batch_strided first");
    ASSERT_EQ_DBL(b_batch_strided[8], 8.0, 1e-12, "mkl_domatcopy_batch_strided second batch");

    double c[4] = {0.0};
    double add_a[4] = {1.0, 2.0, 3.0, 4.0};
    double add_b[4] = {5.0, 6.0, 7.0, 8.0};
    mkl_domatadd('R', 'N', 'N', 2, 2, 2.0, add_a, 2, 3.0, add_b, 2, c, 2);
    ASSERT_TRUE(compare_double_array(c, (double[4]){17.0, 22.0, 27.0, 32.0}, 4, 1e-12), "mkl_domatadd");
}

static void test_complex_symbols(void) {
    TEST_CASE("mkl complex matcopy symbols");

    float _Complex cim[4] = {fc(1.0F, 1.0F), fc(2.0F, -1.0F), fc(3.0F, 0.0F), fc(4.0F, 2.0F)};
    float _Complex cscale = fc(2.0F, 0.0F);
    mkl_cimatcopy('R', 'N', 2, 2, cscale, cim, 2, 2);
    ASSERT_TRUE(cabsf(cim[0] - fc(2.0F, 2.0F)) < 1e-5F, "mkl_cimatcopy");

    float _Complex cim_batch[8] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F),
                                   fc(5.0F, 0.0F), fc(6.0F, 0.0F), fc(7.0F, 0.0F), fc(8.0F, 0.0F)};
    mkl_cimatcopy_batch('R', 'N', 2, 2, fc(1.0F, 0.0F), cim_batch, 2, 2, 2);
    ASSERT_TRUE(cabsf(cim_batch[7] - fc(8.0F, 0.0F)) < 1e-5F, "mkl_cimatcopy_batch");

    float _Complex cim_strided[10] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F), fc(0.0F, 0.0F),
                                      fc(5.0F, 0.0F), fc(6.0F, 0.0F), fc(7.0F, 0.0F), fc(8.0F, 0.0F), fc(0.0F, 0.0F)};
    mkl_cimatcopy_batch_strided('R', 'N', 2, 2, fc(1.0F, 0.0F), cim_strided, 2, 2, 5, 2);
    ASSERT_TRUE(cabsf(cim_strided[8] - fc(8.0F, 0.0F)) < 1e-5F, "mkl_cimatcopy_batch_strided");

    float _Complex ca[4] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F)};
    float _Complex cb[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    mkl_comatcopy('R', 'N', 2, 2, fc(1.0F, 0.0F), ca, 2, cb, 2);
    ASSERT_TRUE(cabsf(cb[3] - fc(4.0F, 0.0F)) < 1e-5F, "mkl_comatcopy");

    float _Complex cb2[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    mkl_comatcopy2('R', 'N', 2, 2, fc(1.0F, 0.0F), ca, 2, 1, cb2, 2, 1);
    ASSERT_TRUE(cabsf(cb2[2] - fc(3.0F, 0.0F)) < 1e-5F, "mkl_comatcopy2");

    float _Complex ca_batch[8] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F),
                                  fc(5.0F, 0.0F), fc(6.0F, 0.0F), fc(7.0F, 0.0F), fc(8.0F, 0.0F)};
    float _Complex cb_batch[8] = {0.0F};
    mkl_comatcopy_batch('R', 'N', 2, 2, fc(1.0F, 0.0F), ca_batch, 2, cb_batch, 2, 2);
    ASSERT_TRUE(cabsf(cb_batch[7] - fc(8.0F, 0.0F)) < 1e-5F, "mkl_comatcopy_batch");

    float _Complex ca_batch_strided[10] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F), fc(0.0F, 0.0F),
                                           fc(5.0F, 0.0F), fc(6.0F, 0.0F), fc(7.0F, 0.0F), fc(8.0F, 0.0F), fc(0.0F, 0.0F)};
    float _Complex cb_batch_strided[10] = {0.0F};
    mkl_comatcopy_batch_strided('R', 'N', 2, 2, fc(1.0F, 0.0F), ca_batch_strided, 2, 5, cb_batch_strided, 2, 5, 2);
    ASSERT_TRUE(cabsf(cb_batch_strided[8] - fc(8.0F, 0.0F)) < 1e-5F, "mkl_comatcopy_batch_strided");

    float _Complex cc[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
    mkl_comatadd('R', 'N', 'N', 2, 2, fc(2.0F, 0.0F), ca, 2, fc(1.0F, 0.0F), ca, 2, cc, 2);
    ASSERT_TRUE(cabsf(cc[0] - fc(3.0F, 0.0F)) < 1e-5F, "mkl_comatadd");

    double _Complex zim[4] = {zc(1.0, 1.0), zc(2.0, -1.0), zc(3.0, 0.0), zc(4.0, 2.0)};
    mkl_zimatcopy('R', 'N', 2, 2, zc(2.0, 0.0), zim, 2, 2);
    ASSERT_TRUE(cabs(zim[0] - zc(2.0, 2.0)) < 1e-12, "mkl_zimatcopy");

    double _Complex zim_batch[8] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0),
                                    zc(5.0, 0.0), zc(6.0, 0.0), zc(7.0, 0.0), zc(8.0, 0.0)};
    mkl_zimatcopy_batch('R', 'N', 2, 2, zc(1.0, 0.0), zim_batch, 2, 2, 2);
    ASSERT_TRUE(cabs(zim_batch[7] - zc(8.0, 0.0)) < 1e-12, "mkl_zimatcopy_batch");

    double _Complex zim_strided[10] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0), zc(0.0, 0.0),
                                       zc(5.0, 0.0), zc(6.0, 0.0), zc(7.0, 0.0), zc(8.0, 0.0), zc(0.0, 0.0)};
    mkl_zimatcopy_batch_strided('R', 'N', 2, 2, zc(1.0, 0.0), zim_strided, 2, 2, 5, 2);
    ASSERT_TRUE(cabs(zim_strided[8] - zc(8.0, 0.0)) < 1e-12, "mkl_zimatcopy_batch_strided");

    double _Complex za[4] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0)};
    double _Complex zb[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
    mkl_zomatcopy('R', 'N', 2, 2, zc(1.0, 0.0), za, 2, zb, 2);
    ASSERT_TRUE(cabs(zb[3] - zc(4.0, 0.0)) < 1e-12, "mkl_zomatcopy");

    double _Complex zb2[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
    mkl_zomatcopy2('R', 'N', 2, 2, zc(1.0, 0.0), za, 2, 1, zb2, 2, 1);
    ASSERT_TRUE(cabs(zb2[2] - zc(3.0, 0.0)) < 1e-12, "mkl_zomatcopy2");

    double _Complex za_batch[8] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0),
                                   zc(5.0, 0.0), zc(6.0, 0.0), zc(7.0, 0.0), zc(8.0, 0.0)};
    double _Complex zb_batch[8] = {0.0};
    mkl_zomatcopy_batch('R', 'N', 2, 2, zc(1.0, 0.0), za_batch, 2, zb_batch, 2, 2);
    ASSERT_TRUE(cabs(zb_batch[7] - zc(8.0, 0.0)) < 1e-12, "mkl_zomatcopy_batch");

    double _Complex za_batch_strided[10] = {zc(1.0, 0.0), zc(2.0, 0.0), zc(3.0, 0.0), zc(4.0, 0.0), zc(0.0, 0.0),
                                            zc(5.0, 0.0), zc(6.0, 0.0), zc(7.0, 0.0), zc(8.0, 0.0), zc(0.0, 0.0)};
    double _Complex zb_batch_strided[10] = {0.0};
    mkl_zomatcopy_batch_strided('R', 'N', 2, 2, zc(1.0, 0.0), za_batch_strided, 2, 5, zb_batch_strided, 2, 5, 2);
    ASSERT_TRUE(cabs(zb_batch_strided[8] - zc(8.0, 0.0)) < 1e-12, "mkl_zomatcopy_batch_strided");

    double _Complex zc_out[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
    mkl_zomatadd('R', 'N', 'N', 2, 2, zc(2.0, 0.0), za, 2, zc(1.0, 0.0), za, 2, zc_out, 2);
    ASSERT_TRUE(cabs(zc_out[0] - zc(3.0, 0.0)) < 1e-12, "mkl_zomatadd");
}

static void test_quick_returns_are_no_ops(void) {
    TEST_CASE("mkl matcopy quick-return paths are no-ops");

    float sim[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    mkl_simatcopy('R', 'N', 0, 2, 2.0F, sim, 2, 2);
    ASSERT_TRUE(compare_float_array(sim, (float[4]){1.0F, 2.0F, 3.0F, 4.0F}, 4, 0.0F), "mkl_simatcopy zero rows no-op");

    double a_batch[8] = {1.0, 2.0, 3.0, 4.0, 10.0, 20.0, 30.0, 40.0};
    double b_batch[8] = {9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.0, 2.0};
    mkl_domatcopy_batch('R', 'N', 2, 2, 1.0, a_batch, 2, b_batch, 2, 0);
    ASSERT_TRUE(compare_double_array(b_batch, (double[8]){9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.0, 2.0}, 8, 0.0),
                "mkl_domatcopy_batch zero batch no-op");

    float _Complex cim_strided[10] = {fc(1.0F, 0.0F), fc(2.0F, 0.0F), fc(3.0F, 0.0F), fc(4.0F, 0.0F), fc(9.0F, 1.0F),
                                      fc(5.0F, 0.0F), fc(6.0F, 0.0F), fc(7.0F, 0.0F), fc(8.0F, 0.0F), fc(8.0F, -1.0F)};
    mkl_cimatcopy_batch_strided('R', 'N', 2, 2, fc(1.0F, 0.0F), cim_strided, 2, 2, 5, 0);
    ASSERT_TRUE(cabsf(cim_strided[4] - fc(9.0F, 1.0F)) < 1e-5F, "mkl_cimatcopy_batch_strided zero batch guard 0");
    ASSERT_TRUE(cabsf(cim_strided[9] - fc(8.0F, -1.0F)) < 1e-5F, "mkl_cimatcopy_batch_strided zero batch guard 1");

    double add_a[4] = {1.0, 2.0, 3.0, 4.0};
    double add_b[4] = {5.0, 6.0, 7.0, 8.0};
    double add_c[4] = {9.0, 8.0, 7.0, 6.0};
    mkl_domatadd('R', 'N', 'N', 0, 2, 2.0, add_a, 2, 3.0, add_b, 2, add_c, 2);
    ASSERT_TRUE(compare_double_array(add_c, (double[4]){9.0, 8.0, 7.0, 6.0}, 4, 0.0), "mkl_domatadd zero rows no-op");
}

int main(void) {
    TEST_SUITE("mkl_matcopy_ext_basic");
    test_float_symbols();
    test_double_symbols();
    test_complex_symbols();
    test_quick_returns_are_no_ops();
    print_test_summary("mkl_matcopy_ext_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
