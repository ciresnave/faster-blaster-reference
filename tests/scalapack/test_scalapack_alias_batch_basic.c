#include "../test_common.h"

#include <math.h>
#include <string.h>

extern void psiamax_(int *n, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
extern void psiamax(int *n, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
extern void pdiamax_(int *n, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
extern void pdiamax(int *n, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
extern void pciamax_(int *n, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pciamax(int *n, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pziamax_(int *n, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pziamax(int *n, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

extern void psrot_(int *n, float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy,
                   int *descy, int *incy, float *c, float *s);
extern void psrot(int *n, float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy,
                  int *descy, int *incy, float *c, float *s);
extern void pdrot_(int *n, double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy,
                   int *descy, int *incy, double *c, double *s);
extern void pdrot(int *n, double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy,
                  int *descy, int *incy, double *c, double *s);

extern void pslacpy_(const char *uplo, int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *b,
                     int *ib, int *jb, int *descb);
extern void pslacpy(const char *uplo, int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *b,
                    int *ib, int *jb, int *descb);
extern void pdlacpy_(const char *uplo, int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *b,
                     int *ib, int *jb, int *descb);
extern void pdlacpy(const char *uplo, int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *b,
                    int *ib, int *jb, int *descb);

extern void pslaset_(const char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *ia, int *ja,
                     int *desca);
extern void pslaset(const char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *ia, int *ja,
                    int *desca);
extern void pdlaset_(const char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *ia, int *ja,
                     int *desca);
extern void pdlaset(const char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *ia, int *ja,
                    int *desca);
extern void pclaset_(const char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta,
                     float _Complex *a, int *ia, int *ja, int *desca);
extern void pclaset(const char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta,
                    float _Complex *a, int *ia, int *ja, int *desca);
extern void pzlaset_(const char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta,
                     double _Complex *a, int *ia, int *ja, int *desca);
extern void pzlaset(const char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta,
                    double _Complex *a, int *ia, int *ja, int *desca);

extern float pslangb_(const char *norm, int *n, int *kl, int *ku, const float *ab, int *jab, int *descab,
                      float *work);
extern float pslangb(const char *norm, int *n, int *kl, int *ku, const float *ab, int *jab, int *descab,
                     float *work);
extern double pdlangb_(const char *norm, int *n, int *kl, int *ku, const double *ab, int *jab, int *descab,
                       double *work);
extern double pdlangb(const char *norm, int *n, int *kl, int *ku, const double *ab, int *jab, int *descab,
                      double *work);

extern float pslange_(const char *norm, int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *work);
extern float pslange(const char *norm, int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *work);
extern double pdlange_(const char *norm, int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                       double *work);
extern double pdlange(const char *norm, int *m, int *n, const double *a, int *ia, int *ja, int *desca,
                      double *work);

extern float pslanhs_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca, float *work);
extern float pslanhs(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca, float *work);
extern double pdlanhs_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca, double *work);
extern double pdlanhs(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca, double *work);

extern float pslansy_(const char *norm, const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca,
                      float *work);
extern float pslansy(const char *norm, const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca,
                     float *work);
extern double pdlansy_(const char *norm, const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca,
                       double *work);
extern double pdlansy(const char *norm, const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca,
                      double *work);

extern float pslantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float *ab,
                      int *jab, int *descab, float *work);
extern float pslantb(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float *ab,
                     int *jab, int *descab, float *work);
extern double pdlantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const double *ab,
                       int *jab, int *descab, double *work);
extern double pdlantb(const char *norm, const char *uplo, const char *diag, int *n, int *k, const double *ab,
                      int *jab, int *descab, double *work);

extern float pslantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const float *a,
                      int *ia, int *ja, int *desca, float *work);
extern float pslantr(const char *norm, const char *uplo, const char *diag, int *m, int *n, const float *a, int *ia,
                     int *ja, int *desca, float *work);
extern double pdlantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const double *a,
                       int *ia, int *ja, int *desca, double *work);
extern double pdlantr(const char *norm, const char *uplo, const char *diag, int *m, int *n, const double *a,
                      int *ia, int *ja, int *desca, double *work);

extern void pslap2d_(int *m, int *n, const float *a, int *lda, float *b, int *ib, int *jb, int *descb);
extern void pslap2d(int *m, int *n, const float *a, int *lda, float *b, int *ib, int *jb, int *descb);
extern void pdlap2d_(int *m, int *n, const double *a, int *lda, double *b, int *ib, int *jb, int *descb);
extern void pdlap2d(int *m, int *n, const double *a, int *lda, double *b, int *ib, int *jb, int *descb);

extern void pslap2e_(int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb,
                     int *descb, int *info);
extern void pslap2e(int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb,
                    int *descb, int *info);
extern void pdlap2e_(int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb,
                     int *descb, int *info);
extern void pdlap2e(int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb,
                    int *descb, int *info);

extern void pslapiv_(int *forwrd, int *m, int *n, float *x, int *ix, int *jx, int *descx, int *ipiv,
                     int *descipiv);
extern void pslapiv(int *forwrd, int *m, int *n, float *x, int *ix, int *jx, int *descx, int *ipiv,
                    int *descipiv);
extern void pdlapiv_(int *forwrd, int *m, int *n, double *x, int *ix, int *jx, int *descx, int *ipiv,
                     int *descipiv);
extern void pdlapiv(int *forwrd, int *m, int *n, double *x, int *ix, int *jx, int *descx, int *ipiv,
                    int *descipiv);

extern void pslarf_(const char *side, int *m, int *n, const float *v, int *iv, int *jv, int *descv, int *incv,
                    const float *tau, float *c, int *ic, int *jc, int *descc, float *work);
extern void pslarf(const char *side, int *m, int *n, const float *v, int *iv, int *jv, int *descv, int *incv,
                   const float *tau, float *c, int *ic, int *jc, int *descc, float *work);
extern void pdlarf_(const char *side, int *m, int *n, const double *v, int *iv, int *jv, int *descv, int *incv,
                    const double *tau, double *c, int *ic, int *jc, int *descc, double *work);
extern void pdlarf(const char *side, int *m, int *n, const double *v, int *iv, int *jv, int *descv, int *incv,
                   const double *tau, double *c, int *ic, int *jc, int *descc, double *work);

extern void pslarfb_(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                     int *k, const float *v, int *iv, int *jv, int *descv, const float *t, int *it, int *jt,
                     int *desct, float *c, int *ic, int *jc, int *descc, float *work, int *ldwork);
extern void pslarfb(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                    int *k, const float *v, int *iv, int *jv, int *descv, const float *t, int *it, int *jt,
                    int *desct, float *c, int *ic, int *jc, int *descc, float *work, int *ldwork);
extern void pdlarfb_(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                     int *k, const double *v, int *iv, int *jv, int *descv, const double *t, int *it, int *jt,
                     int *desct, double *c, int *ic, int *jc, int *descc, double *work, int *ldwork);
extern void pdlarfb(const char *side, const char *trans, const char *direct, const char *storev, int *m, int *n,
                    int *k, const double *v, int *iv, int *jv, int *descv, const double *t, int *it, int *jt,
                    int *desct, double *c, int *ic, int *jc, int *descc, double *work, int *ldwork);

extern void pslarfg_(int *n, float *alpha, int *iax, int *jax, float *x, int *ix, int *jx, int *descx,
                     int *incx, float *tau);
extern void pslarfg(int *n, float *alpha, int *iax, int *jax, float *x, int *ix, int *jx, int *descx, int *incx,
                    float *tau);
extern void pdlarfg_(int *n, double *alpha, int *iax, int *jax, double *x, int *ix, int *jx, int *descx,
                     int *incx, double *tau);
extern void pdlarfg(int *n, double *alpha, int *iax, int *jax, double *x, int *ix, int *jx, int *descx, int *incx,
                    double *tau);

extern void pslarft_(const char *direct, const char *storev, int *n, int *k, const float *v, int *iv, int *jv,
                     int *descv, const float *tau, float *t, int *it, int *jt, int *desct);
extern void pslarft(const char *direct, const char *storev, int *n, int *k, const float *v, int *iv, int *jv,
                    int *descv, const float *tau, float *t, int *it, int *jt, int *desct);
extern void pdlarft_(const char *direct, const char *storev, int *n, int *k, const double *v, int *iv, int *jv,
                     int *descv, const double *tau, double *t, int *it, int *jt, int *desct);
extern void pdlarft(const char *direct, const char *storev, int *n, int *k, const double *v, int *iv, int *jv,
                    int *descv, const double *tau, double *t, int *it, int *jt, int *desct);

extern void pslartg_(float *f, float *g, float *cs, float *sn, float *r, int *ictxt);
extern void pslartg(float *f, float *g, float *cs, float *sn, float *r, int *ictxt);
extern void pdlartg_(double *f, double *g, double *cs, double *sn, double *r, int *ictxt);
extern void pdlartg(double *f, double *g, double *cs, double *sn, double *r, int *ictxt);

extern void pslascl_(const char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float *a,
                     int *ia, int *ja, int *desca, int *info);
extern void pslascl(const char *type, int *kl, int *ku, float *cfrom, float *cto, int *m, int *n, float *a,
                    int *ia, int *ja, int *desca, int *info);
extern void pdlascl_(const char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double *a,
                     int *ia, int *ja, int *desca, int *info);
extern void pdlascl(const char *type, int *kl, int *ku, double *cfrom, double *cto, int *m, int *n, double *a,
                    int *ia, int *ja, int *desca, int *info);

extern void pslauum_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
extern void pslauum(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
extern void pdlauum_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
extern void pdlauum(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);

extern void psorglq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work,
                     int *lwork, int *info);
extern void psorglq(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work,
                    int *lwork, int *info);
extern void psorgql_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work,
                     int *lwork, int *info);
extern void psorgql(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work,
                    int *lwork, int *info);
extern void psorgrq_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work,
                     int *lwork, int *info);
extern void psorgrq(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work,
                    int *lwork, int *info);
extern void pdorglq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                     double *work, int *lwork, int *info);
extern void pdorglq(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                    double *work, int *lwork, int *info);
extern void pdorgql_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                     double *work, int *lwork, int *info);
extern void pdorgql(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                    double *work, int *lwork, int *info);
extern void pdorgrq_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                     double *work, int *lwork, int *info);
extern void pdorgrq(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau,
                    double *work, int *lwork, int *info);

extern void psormlq_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                     int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork,
                     int *info);
extern void psormlq(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                    int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork,
                    int *info);
extern void psormql_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                     int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork,
                     int *info);
extern void psormql(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                    int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork,
                    int *info);
extern void psormrq_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                     int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork,
                     int *info);
extern void psormrq(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja,
                    int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork,
                    int *info);
extern void pdormlq_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work,
                     int *lwork, int *info);
extern void pdormlq(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja,
                    int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work,
                    int *lwork, int *info);
extern void pdormql_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work,
                     int *lwork, int *info);
extern void pdormql(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja,
                    int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work,
                    int *lwork, int *info);
extern void pdormrq_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia,
                     int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work,
                     int *lwork, int *info);
extern void pdormrq(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja,
                    int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work,
                    int *lwork, int *info);

static void fill_desc(int *desc, int base) {
    for (int i = 0; i < 9; ++i) {
        desc[i] = base + i;
    }
}

static float _Complex c32(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double _Complex c64(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void assert_c32_array_eq(const float _Complex *actual, const float _Complex *expected, int count, float tol,
                                const char *label) {
    for (int i = 0; i < count; ++i) {
        ASSERT_EQ_FLT(crealf(actual[i]), crealf(expected[i]), tol, label);
        ASSERT_EQ_FLT(cimagf(actual[i]), cimagf(expected[i]), tol, label);
    }
}

static void assert_c64_array_eq(const double _Complex *actual, const double _Complex *expected, int count,
                                double tol, const char *label) {
    for (int i = 0; i < count; ++i) {
        ASSERT_EQ_DBL(creal(actual[i]), creal(expected[i]), tol, label);
        ASSERT_EQ_DBL(cimag(actual[i]), cimag(expected[i]), tol, label);
    }
}

static void test_piamax_aliases_match_underscore(void) {
    TEST_CASE("predictable p?iamax aliases match underscore exports");

    int n = 3, one = 1, ix = 1, jx = 1;
    int descx[9] = {0};
    int direct_index = 0;
    int alias_index = 0;
    float sx[3] = {-1.0F, 5.0F, -3.0F};
    double dx[3] = {-1.0, 5.0, -3.0};
    float _Complex cx[3] = {c32(1.0F, 1.0F), c32(3.0F, 0.0F), c32(1.0F, 4.0F)};
    double _Complex zx[3] = {c64(1.0, 1.0), c64(3.0, 0.0), c64(1.0, 4.0)};

    psiamax_(&n, &direct_index, sx, &ix, &jx, descx, &one);
    psiamax(&n, &alias_index, sx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(alias_index, direct_index, "psiamax index");

    pdiamax_(&n, &direct_index, dx, &ix, &jx, descx, &one);
    pdiamax(&n, &alias_index, dx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(alias_index, direct_index, "pdiamax index");

    pciamax_(&n, &direct_index, cx, &ix, &jx, descx, &one);
    pciamax(&n, &alias_index, cx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(alias_index, direct_index, "pciamax index");

    pziamax_(&n, &direct_index, zx, &ix, &jx, descx, &one);
    pziamax(&n, &alias_index, zx, &ix, &jx, descx, &one);
    ASSERT_EQ_INT(alias_index, direct_index, "pziamax index");
}

static void test_prot_aliases_match_underscore(void) {
    TEST_CASE("predictable psrot/pdrot aliases match underscore exports");

    int n = 2, one = 1, ix = 1, jx = 1, iy = 1, jy = 1;
    int descx[9] = {0}, descy[9] = {0};
    float direct_sx[2] = {1.0F, 2.0F}, direct_sy[2] = {3.0F, 4.0F};
    float alias_sx[2] = {1.0F, 2.0F}, alias_sy[2] = {3.0F, 4.0F};
    double direct_dx[2] = {1.0, 2.0}, direct_dy[2] = {3.0, 4.0};
    double alias_dx[2] = {1.0, 2.0}, alias_dy[2] = {3.0, 4.0};
    float c = 0.0F, s = 1.0F;
    double cd = 0.0, sd = 1.0;

    psrot_(&n, direct_sx, &ix, &jx, descx, &one, direct_sy, &iy, &jy, descy, &one, &c, &s);
    psrot(&n, alias_sx, &ix, &jx, descx, &one, alias_sy, &iy, &jy, descy, &one, &c, &s);
    ASSERT_TRUE(compare_float_array_ieee(alias_sx, direct_sx, 2, 1.0e-6F), "psrot x");
    ASSERT_TRUE(compare_float_array_ieee(alias_sy, direct_sy, 2, 1.0e-6F), "psrot y");

    pdrot_(&n, direct_dx, &ix, &jx, descx, &one, direct_dy, &iy, &jy, descy, &one, &cd, &sd);
    pdrot(&n, alias_dx, &ix, &jx, descx, &one, alias_dy, &iy, &jy, descy, &one, &cd, &sd);
    ASSERT_TRUE(compare_double_array_ieee(alias_dx, direct_dx, 2, 1.0e-12), "pdrot x");
    ASSERT_TRUE(compare_double_array_ieee(alias_dy, direct_dy, 2, 1.0e-12), "pdrot y");
}

static void test_placpy_aliases_match_underscore(void) {
    TEST_CASE("predictable p?lacpy aliases match underscore exports");

    int m = 2, n = 2, ia = 1, ja = 1, ib = 1, jb = 1;
    int desca[9] = {0}, descb[9] = {0};
    float a_s[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float direct_b_s[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float alias_b_s[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    double a_d[4] = {1.0, 2.0, 3.0, 4.0};
    double direct_b_d[4] = {0.0, 0.0, 0.0, 0.0};
    double alias_b_d[4] = {0.0, 0.0, 0.0, 0.0};

    pslacpy_("A", &m, &n, a_s, &ia, &ja, desca, direct_b_s, &ib, &jb, descb);
    pslacpy("A", &m, &n, a_s, &ia, &ja, desca, alias_b_s, &ib, &jb, descb);
    ASSERT_TRUE(compare_float_array_ieee(alias_b_s, direct_b_s, 4, 1.0e-6F), "pslacpy b");

    pdlacpy_("A", &m, &n, a_d, &ia, &ja, desca, direct_b_d, &ib, &jb, descb);
    pdlacpy("A", &m, &n, a_d, &ia, &ja, desca, alias_b_d, &ib, &jb, descb);
    ASSERT_TRUE(compare_double_array_ieee(alias_b_d, direct_b_d, 4, 1.0e-12), "pdlacpy b");
}

static void test_plaset_aliases_match_underscore(void) {
    TEST_CASE("predictable p?laset aliases match underscore exports");

    int m = 2, n = 2, ia = 1, ja = 1;
    int desca[9] = {0};
    float alpha_s = -1.0F, beta_s = 3.0F;
    double alpha_d = -1.0, beta_d = 3.0;
    float _Complex alpha_c = c32(-1.0F, 0.5F), beta_c = c32(3.0F, -0.25F);
    double _Complex alpha_z = c64(-1.0, 0.5), beta_z = c64(3.0, -0.25);
    float direct_s[4] = {9.0F, 9.0F, 9.0F, 9.0F}, alias_s[4] = {9.0F, 9.0F, 9.0F, 9.0F};
    double direct_d[4] = {9.0, 9.0, 9.0, 9.0}, alias_d[4] = {9.0, 9.0, 9.0, 9.0};
    float _Complex direct_c[4] = {c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F)};
    float _Complex alias_c[4] = {c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F), c32(9.0F, 0.0F)};
    double _Complex direct_z[4] = {c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0)};
    double _Complex alias_z[4] = {c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0), c64(9.0, 0.0)};

    pslaset_("A", &m, &n, &alpha_s, &beta_s, direct_s, &ia, &ja, desca);
    pslaset("A", &m, &n, &alpha_s, &beta_s, alias_s, &ia, &ja, desca);
    ASSERT_TRUE(compare_float_array_ieee(alias_s, direct_s, 4, 1.0e-6F), "pslaset a");

    pdlaset_("A", &m, &n, &alpha_d, &beta_d, direct_d, &ia, &ja, desca);
    pdlaset("A", &m, &n, &alpha_d, &beta_d, alias_d, &ia, &ja, desca);
    ASSERT_TRUE(compare_double_array_ieee(alias_d, direct_d, 4, 1.0e-12), "pdlaset a");

    pclaset_("A", &m, &n, &alpha_c, &beta_c, direct_c, &ia, &ja, desca);
    pclaset("A", &m, &n, &alpha_c, &beta_c, alias_c, &ia, &ja, desca);
    assert_c32_array_eq(alias_c, direct_c, 4, 1.0e-6F, "pclaset a");

    pzlaset_("A", &m, &n, &alpha_z, &beta_z, direct_z, &ia, &ja, desca);
    pzlaset("A", &m, &n, &alpha_z, &beta_z, alias_z, &ia, &ja, desca);
    assert_c64_array_eq(alias_z, direct_z, 4, 1.0e-12, "pzlaset a");
}

static void test_plan_aliases_match_underscore(void) {
    TEST_CASE("predictable p?lan* aliases match underscore exports");

    char norm = '1';
    char uplo = 'U';
    char diag = 'N';
    int m = 2, n = 2, ia = 1, ja = 1, kl = 1, ku = 0, jab = 1;
    int desca[9], descab[9];
    float work_s[2] = {0.0F, 0.0F};
    float work_s_alias[2] = {0.0F, 0.0F};
    double work_d[2] = {0.0, 0.0};
    double work_d_alias[2] = {0.0, 0.0};
    float a_s[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    double a_d[4] = {1.0, 2.0, 3.0, 4.0};
    float hess_s[4] = {1.0F, 2.0F, 0.0F, 4.0F};
    double hess_d[4] = {1.0, 2.0, 0.0, 4.0};
    float sym_s[4] = {1.0F, 2.0F, 2.0F, 4.0F};
    double sym_d[4] = {1.0, 2.0, 2.0, 4.0};
    float tri_s[4] = {1.0F, 0.0F, 2.0F, 3.0F};
    double tri_d[4] = {1.0, 0.0, 2.0, 3.0};
    float band_s[4] = {1.0F, 2.0F, 3.0F, 0.0F};
    double band_d[4] = {1.0, 2.0, 3.0, 0.0};
    float tb_s[4] = {0.0F, 1.0F, 2.0F, 3.0F};
    double tb_d[4] = {0.0, 1.0, 2.0, 3.0};

    fill_desc(desca, 1000);
    fill_desc(descab, 1100);

    ASSERT_EQ_FLT(pslange(&norm, &m, &n, a_s, &ia, &ja, desca, work_s_alias),
                  pslange_(&norm, &m, &n, a_s, &ia, &ja, desca, work_s), 1.0e-6F, "pslange");
    ASSERT_EQ_DBL(pdlange(&norm, &m, &n, a_d, &ia, &ja, desca, work_d_alias),
                  pdlange_(&norm, &m, &n, a_d, &ia, &ja, desca, work_d), 1.0e-12, "pdlange");

    ASSERT_EQ_FLT(pslangb(&norm, &n, &kl, &ku, band_s, &jab, descab, work_s_alias),
                  pslangb_(&norm, &n, &kl, &ku, band_s, &jab, descab, work_s), 1.0e-6F, "pslangb");
    ASSERT_EQ_DBL(pdlangb(&norm, &n, &kl, &ku, band_d, &jab, descab, work_d_alias),
                  pdlangb_(&norm, &n, &kl, &ku, band_d, &jab, descab, work_d), 1.0e-12, "pdlangb");

    ASSERT_EQ_FLT(pslanhs(&norm, &n, hess_s, &ia, &ja, desca, work_s_alias),
                  pslanhs_(&norm, &n, hess_s, &ia, &ja, desca, work_s), 1.0e-6F, "pslanhs");
    ASSERT_EQ_DBL(pdlanhs(&norm, &n, hess_d, &ia, &ja, desca, work_d_alias),
                  pdlanhs_(&norm, &n, hess_d, &ia, &ja, desca, work_d), 1.0e-12, "pdlanhs");

    ASSERT_EQ_FLT(pslansy(&norm, &uplo, &n, sym_s, &ia, &ja, desca, work_s_alias),
                  pslansy_(&norm, &uplo, &n, sym_s, &ia, &ja, desca, work_s), 1.0e-6F, "pslansy");
    ASSERT_EQ_DBL(pdlansy(&norm, &uplo, &n, sym_d, &ia, &ja, desca, work_d_alias),
                  pdlansy_(&norm, &uplo, &n, sym_d, &ia, &ja, desca, work_d), 1.0e-12, "pdlansy");

    ASSERT_EQ_FLT(pslantb(&norm, &uplo, &diag, &n, &kl, tb_s, &jab, descab, work_s_alias),
                  pslantb_(&norm, &uplo, &diag, &n, &kl, tb_s, &jab, descab, work_s), 1.0e-6F, "pslantb");
    ASSERT_EQ_DBL(pdlantb(&norm, &uplo, &diag, &n, &kl, tb_d, &jab, descab, work_d_alias),
                  pdlantb_(&norm, &uplo, &diag, &n, &kl, tb_d, &jab, descab, work_d), 1.0e-12, "pdlantb");

    ASSERT_EQ_FLT(pslantr(&norm, &uplo, &diag, &m, &n, tri_s, &ia, &ja, desca, work_s_alias),
                  pslantr_(&norm, &uplo, &diag, &m, &n, tri_s, &ia, &ja, desca, work_s), 1.0e-6F, "pslantr");
    ASSERT_EQ_DBL(pdlantr(&norm, &uplo, &diag, &m, &n, tri_d, &ia, &ja, desca, work_d_alias),
                  pdlantr_(&norm, &uplo, &diag, &m, &n, tri_d, &ia, &ja, desca, work_d), 1.0e-12, "pdlantr");
}

static void test_plap_aliases_match_underscore(void) {
    TEST_CASE("predictable p?lap* aliases match underscore exports");

    int m = 2, n = 2, lda = 2, ia = 1, ja = 1, ib = 1, jb = 1;
    int desca[9], descb[9], descipiv[9], ix = 1, jx = 1, forward = 1;
    int info_direct = -1, info_alias = -1;
    float a_s[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float direct_b_s[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float alias_b_s[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    double a_d[4] = {1.0, 2.0, 3.0, 4.0};
    double direct_b_d[4] = {0.0, 0.0, 0.0, 0.0};
    double alias_b_d[4] = {0.0, 0.0, 0.0, 0.0};
    float direct_x_s[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float alias_x_s[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    double direct_x_d[4] = {1.0, 2.0, 3.0, 4.0};
    double alias_x_d[4] = {1.0, 2.0, 3.0, 4.0};
    int direct_ipiv[2] = {2, 1};
    int alias_ipiv[2] = {2, 1};

    fill_desc(desca, 1200);
    fill_desc(descb, 1300);
    fill_desc(descipiv, 1400);

    pslap2d_(&m, &n, a_s, &lda, direct_b_s, &ib, &jb, descb);
    pslap2d(&m, &n, a_s, &lda, alias_b_s, &ib, &jb, descb);
    ASSERT_TRUE(compare_float_array_ieee(alias_b_s, direct_b_s, 4, 1.0e-6F), "pslap2d b");

    pdlap2d_(&m, &n, a_d, &lda, direct_b_d, &ib, &jb, descb);
    pdlap2d(&m, &n, a_d, &lda, alias_b_d, &ib, &jb, descb);
    ASSERT_TRUE(compare_double_array_ieee(alias_b_d, direct_b_d, 4, 1.0e-12), "pdlap2d b");

    pslap2e_(&m, &n, a_s, &ia, &ja, desca, direct_b_s, &ib, &jb, descb, &info_direct);
    pslap2e(&m, &n, a_s, &ia, &ja, desca, alias_b_s, &ib, &jb, descb, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pslap2e info");
    ASSERT_TRUE(compare_float_array_ieee(alias_b_s, direct_b_s, 4, 1.0e-6F), "pslap2e b");

    pdlap2e_(&m, &n, a_d, &ia, &ja, desca, direct_b_d, &ib, &jb, descb, &info_direct);
    pdlap2e(&m, &n, a_d, &ia, &ja, desca, alias_b_d, &ib, &jb, descb, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdlap2e info");
    ASSERT_TRUE(compare_double_array_ieee(alias_b_d, direct_b_d, 4, 1.0e-12), "pdlap2e b");

    pslapiv_(&forward, &m, &n, direct_x_s, &ix, &jx, desca, direct_ipiv, descipiv);
    pslapiv(&forward, &m, &n, alias_x_s, &ix, &jx, desca, alias_ipiv, descipiv);
    ASSERT_TRUE(compare_float_array_ieee(alias_x_s, direct_x_s, 4, 1.0e-6F), "pslapiv x");

    pdlapiv_(&forward, &m, &n, direct_x_d, &ix, &jx, desca, direct_ipiv, descipiv);
    pdlapiv(&forward, &m, &n, alias_x_d, &ix, &jx, desca, alias_ipiv, descipiv);
    ASSERT_TRUE(compare_double_array_ieee(alias_x_d, direct_x_d, 4, 1.0e-12), "pdlapiv x");
}

static void test_plar_aliases_match_underscore(void) {
    TEST_CASE("predictable p?lar* aliases match underscore exports");

    char side = 'L', trans = 'N', direct = 'F', storev = 'C';
    int m = 2, n = 2, k = 1, iv = 1, jv = 1, it = 1, jt = 1, ic = 1, jc = 1, ldwork = 1;
    int descv[9], desct[9], descc[9], incv = 1, iax = 1, jax = 1, ix = 1, jx = 1, descx[9] = {0};
    float v_s[2] = {1.0F, 0.5F};
    double v_d[2] = {1.0, 0.5};
    float tau_s = 0.25F;
    double tau_d = 0.25;
    float direct_c_s[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float alias_c_s[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    double direct_c_d[4] = {1.0, 2.0, 3.0, 4.0};
    double alias_c_d[4] = {1.0, 2.0, 3.0, 4.0};
    float work_s[2] = {0.0F, 0.0F};
    float work_s_alias[2] = {0.0F, 0.0F};
    double work_d[2] = {0.0, 0.0};
    double work_d_alias[2] = {0.0, 0.0};
    float t_s[1] = {0.5F};
    double t_d[1] = {0.5};
    float direct_t_s[1] = {0.0F}, alias_t_s[1] = {0.0F};
    double direct_t_d[1] = {0.0}, alias_t_d[1] = {0.0};
    float direct_alpha_s = 4.0F, alias_alpha_s = 4.0F, direct_tau_s = 0.0F, alias_tau_s = 0.0F;
    double direct_alpha_d = 4.0, alias_alpha_d = 4.0, direct_tau_d = 0.0, alias_tau_d = 0.0;
    float direct_x_s[2] = {3.0F, 0.0F}, alias_x_s[2] = {3.0F, 0.0F};
    double direct_x_d[2] = {3.0, 0.0}, alias_x_d[2] = {3.0, 0.0};
    float direct_c_fb_s[1] = {3.0F}, alias_c_fb_s[1] = {3.0F}, direct_work_fb_s[1] = {0.0F}, alias_work_fb_s[1] = {0.0F};
    double direct_c_fb_d[1] = {3.0}, alias_c_fb_d[1] = {3.0}, direct_work_fb_d[1] = {0.0}, alias_work_fb_d[1] = {0.0};

    fill_desc(descv, 1500);
    fill_desc(desct, 1600);
    fill_desc(descc, 1700);

    pslarf_(&side, &m, &n, v_s, &iv, &jv, descv, &incv, &tau_s, direct_c_s, &ic, &jc, descc, work_s);
    pslarf(&side, &m, &n, v_s, &iv, &jv, descv, &incv, &tau_s, alias_c_s, &ic, &jc, descc, work_s_alias);
    ASSERT_TRUE(compare_float_array_ieee(alias_c_s, direct_c_s, 4, 1.0e-6F), "pslarf c");

    pdlarf_(&side, &m, &n, v_d, &iv, &jv, descv, &incv, &tau_d, direct_c_d, &ic, &jc, descc, work_d);
    pdlarf(&side, &m, &n, v_d, &iv, &jv, descv, &incv, &tau_d, alias_c_d, &ic, &jc, descc, work_d_alias);
    ASSERT_TRUE(compare_double_array_ieee(alias_c_d, direct_c_d, 4, 1.0e-12), "pdlarf c");

    pslarfb_(&side, &trans, &direct, &storev, &k, &k, &k, v_s, &iv, &jv, descv, t_s, &it, &jt, desct,
             direct_c_fb_s, &ic, &jc, descc, direct_work_fb_s, &ldwork);
    pslarfb(&side, &trans, &direct, &storev, &k, &k, &k, v_s, &iv, &jv, descv, t_s, &it, &jt, desct,
            alias_c_fb_s, &ic, &jc, descc, alias_work_fb_s, &ldwork);
    ASSERT_TRUE(compare_float_array_ieee(alias_c_fb_s, direct_c_fb_s, 1, 1.0e-6F), "pslarfb c");

    pdlarfb_(&side, &trans, &direct, &storev, &k, &k, &k, v_d, &iv, &jv, descv, t_d, &it, &jt, desct,
             direct_c_fb_d, &ic, &jc, descc, direct_work_fb_d, &ldwork);
    pdlarfb(&side, &trans, &direct, &storev, &k, &k, &k, v_d, &iv, &jv, descv, t_d, &it, &jt, desct,
            alias_c_fb_d, &ic, &jc, descc, alias_work_fb_d, &ldwork);
    ASSERT_TRUE(compare_double_array_ieee(alias_c_fb_d, direct_c_fb_d, 1, 1.0e-12), "pdlarfb c");

    pslarfg_(&m, &direct_alpha_s, &iax, &jax, direct_x_s, &ix, &jx, descx, &incv, &direct_tau_s);
    pslarfg(&m, &alias_alpha_s, &iax, &jax, alias_x_s, &ix, &jx, descx, &incv, &alias_tau_s);
    ASSERT_EQ_FLT(alias_alpha_s, direct_alpha_s, 1.0e-6F, "pslarfg alpha");
    ASSERT_EQ_FLT(alias_tau_s, direct_tau_s, 1.0e-6F, "pslarfg tau");
    ASSERT_TRUE(compare_float_array_ieee(alias_x_s, direct_x_s, 2, 1.0e-6F), "pslarfg x");

    pdlarfg_(&m, &direct_alpha_d, &iax, &jax, direct_x_d, &ix, &jx, descx, &incv, &direct_tau_d);
    pdlarfg(&m, &alias_alpha_d, &iax, &jax, alias_x_d, &ix, &jx, descx, &incv, &alias_tau_d);
    ASSERT_EQ_DBL(alias_alpha_d, direct_alpha_d, 1.0e-12, "pdlarfg alpha");
    ASSERT_EQ_DBL(alias_tau_d, direct_tau_d, 1.0e-12, "pdlarfg tau");
    ASSERT_TRUE(compare_double_array_ieee(alias_x_d, direct_x_d, 2, 1.0e-12), "pdlarfg x");

    pslarft_(&direct, &storev, &m, &k, v_s, &iv, &jv, descv, &tau_s, direct_t_s, &it, &jt, desct);
    pslarft(&direct, &storev, &m, &k, v_s, &iv, &jv, descv, &tau_s, alias_t_s, &it, &jt, desct);
    ASSERT_TRUE(compare_float_array_ieee(alias_t_s, direct_t_s, 1, 1.0e-6F), "pslarft t");

    pdlarft_(&direct, &storev, &m, &k, v_d, &iv, &jv, descv, &tau_d, direct_t_d, &it, &jt, desct);
    pdlarft(&direct, &storev, &m, &k, v_d, &iv, &jv, descv, &tau_d, alias_t_d, &it, &jt, desct);
    ASSERT_TRUE(compare_double_array_ieee(alias_t_d, direct_t_d, 1, 1.0e-12), "pdlarft t");
}

static void test_plartg_lascl_and_lauum_aliases_match_underscore(void) {
    TEST_CASE("predictable p?lartg/p?lascl/p?lauum aliases match underscore exports");

    int ictxt = 0, m = 2, n = 2, kl = 0, ku = 0, ia = 1, ja = 1;
    int desca[9];
    int info_direct = -1, info_alias = -1;
    float direct_f = 3.0F, direct_g = 4.0F, alias_f = 3.0F, alias_g = 4.0F;
    float direct_cs = 0.0F, direct_sn = 0.0F, direct_r = 0.0F;
    float alias_cs = 0.0F, alias_sn = 0.0F, alias_r = 0.0F;
    double direct_fd = 3.0, direct_gd = 4.0, alias_fd = 3.0, alias_gd = 4.0;
    double direct_csd = 0.0, direct_snd = 0.0, direct_rd = 0.0;
    double alias_csd = 0.0, alias_snd = 0.0, alias_rd = 0.0;
    float cfrom_s = 2.0F, cto_s = 1.0F;
    double cfrom_d = 2.0, cto_d = 1.0;
    float direct_scale_s[4] = {2.0F, 4.0F, 6.0F, 8.0F};
    float alias_scale_s[4] = {2.0F, 4.0F, 6.0F, 8.0F};
    double direct_scale_d[4] = {2.0, 4.0, 6.0, 8.0};
    double alias_scale_d[4] = {2.0, 4.0, 6.0, 8.0};
    float direct_auum_s[4] = {1.0F, 0.0F, 2.0F, 3.0F};
    float alias_auum_s[4] = {1.0F, 0.0F, 2.0F, 3.0F};
    double direct_auum_d[4] = {1.0, 0.0, 2.0, 3.0};
    double alias_auum_d[4] = {1.0, 0.0, 2.0, 3.0};
    char type = 'G', uplo = 'U';

    fill_desc(desca, 1800);

    pslartg_(&direct_f, &direct_g, &direct_cs, &direct_sn, &direct_r, &ictxt);
    pslartg(&alias_f, &alias_g, &alias_cs, &alias_sn, &alias_r, &ictxt);
    ASSERT_EQ_FLT(alias_cs, direct_cs, 1.0e-6F, "pslartg cs");
    ASSERT_EQ_FLT(alias_sn, direct_sn, 1.0e-6F, "pslartg sn");
    ASSERT_EQ_FLT(alias_r, direct_r, 1.0e-6F, "pslartg r");

    pdlartg_(&direct_fd, &direct_gd, &direct_csd, &direct_snd, &direct_rd, &ictxt);
    pdlartg(&alias_fd, &alias_gd, &alias_csd, &alias_snd, &alias_rd, &ictxt);
    ASSERT_EQ_DBL(alias_csd, direct_csd, 1.0e-12, "pdlartg cs");
    ASSERT_EQ_DBL(alias_snd, direct_snd, 1.0e-12, "pdlartg sn");
    ASSERT_EQ_DBL(alias_rd, direct_rd, 1.0e-12, "pdlartg r");

    pslascl_(&type, &kl, &ku, &cfrom_s, &cto_s, &m, &n, direct_scale_s, &ia, &ja, desca, &info_direct);
    pslascl(&type, &kl, &ku, &cfrom_s, &cto_s, &m, &n, alias_scale_s, &ia, &ja, desca, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pslascl info");
    ASSERT_TRUE(compare_float_array_ieee(alias_scale_s, direct_scale_s, 4, 1.0e-6F), "pslascl a");

    pdlascl_(&type, &kl, &ku, &cfrom_d, &cto_d, &m, &n, direct_scale_d, &ia, &ja, desca, &info_direct);
    pdlascl(&type, &kl, &ku, &cfrom_d, &cto_d, &m, &n, alias_scale_d, &ia, &ja, desca, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdlascl info");
    ASSERT_TRUE(compare_double_array_ieee(alias_scale_d, direct_scale_d, 4, 1.0e-12), "pdlascl a");

    pslauum_(&uplo, &m, direct_auum_s, &ia, &ja, desca, &info_direct);
    pslauum(&uplo, &m, alias_auum_s, &ia, &ja, desca, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pslauum info");
    ASSERT_TRUE(compare_float_array_ieee(alias_auum_s, direct_auum_s, 4, 1.0e-6F), "pslauum a");

    pdlauum_(&uplo, &m, direct_auum_d, &ia, &ja, desca, &info_direct);
    pdlauum(&uplo, &m, alias_auum_d, &ia, &ja, desca, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdlauum info");
    ASSERT_TRUE(compare_double_array_ieee(alias_auum_d, direct_auum_d, 4, 1.0e-12), "pdlauum a");
}

static void test_porg_aliases_match_underscore(void) {
    TEST_CASE("predictable p?org* aliases match underscore exports");

    int m = 1, n = 1, k = 1, ia = 1, ja = 1, lwork = 4;
    int desca[9];
    int info_direct = -1, info_alias = -1;
    float direct_a_s[1] = {1.0F}, alias_a_s[1] = {1.0F}, tau_s[1] = {0.0F}, work_s[4] = {0.0F}, work_s_alias[4] = {0.0F};
    double direct_a_d[1] = {1.0}, alias_a_d[1] = {1.0}, tau_d[1] = {0.0}, work_d[4] = {0.0}, work_d_alias[4] = {0.0};

    fill_desc(desca, 1900);

    psorglq_(&m, &n, &k, direct_a_s, &ia, &ja, desca, tau_s, work_s, &lwork, &info_direct);
    psorglq(&m, &n, &k, alias_a_s, &ia, &ja, desca, tau_s, work_s_alias, &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "psorglq info");
    ASSERT_TRUE(compare_float_array_ieee(alias_a_s, direct_a_s, 1, 1.0e-6F), "psorglq a");

    direct_a_s[0] = 1.0F;
    alias_a_s[0] = 1.0F;
    psorgql_(&m, &n, &k, direct_a_s, &ia, &ja, desca, tau_s, work_s, &lwork, &info_direct);
    psorgql(&m, &n, &k, alias_a_s, &ia, &ja, desca, tau_s, work_s_alias, &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "psorgql info");
    ASSERT_TRUE(compare_float_array_ieee(alias_a_s, direct_a_s, 1, 1.0e-6F), "psorgql a");

    direct_a_s[0] = 1.0F;
    alias_a_s[0] = 1.0F;
    psorgrq_(&m, &n, &k, direct_a_s, &ia, &ja, desca, tau_s, work_s, &lwork, &info_direct);
    psorgrq(&m, &n, &k, alias_a_s, &ia, &ja, desca, tau_s, work_s_alias, &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "psorgrq info");
    ASSERT_TRUE(compare_float_array_ieee(alias_a_s, direct_a_s, 1, 1.0e-6F), "psorgrq a");

    pdorglq_(&m, &n, &k, direct_a_d, &ia, &ja, desca, tau_d, work_d, &lwork, &info_direct);
    pdorglq(&m, &n, &k, alias_a_d, &ia, &ja, desca, tau_d, work_d_alias, &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdorglq info");
    ASSERT_TRUE(compare_double_array_ieee(alias_a_d, direct_a_d, 1, 1.0e-12), "pdorglq a");

    direct_a_d[0] = 1.0;
    alias_a_d[0] = 1.0;
    pdorgql_(&m, &n, &k, direct_a_d, &ia, &ja, desca, tau_d, work_d, &lwork, &info_direct);
    pdorgql(&m, &n, &k, alias_a_d, &ia, &ja, desca, tau_d, work_d_alias, &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdorgql info");
    ASSERT_TRUE(compare_double_array_ieee(alias_a_d, direct_a_d, 1, 1.0e-12), "pdorgql a");

    direct_a_d[0] = 1.0;
    alias_a_d[0] = 1.0;
    pdorgrq_(&m, &n, &k, direct_a_d, &ia, &ja, desca, tau_d, work_d, &lwork, &info_direct);
    pdorgrq(&m, &n, &k, alias_a_d, &ia, &ja, desca, tau_d, work_d_alias, &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdorgrq info");
    ASSERT_TRUE(compare_double_array_ieee(alias_a_d, direct_a_d, 1, 1.0e-12), "pdorgrq a");
}

static void test_porm_aliases_match_underscore(void) {
    TEST_CASE("predictable p?orm* aliases match underscore exports");

    char side = 'L', trans = 'N';
    int m = 1, n = 1, k = 1, ia = 1, ja = 1, ic = 1, jc = 1, lwork = 4;
    int desca[9], descc[9];
    int info_direct = -1, info_alias = -1;
    float a_s[1] = {1.0F}, tau_s[1] = {0.0F}, direct_c_s[1] = {2.0F}, alias_c_s[1] = {2.0F};
    float work_s[4] = {0.0F}, work_s_alias[4] = {0.0F};
    double a_d[1] = {1.0}, tau_d[1] = {0.0}, direct_c_d[1] = {2.0}, alias_c_d[1] = {2.0};
    double work_d[4] = {0.0}, work_d_alias[4] = {0.0};

    fill_desc(desca, 2000);
    fill_desc(descc, 2100);

    psormlq_(&side, &trans, &m, &n, &k, a_s, &ia, &ja, desca, tau_s, direct_c_s, &ic, &jc, descc, work_s, &lwork,
             &info_direct);
    psormlq(&side, &trans, &m, &n, &k, a_s, &ia, &ja, desca, tau_s, alias_c_s, &ic, &jc, descc, work_s_alias,
            &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "psormlq info");
    ASSERT_TRUE(compare_float_array_ieee(alias_c_s, direct_c_s, 1, 1.0e-6F), "psormlq c");

    direct_c_s[0] = 2.0F;
    alias_c_s[0] = 2.0F;
    psormql_(&side, &trans, &m, &n, &k, a_s, &ia, &ja, desca, tau_s, direct_c_s, &ic, &jc, descc, work_s, &lwork,
             &info_direct);
    psormql(&side, &trans, &m, &n, &k, a_s, &ia, &ja, desca, tau_s, alias_c_s, &ic, &jc, descc, work_s_alias,
            &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "psormql info");
    ASSERT_TRUE(compare_float_array_ieee(alias_c_s, direct_c_s, 1, 1.0e-6F), "psormql c");

    direct_c_s[0] = 2.0F;
    alias_c_s[0] = 2.0F;
    psormrq_(&side, &trans, &m, &n, &k, a_s, &ia, &ja, desca, tau_s, direct_c_s, &ic, &jc, descc, work_s, &lwork,
             &info_direct);
    psormrq(&side, &trans, &m, &n, &k, a_s, &ia, &ja, desca, tau_s, alias_c_s, &ic, &jc, descc, work_s_alias,
            &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "psormrq info");
    ASSERT_TRUE(compare_float_array_ieee(alias_c_s, direct_c_s, 1, 1.0e-6F), "psormrq c");

    pdormlq_(&side, &trans, &m, &n, &k, a_d, &ia, &ja, desca, tau_d, direct_c_d, &ic, &jc, descc, work_d, &lwork,
             &info_direct);
    pdormlq(&side, &trans, &m, &n, &k, a_d, &ia, &ja, desca, tau_d, alias_c_d, &ic, &jc, descc, work_d_alias,
            &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdormlq info");
    ASSERT_TRUE(compare_double_array_ieee(alias_c_d, direct_c_d, 1, 1.0e-12), "pdormlq c");

    direct_c_d[0] = 2.0;
    alias_c_d[0] = 2.0;
    pdormql_(&side, &trans, &m, &n, &k, a_d, &ia, &ja, desca, tau_d, direct_c_d, &ic, &jc, descc, work_d, &lwork,
             &info_direct);
    pdormql(&side, &trans, &m, &n, &k, a_d, &ia, &ja, desca, tau_d, alias_c_d, &ic, &jc, descc, work_d_alias,
            &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdormql info");
    ASSERT_TRUE(compare_double_array_ieee(alias_c_d, direct_c_d, 1, 1.0e-12), "pdormql c");

    direct_c_d[0] = 2.0;
    alias_c_d[0] = 2.0;
    pdormrq_(&side, &trans, &m, &n, &k, a_d, &ia, &ja, desca, tau_d, direct_c_d, &ic, &jc, descc, work_d, &lwork,
             &info_direct);
    pdormrq(&side, &trans, &m, &n, &k, a_d, &ia, &ja, desca, tau_d, alias_c_d, &ic, &jc, descc, work_d_alias,
            &lwork, &info_alias);
    ASSERT_EQ_INT(info_alias, info_direct, "pdormrq info");
    ASSERT_TRUE(compare_double_array_ieee(alias_c_d, direct_c_d, 1, 1.0e-12), "pdormrq c");
}

int main(void) {
    TEST_SUITE("scalapack_alias_batch_basic");
    test_piamax_aliases_match_underscore();
    test_prot_aliases_match_underscore();
    test_placpy_aliases_match_underscore();
    test_plaset_aliases_match_underscore();
    test_plan_aliases_match_underscore();
    test_plap_aliases_match_underscore();
    test_plar_aliases_match_underscore();
    test_plartg_lascl_and_lauum_aliases_match_underscore();
    test_porg_aliases_match_underscore();
    test_porm_aliases_match_underscore();
    print_test_summary("scalapack_alias_batch_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}