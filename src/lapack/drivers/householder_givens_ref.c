#include <math.h>

/* Householder/Givens transformation functions (stubs) */

/* SLARFG - Generate Householder reflection (stub) */
void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau) {
}

/* DLARFG - Generate Householder reflection double (stub) */
void dlarfg_ref(int n, double *alpha, double *x, int incx, double *tau) {
}

/* CLARFG - Generate Householder reflection complex single (stub) */
void clarfg_ref(int n, float _Complex *alpha, float _Complex *x, int incx, float _Complex *tau) {
}

/* ZLARFG - Generate Householder reflection complex double (stub) */
void zlarfg_ref(int n, double _Complex *alpha, double _Complex *x, int incx, double _Complex *tau) {
}

/* SLARF - Apply Householder reflection (stub) */
void slarf_ref(char side, int m, int n, const float *v, int incv, float tau, float *c, int ldc, float *work) {
}

/* DLARF - Apply Householder reflection double (stub) */
void dlarf_ref(char side, int m, int n, const double *v, int incv, double tau, double *c, int ldc, double *work) {
}

/* CLARF - Apply Householder reflection complex single (stub) */
void clarf_ref(char side, int m, int n, const float _Complex *v, int incv, float _Complex tau, float _Complex *c,
               int ldc, float _Complex *work) {
}

/* ZLARF - Apply Householder reflection complex double (stub) */
void zlarf_ref(char side, int m, int n, const double _Complex *v, int incv, double _Complex tau, double _Complex *c,
               int ldc, double _Complex *work) {
}

/* SLARFT - Form triangular factor (stub) */
void slarft_ref(char direct, char storev, int n, int k, float *v, int ldv, const float *tau, float *t, int ldt) {
}

/* DLARFT - Form triangular factor double (stub) */
void dlarft_ref(char direct, char storev, int n, int k, double *v, int ldv, const double *tau, double *t, int ldt) {
}

/* CLARFT - Form triangular factor complex single (stub) */
void clarft_ref(char direct, char storev, int n, int k, float _Complex *v, int ldv, const float _Complex *tau,
                float _Complex *t, int ldt) {
}

/* ZLARFT - Form triangular factor complex double (stub) */
void zlarft_ref(char direct, char storev, int n, int k, double _Complex *v, int ldv, const double _Complex *tau,
                double _Complex *t, int ldt) {
}

/* SLATG1 - Generate Givens rotation (stub) */
void slatg1_ref(float f, float g, float *cs, float *sn) {
}

/* DLATG1 - Generate Givens rotation double (stub) */
void dlatg1_ref(double f, double g, double *cs, double *sn) {
}

/* CLATG1 - Generate Givens rotation complex single (stub) */
void clatg1_ref(float _Complex f, float _Complex g, float *cs, float _Complex *sn) {
}

/* ZLATG1 - Generate Givens rotation complex double (stub) */
void zlatg1_ref(double _Complex f, double _Complex g, double *cs, double _Complex *sn) {
}

/* SLARTG - Generate Givens rotation (Netlib) (stub) */
void slartg_ref(float f, float g, float *cs, float *sn, float *r) {
}

/* DLARTG - Generate Givens rotation (Netlib) double (stub) */
void dlartg_ref(double f, double g, double *cs, double *sn, double *r) {
}

/* CLARTG - Generate Givens rotation (Netlib) complex single (stub) */
void clartg_ref(float _Complex f, float _Complex g, float *cs, float _Complex *sn, float _Complex *r) {
}

/* ZLARTG - Generate Givens rotation (Netlib) complex double (stub) */
void zlartg_ref(double _Complex f, double _Complex g, double *cs, double _Complex *sn, double _Complex *r) {
}
