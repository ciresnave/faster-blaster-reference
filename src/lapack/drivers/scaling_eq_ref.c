#include <math.h>

/* Scaling and equilibration functions (stubs) */

/* SLASCL - Scale matrix (stub) */
int slascl_ref(char type, int kl, int ku, float cfrom, float cto, int m, int n, float *a, int lda) { return 0; }

/* DLASCL - Scale matrix double precision (stub) */
int dlascl_ref(char type, int kl, int ku, double cfrom, double cto, int m, int n, double *a, int lda) { return 0; }

/* CLASCL - Scale matrix complex single (stub) */
int clascl_ref(char type, int kl, int ku, float cfrom, float cto, int m, int n, float _Complex *a, int lda) { return 0; }

/* ZLASCL - Scale matrix complex double (stub) */
int zlascl_ref(char type, int kl, int ku, double cfrom, double cto, int m, int n, double _Complex *a, int lda) { return 0; }

/* SLACPY - Copy matrix (stub) */
void slacpy_ref(char uplo, int m, int n, const float *a, int lda, float *b, int ldb) { }

/* DLACPY - Copy matrix double (stub) */
void dlacpy_ref(char uplo, int m, int n, const double *a, int lda, double *b, int ldb) { }

/* CLACPY - Copy matrix complex single (stub) */
void clacpy_ref(char uplo, int m, int n, const float _Complex *a, int lda, float _Complex *b, int ldb) { }

/* ZLACPY - Copy matrix complex double (stub) */
void zlacpy_ref(char uplo, int m, int n, const double _Complex *a, int lda, double _Complex *b, int ldb) { }

/* SLAQGE - Equilibrate general matrix (stub) */
int slaqge_ref(int m, int n, float *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax) { return 0; }

/* DLAQGE - Equilibrate general matrix double (stub) */
int dlaqge_ref(int m, int n, double *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax) { return 0; }

/* CLAQGE - Equilibrate general matrix complex single (stub) */
int claqge_ref(int m, int n, float _Complex *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax) { return 0; }

/* ZLAQGE - Equilibrate general matrix complex double (stub) */
int zlaqge_ref(int m, int n, double _Complex *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax) { return 0; }

/* SLAQSY - Equilibrate symmetric matrix (stub) */
int slaqsy_ref(char uplo, int n, float *a, int lda, float *s, float scond, float amax) { return 0; }

/* DLAQSY - Equilibrate symmetric matrix double (stub) */
int dlaqsy_ref(char uplo, int n, double *a, int lda, double *s, double scond, double amax) { return 0; }

/* CLAQHE - Equilibrate Hermitian matrix complex single (stub) */
int claqhe_ref(char uplo, int n, float _Complex *a, int lda, float *s, float scond, float amax) { return 0; }

/* ZLAQHE - Equilibrate Hermitian matrix complex double (stub) */
int zlaqhe_ref(char uplo, int n, double _Complex *a, int lda, double *s, double scond, double amax) { return 0; }
