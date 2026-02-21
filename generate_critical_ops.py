"""
Generate critical auxiliary LAPACK operations in bulk
"""

import os

base_dir = "src/lapack/auxiliary"
os.makedirs(base_dir, exist_ok=True)

# LACGV - conjugate a complex vector
lacgv_code = {
    'clacgv': '''#include <complex.h>
void clacgv_(int *n, float _Complex *x, int *incx) {
    int nn = *n, inc = *incx;
    if (nn <= 0 || inc <= 0) return;
    if (inc == 1) {
        for (int i = 0; i < nn; i++) x[i] = conjf(x[i]);
    } else {
        int ix = 0;
        for (int i = 0; i < nn; i++) {
            x[ix] = conjf(x[ix]);
            ix += inc;
        }
    }
}''',
    'zlacgv': '''#include <complex.h>
void zlacgv_(int *n, double _Complex *x, int *incx) {
    int nn = *n, inc = *incx;
    if (nn <= 0 || inc <= 0) return;
    if (inc == 1) {
        for (int i = 0; i < nn; i++) x[i] = conj(x[i]);
    } else {
        int ix = 0;
        for (int i = 0; i < nn; i++) {
            x[ix] = conj(x[ix]);
            ix += inc;
        }
    }
}'''
}

# LASET - initialize matrix to given values
laset_code = {
    'slaset': '''#include <string.h>
void slaset_(char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *lda) {
    int mm = *m, nn = *n, ldav = *lda;
    float alph = *alpha, bet = *beta;
    char up = *uplo;
    
    if (up == 'U' || up == 'u') {
        for (int j = 1; j < nn; j++) {
            for (int i = 0; i < j && i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else if (up == 'L' || up == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = j + 1; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    }
    for (int i = 0; i < mm && i < nn; i++) {
        a[i + i * ldav] = bet;
    }
}''',
    'dlaset': '''#include <string.h>
void dlaset_(char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *lda) {
    int mm = *m, nn = *n, ldav = *lda;
    double alph = *alpha, bet = *beta;
    char up = *uplo;
    
    if (up == 'U' || up == 'u') {
        for (int j = 1; j < nn; j++) {
            for (int i = 0; i < j && i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else if (up == 'L' || up == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = j + 1; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    }
    for (int i = 0; i < mm && i < nn; i++) {
        a[i + i * ldav] = bet;
    }
}''',
    'claset': '''#include <complex.h>
void claset_(char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta, float _Complex *a, int *lda) {
    int mm = *m, nn = *n, ldav = *lda;
    float _Complex alph = *alpha, bet = *beta;
    char up = *uplo;
    
    if (up == 'U' || up == 'u') {
        for (int j = 1; j < nn; j++) {
            for (int i = 0; i < j && i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else if (up == 'L' || up == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = j + 1; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    }
    for (int i = 0; i < mm && i < nn; i++) {
        a[i + i * ldav] = bet;
    }
}''',
    'zlaset': '''#include <complex.h>
void zlaset_(char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a, int *lda) {
    int mm = *m, nn = *n, ldav = *lda;
    double _Complex alph = *alpha, bet = *beta;
    char up = *uplo;
    
    if (up == 'U' || up == 'u') {
        for (int j = 1; j < nn; j++) {
            for (int i = 0; i < j && i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else if (up == 'L' || up == 'l') {
        for (int j = 0; j < nn; j++) {
            for (int i = j + 1; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                a[i + j * ldav] = alph;
            }
        }
    }
    for (int i = 0; i < mm && i < nn; i++) {
        a[i + i * ldav] = bet;
    }
}'''
}

# LASWP - perform series of row interchanges
laswp_code = {
    'slaswp': '''void slaswp_(int *n, float *a, int *lda, int *k1, int *k2, int *ipiv, int *incx) {
    int nn = *n, ldav = *lda, k1v = *k1 - 1, k2v = *k2 - 1, inc = *incx;
    if (inc > 0) {
        for (int i = k1v; i <= k2v; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    float temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    } else {
        for (int i = k2v; i >= k1v; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    float temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    }
}''',
    'dlaswp': '''void dlaswp_(int *n, double *a, int *lda, int *k1, int *k2, int *ipiv, int *incx) {
    int nn = *n, ldav = *lda, k1v = *k1 - 1, k2v = *k2 - 1, inc = *incx;
    if (inc > 0) {
        for (int i = k1v; i <= k2v; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    double temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    } else {
        for (int i = k2v; i >= k1v; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    double temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    }
}''',
    'claswp': '''#include <complex.h>
void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx) {
    int nn = *n, ldav = *lda, k1v = *k1 - 1, k2v = *k2 - 1, inc = *incx;
    if (inc > 0) {
        for (int i = k1v; i <= k2v; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    float _Complex temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    } else {
        for (int i = k2v; i >= k1v; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    float _Complex temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    }
}''',
    'zlaswp': '''#include <complex.h>
void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx) {
    int nn = *n, ldav = *lda, k1v = *k1 - 1, k2v = *k2 - 1, inc = *incx;
    if (inc > 0) {
        for (int i = k1v; i <= k2v; i++) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    double _Complex temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    } else {
        for (int i = k2v; i >= k1v; i--) {
            int ip = ipiv[i] - 1;
            if (ip != i) {
                for (int j = 0; j < nn; j++) {
                    double _Complex temp = a[i + j * ldav];
                    a[i + j * ldav] = a[ip + j * ldav];
                    a[ip + j * ldav] = temp;
                }
            }
        }
    }
}'''
}

# Write all files
count = 0
for ops_dict in [lacgv_code, laset_code, laswp_code]:
    for name, code in ops_dict.items():
        with open(f"{base_dir}/{name}.c", 'w') as f:
            f.write(code)
        count += 1
        print(f"Generated {name}.c")

print(f"\nTotal: {count} critical operations generated")

