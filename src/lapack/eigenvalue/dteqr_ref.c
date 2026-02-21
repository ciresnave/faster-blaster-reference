#include "../include/complex_math_builtins.h"
#include <string.h>

/* DTEQR - Compute eigenvalues/eigenvectors of a tridiagonal matrix (double precision) */
void dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info) {
    int i, j, k, m, l, jtot, nmaxit;
    double f, g, h, p, q, r, s, c;
    double anorm, bb, eps, safmin;
    int lend, lendm1, lstart, lsv, ltst;

    *info = 0;
    nmaxit = 30 * n;
    eps = 2.22045e-16;
    safmin = 2.22507e-308;

    /* Initialize Z matrix if requested */
    if (compz == 'I' || compz == 'i') {
        for (j = 0; j < n; j++) {
            for (i = 0; i < n; i++) {
                z[i + j * ldz] = (i == j) ? 1.0 : 0.0;
            }
        }
    }

    /* Compute 1-norm of matrix for convergence testing */
    anorm = 0.0;
    if (n > 1) {
        for (i = 0; i < n - 1; i++) {
            anorm = fmax(anorm, fabs(d[i]) + fabs(e[i]));
        }
    }
    anorm = fmax(anorm, fabs(d[n - 1]));
    if (anorm == 0.0)
        anorm = 1.0;

    bb = anorm * eps;
    bb = fmax(bb, safmin);

    /* Start QR iteration */
    jtot = 0;

    for (l = 0; l < n; l++) {
        if (l > 0) {
            e[l - 1] = 0.0;
        }

        lstart = l;
        lend = n;
        ltst = 1;

        while (ltst <= n) {
            if (l >= n - 1)
                break;

            lendm1 = lend - 1;
            if (lendm1 < lstart + 1) {
                break;
            }

            /* Test for convergence: check if submatrix has split off */
            if (fabs(e[lendm1 - 1]) <= bb) {
                e[lendm1 - 1] = 0.0;
                break;
            }

            /* L-algorithm (Wilkinson shift) */
            for (m = lendm1 - 1; m >= lstart; m--) {
                if (fabs(e[m]) <= bb) {
                    break;
                }
            }

            lsv = lstart;
            lstart = m + 1;

            /* Wilkinson shift calculation */
            if (lstart < lendm1) {
                g = d[lendm1 - 1];
                s = d[lendm1 - 2] - g;
                h = d[lendm1 - 1] - g;
                p = (s * h) / (2.0 * e[lendm1 - 2]);
                r = sqrt(p * p + 1.0);
                if (p < 0.0) {
                    r = -r;
                }
                s = p + r;
                h = g - (e[lendm1 - 2] / s);
            } else {
                h = (d[lendm1 - 1] - d[lsv - 1]) / 2.0;
            }

            /* QR transformation */
            p = d[lsv - 1] - h;
            q = e[lsv - 1];
            r = 0.0;

            for (i = lsv; i < lendm1; i++) {
                /* Compute Givens rotation */
                f = sqrt(p * p + q * q);
                if (f > fabs(safmin)) {
                    c = p / f;
                    s = q / f;
                } else {
                    c = 1.0;
                    s = 0.0;
                }

                if (i > lsv) {
                    e[i - 2] = f;
                }

                p = c * d[i] - s * e[i];
                d[i] = c * e[i] + s * d[i];

                if (i < lendm1 - 1) {
                    q = e[i];
                    e[i] = c * q - s * r;
                    r = s * q + c * r;
                }

                /* Apply transformation to Z if requested */
                if (compz != 'N' && compz != 'n') {
                    for (j = 0; j < n; j++) {
                        double z_ij = z[i + j * ldz];
                        double z_ip1j = z[i + 1 + j * ldz];
                        z[i + j * ldz] = c * z_ij - s * z_ip1j;
                        z[i + 1 + j * ldz] = s * z_ij + c * z_ip1j;
                    }
                }

                if (i < lendm1 - 1) {
                    p = d[i + 1];
                }
            }

            e[lendm1 - 2] = p;

            jtot++;
            if (jtot > nmaxit) {
                *info = l + 1;
                return;
            }

            ltst++;
        }
    }

    /* Sort eigenvalues in ascending order */
    for (i = 0; i < n - 1; i++) {
        k = i;
        p = d[i];
        for (j = i + 1; j < n; j++) {
            if (d[j] < p) {
                k = j;
                p = d[j];
            }
        }
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            if (compz != 'N' && compz != 'n') {
                for (j = 0; j < n; j++) {
                    double temp = z[i + j * ldz];
                    z[i + j * ldz] = z[k + j * ldz];
                    z[k + j * ldz] = temp;
                }
            }
        }
    }
}


