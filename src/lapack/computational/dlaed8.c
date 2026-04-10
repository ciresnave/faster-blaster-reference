/* dlaed8 - Merge eigenvalues and deflate secular equation */
#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static int fb_dlaed8_insert_desc(const double *d, int *tail, int tail_count, int value) {
    int position = tail_count;
    while (position > 0 && d[value] > d[tail[position - 1]]) {
        tail[position] = tail[position - 1];
        --position;
    }
    tail[position] = value;
    return tail_count + 1;
}

static void fb_dlaed8_rotate(int qrows, double *q, int ldq, int col1, int col2, double c, double s) {
    for (int row = 0; row < qrows; ++row) {
        double x = q[row + (col1 * ldq)];
        double y = q[row + (col2 * ldq)];
        q[row + (col1 * ldq)] = (c * x) + (s * y);
        q[row + (col2 * ldq)] = (-s * x) + (c * y);
    }
}

LAPACK_KERNEL FBR_EXPORT void dlaed8_(int *icompq, int *k, int *n, int *qsiz, double *d, double *q, int *ldq,
                                      int *indxq, double *rho, int *cutpnt, double *z, double *dlamda, double *q2,
                                      int *ldq2, double *w, int *perm, int *givptr, int *givcol, double *givnum,
                                      int *indxp, int *indx, int *info) {
    const int n_value = *n;
    const int qrows = (*icompq == 1) ? *qsiz : n_value;
    const int n1 = *cutpnt;
    *info = 0;
    if (*icompq < 0 || *icompq > 1) {
        *info = -1;
        return;
    }
    if (n_value < 0) {
        *info = -3;
        return;
    }
    if (*icompq == 1 && *qsiz < n_value) {
        *info = -4;
        return;
    }
    if (*ldq < ((n_value > 1) ? n_value : 1)) {
        *info = -7;
        return;
    }
    if (*cutpnt < ((n_value > 0) ? 1 : 0) || *cutpnt > n_value) {
        *info = -10;
        return;
    }
    if (*ldq2 < ((qrows > 1) ? qrows : 1)) {
        *info = -14;
        return;
    }

    *givptr = 0;
    if (n_value == 0) {
        *k = 0;
        return;
    }

    if (*rho < 0.0) {
        for (int i = n1; i < n_value; ++i) {
            z[i] = -z[i];
        }
    }
    for (int i = 0; i < n_value; ++i) {
        indx[i] = i + 1;
        z[i] *= 0.7071067811865475244;
    }
    *rho = fabs(2.0 * (*rho));

    for (int i = n1; i < n_value; ++i) {
        indxq[i] += n1;
    }

    int left = 0;
    int right = n1;
    int merged_index = 0;
    while (left < n1 && right < n_value) {
        int left_pos = indxq[left] - 1;
        int right_pos = indxq[right] - 1;
        if (d[left_pos] <= d[right_pos]) {
            indx[merged_index++] = left_pos + 1;
            ++left;
        } else {
            indx[merged_index++] = right_pos + 1;
            ++right;
        }
    }
    while (left < n1) {
        indx[merged_index++] = indxq[left++];
    }
    while (right < n_value) {
        indx[merged_index++] = indxq[right++];
    }

    for (int i = 0; i < n_value; ++i) {
        int source = indx[i] - 1;
        dlamda[i] = d[source];
        w[i] = z[source];
        perm[i] = source + 1;
    }
    for (int i = 0; i < n_value; ++i) {
        d[i] = dlamda[i];
        z[i] = w[i];
    }

    double max_z = fabs(z[0]);
    double max_d = fabs(d[0]);
    for (int i = 1; i < n_value; ++i) {
        if (fabs(z[i]) > max_z) {
            max_z = fabs(z[i]);
        }
        if (fabs(d[i]) > max_d) {
            max_d = fabs(d[i]);
        }
    }
    const double tol = 8.0 * 2.2204460492503131e-16 * max_d;

    if ((*rho) * max_z <= tol) {
        *k = 0;
        for (int i = 0; i < n_value; ++i) {
            dlamda[i] = d[i];
            if (*icompq == 1) {
                for (int row = 0; row < qrows; ++row) {
                    q2[row + (i * (*ldq2))] = q[row + ((perm[i] - 1) * (*ldq))];
                    q[row + (i * (*ldq))] = q2[row + (i * (*ldq2))];
                }
            }
        }
        return;
    }

    int *front = (int *)malloc((size_t)n_value * sizeof(int));
    int *tail = (int *)malloc((size_t)n_value * sizeof(int));
    int front_count = 0;
    int tail_count = 0;
    int current = -1;

    if (front == NULL || tail == NULL) {
        free(front);
        free(tail);
        *info = -1000;
        return;
    }

    for (int j = 0; j < n_value; ++j) {
        if ((*rho) * fabs(z[j]) <= tol) {
            tail_count = fb_dlaed8_insert_desc(d, tail, tail_count, j);
            continue;
        }

        if (current < 0) {
            current = j;
            continue;
        }

        double s = z[current];
        double c = z[j];
        double tau = sqrt((c * c) + (s * s));
        double t = d[j] - d[current];
        c /= tau;
        s = -s / tau;

        if (fabs(t * c * s) <= tol) {
            z[j] = tau;
            z[current] = 0.0;
            size_t giv_index = (size_t)(*givptr) * 2U;
            givcol[giv_index] = perm[current];
            givcol[giv_index + 1U] = perm[j];
            givnum[giv_index] = c;
            givnum[giv_index + 1U] = s;
            ++(*givptr);

            if (*icompq == 1) {
                fb_dlaed8_rotate(qrows, q, *ldq, perm[current] - 1, perm[j] - 1, c, s);
            }

            double updated = (d[current] * c * c) + (d[j] * s * s);
            d[j] = (d[current] * s * s) + (d[j] * c * c);
            d[current] = updated;
            tail_count = fb_dlaed8_insert_desc(d, tail, tail_count, current);
            current = j;
        } else {
            w[front_count] = z[current];
            dlamda[front_count] = d[current];
            front[front_count++] = current;
            current = j;
        }
    }

    if (current >= 0) {
        w[front_count] = z[current];
        dlamda[front_count] = d[current];
        front[front_count++] = current;
    }

    *k = front_count;
    for (int i = 0; i < front_count; ++i) {
        indxp[i] = front[i] + 1;
    }
    for (int i = 0; i < tail_count; ++i) {
        indxp[front_count + i] = tail[i] + 1;
    }

    for (int i = 0; i < n_value; ++i) {
        int jp = indxp[i] - 1;
        dlamda[i] = d[jp];
        perm[i] = perm[jp];
        if (*icompq == 1) {
            for (int row = 0; row < qrows; ++row) {
                q2[row + (i * (*ldq2))] = q[row + ((perm[i] - 1) * (*ldq))];
            }
        }
    }

    for (int i = *k; i < n_value; ++i) {
        d[i] = dlamda[i];
    }
    if (*icompq == 1) {
        for (int col = *k; col < n_value; ++col) {
            for (int row = 0; row < qrows; ++row) {
                q[row + (col * (*ldq))] = q2[row + (col * (*ldq2))];
            }
        }
    }

    free(front);
    free(tail);
}
