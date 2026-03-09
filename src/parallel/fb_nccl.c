/**
 * fb_nccl.c — Collective Communications Reference Implementation (Section 12)
 *
 * Single-rank CPU reference. All collectives operate on local arrays only.
 */

#include "../include/fb_nccl.h"
#include "complex_math_builtins.h"
#include <string.h>
#include <stdint.h>

/* =========================================================================
 * 12.1 Reduction collectives
 * ========================================================================= */

static void _apply_op(int n, const float *a, float *b, fb_nccl_op_t op) {
    switch (op) {
        case FB_NCCL_SUM:
            for (int i = 0; i < n; i++) { b[i] += a[i]; }
            break;
        case FB_NCCL_PROD:
            for (int i = 0; i < n; i++) { b[i] *= a[i]; }
            break;
        case FB_NCCL_MAX:
            for (int i = 0; i < n; i++) { if (a[i] > b[i]) { b[i] = a[i]; } }
            break;
        case FB_NCCL_MIN:
            for (int i = 0; i < n; i++) { if (a[i] < b[i]) { b[i] = a[i]; } }
            break;
        case FB_NCCL_AVG:
            for (int i = 0; i < n; i++) { b[i] = (a[i] + b[i]) * 0.5f; }
            break;
        default:
            break;
    }
}

FBR_EXPORT fb_status_t fb_nccl_allreduce(const float *sendbuf, float *recvbuf,
                               int count, fb_nccl_op_t op) {
    if (!sendbuf || !recvbuf || count <= 0) { return FB_STATUS_INVALID_ARG; }
    /* Single rank: recvbuf = sendbuf */
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)count * sizeof(float));
    }
    (void)op; /* no-op for single rank */
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_nccl_reduce(const float *sendbuf, float *recvbuf,
                            int count, fb_nccl_op_t op, int root) {
    (void)root;
    return fb_nccl_allreduce(sendbuf, recvbuf, count, op);
}

FBR_EXPORT fb_status_t fb_nccl_reducescatter(const float *sendbuf, float *recvbuf,
                                   int recvcount, fb_nccl_op_t op) {
    if (!sendbuf || !recvbuf || recvcount <= 0) { return FB_STATUS_INVALID_ARG; }
    (void)op;
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)recvcount * sizeof(float));
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 12.2 Non-reduction collectives
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_nccl_broadcast(const float *sendbuf, float *recvbuf,
                               int count, int root) {
    (void)root;
    if (!sendbuf || !recvbuf || count <= 0) { return FB_STATUS_INVALID_ARG; }
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)count * sizeof(float));
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_nccl_allgather(const float *sendbuf, float *recvbuf,
                               int sendcount) {
    if (!sendbuf || !recvbuf || sendcount <= 0) { return FB_STATUS_INVALID_ARG; }
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)sendcount * sizeof(float));
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_nccl_gather(const float *sendbuf, float *recvbuf,
                            int sendcount, int root) {
    (void)root;
    if (!sendbuf || !recvbuf || sendcount <= 0) { return FB_STATUS_INVALID_ARG; }
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)sendcount * sizeof(float));
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_nccl_scatter(const float *sendbuf, float *recvbuf,
                             int recvcount, int root) {
    (void)root;
    if (!sendbuf || !recvbuf || recvcount <= 0) { return FB_STATUS_INVALID_ARG; }
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)recvcount * sizeof(float));
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_nccl_alltoall(const float *sendbuf, float *recvbuf, int count) {
    if (!sendbuf || !recvbuf || count <= 0) { return FB_STATUS_INVALID_ARG; }
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)count * sizeof(float));
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 12.3 Point-to-point (no-op for single rank)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_nccl_send(const float *buf, int count, int peer) {
    (void)buf; (void)count; (void)peer;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_nccl_recv(float *buf, int count, int peer) {
    (void)buf; (void)count; (void)peer;
    return FB_STATUS_SUCCESS;
}

/* fb_nccl_sendrecv — combined send+receive.
 * In a 1-rank reference context send and receive are no-ops; on a real
 * multi-rank system this avoids deadlock by issuing both operations together.
 */
FBR_EXPORT fb_status_t fb_nccl_sendrecv(const float *sendbuf, int sendcount, int sendpeer,
                              float *recvbuf, int recvcount, int recvpeer) {
    (void)sendbuf; (void)sendcount; (void)sendpeer;
    (void)recvbuf; (void)recvcount; (void)recvpeer;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 12.5 Segmented ReduceScatter
 * ========================================================================= */

/* fb_nccl_reducescatter_segmented — variable recv-count segmented scatter-reduce.
 * Each segment [i] has recvcounts[i] elements in sendbuf starting at the cumulative
 * offset. In the single-rank reference, each segment is simply copied.
 */
FBR_EXPORT fb_status_t fb_nccl_reducescatter_segmented(const float *sendbuf, float *recvbuf,
                                            const int *recvcounts, int nsegs, fb_nccl_op_t op) {
    if (!sendbuf || !recvbuf || !recvcounts || nsegs <= 0) { return FB_STATUS_INVALID_ARG; }
    (void)op;
    /* compute total recv size and copy segment at offset 0 (single rank owns all) */
    int total = 0;
    for (int s = 0; s < nsegs; s++) {
        if (recvcounts[s] < 0) { return FB_STATUS_INVALID_ARG; }
        total += recvcounts[s];
    }
    if (sendbuf != recvbuf) {
        memcpy(recvbuf, sendbuf, (size_t)total * sizeof(float));
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_nccl_group_start(void) { return FB_STATUS_SUCCESS; }
FBR_EXPORT fb_status_t fb_nccl_group_end(void)   { return FB_STATUS_SUCCESS; }

FBR_EXPORT fb_status_t fb_nccl_comm_split(int color, int key, void **new_comm) {
    (void)color; (void)key;
    if (new_comm) { *new_comm = NULL; }
    return FB_STATUS_SUCCESS;
}
