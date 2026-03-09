/**
 * fb_nccl.h — Collective Communications Reference API (Section 12)
 *
 * Sequential single-node reference for NCCL / RCCL style operations.
 * In the reference implementation, "comm" is unused — all operations
 * run locally on CPU arrays.  The API mirrors the NCCL naming convention
 * used in FASTER-BLASTER-OPERATIONS-SUPERSET.md.
 */
#ifndef FB_NCCL_H
#define FB_NCCL_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Collective reduce operation types
 * ========================================================================= */
typedef enum { FB_NCCL_SUM = 0, FB_NCCL_PROD = 1, FB_NCCL_MAX = 2, FB_NCCL_MIN = 3, FB_NCCL_AVG = 4 } fb_nccl_op_t;

/* =========================================================================
 * 12.1 Reduction collectives (aliases to fb_reduce_unified in dispatcher)
 * ========================================================================= */

/**
 * fb_nccl_allreduce — sum/min/max across all ranks; result placed in recvbuf
 * on every rank.  Reference: single-rank, so sendbuf is copied to recvbuf.
 */
FBR_EXPORT fb_status_t fb_nccl_allreduce(const float *sendbuf, float *recvbuf, int count, fb_nccl_op_t op);

/** fb_nccl_reduce — reduce to root (reference: single rank, same as allreduce) */
FBR_EXPORT fb_status_t fb_nccl_reduce(const float *sendbuf, float *recvbuf, int count, fb_nccl_op_t op, int root);

/** fb_nccl_reducescatter — reduce + scatter chunks */
FBR_EXPORT fb_status_t fb_nccl_reducescatter(const float *sendbuf, float *recvbuf, int recvcount, fb_nccl_op_t op);

/* =========================================================================
 * 12.2 Non-reduction collectives
 * ========================================================================= */

/** fb_nccl_broadcast — copy root's buffer to all ranks */
FBR_EXPORT fb_status_t fb_nccl_broadcast(const float *sendbuf, float *recvbuf, int count, int root);

/** fb_nccl_allgather — concatenate each rank's chunk; reference: identity */
FBR_EXPORT fb_status_t fb_nccl_allgather(const float *sendbuf, float *recvbuf, int sendcount);

/** fb_nccl_gather — collect all chunks on root */
FBR_EXPORT fb_status_t fb_nccl_gather(const float *sendbuf, float *recvbuf, int sendcount, int root);

/** fb_nccl_scatter — distribute root's chunks to all ranks */
FBR_EXPORT fb_status_t fb_nccl_scatter(const float *sendbuf, float *recvbuf, int recvcount, int root);

/** fb_nccl_alltoall — each rank sends/receives different data */
FBR_EXPORT fb_status_t fb_nccl_alltoall(const float *sendbuf, float *recvbuf, int count);

/* =========================================================================
 * 12.3 Point-to-point
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_nccl_send(const float *buf, int count, int peer);
FBR_EXPORT fb_status_t fb_nccl_recv(float *buf, int count, int peer);

/* fb_nccl_sendrecv — combined send+receive (prevents deadlock in ring algorithms) */
FBR_EXPORT fb_status_t fb_nccl_sendrecv(const float *sendbuf, int sendcount, int sendpeer,
                              float *recvbuf, int recvcount, int recvpeer);

/* =========================================================================
 * 12.5 Segmented ReduceScatter (variable recv counts per segment)
 * ========================================================================= */

/** fb_nccl_reducescatter_segmented — scatter-reduce with per-segment counts */
FBR_EXPORT fb_status_t fb_nccl_reducescatter_segmented(const float *sendbuf, float *recvbuf,
                                            const int *recvcounts, int nsegs, fb_nccl_op_t op);

/* =========================================================================
 * 12.4 Group operations
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_nccl_group_start(void);
FBR_EXPORT fb_status_t fb_nccl_group_end(void);
FBR_EXPORT fb_status_t fb_nccl_comm_split(int color, int key, void **new_comm);

#ifdef __cplusplus
}
#endif

#endif /* FB_NCCL_H */
