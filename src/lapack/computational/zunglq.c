/* ZUNGLQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zunglq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zunglq: no-underscore C alias for Fortran-convention zunglq_ */
void zunglq(int *info) {
    zunglq_(info);
}
