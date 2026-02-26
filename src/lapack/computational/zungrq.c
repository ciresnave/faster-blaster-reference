/* ZUNGRQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zungrq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zungrq: no-underscore C alias for Fortran-convention zungrq_ */
void zungrq(int *info) {
    zungrq_(info);
}
