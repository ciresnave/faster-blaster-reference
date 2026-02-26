/* ZTZRZF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ztzrzf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztzrzf: no-underscore C alias for Fortran-convention ztzrzf_ */
void ztzrzf(int *info) {
    ztzrzf_(info);
}
