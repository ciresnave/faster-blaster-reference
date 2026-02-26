/* ZGBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgbequ: no-underscore C alias for Fortran-convention zgbequ_ */
void zgbequ(int *info) {
    zgbequ_(info);
}
