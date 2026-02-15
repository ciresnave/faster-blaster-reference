/**
 * Mathematical Constants
 * 
 * High-precision mathematical constants used in reference implementations.
 */

#include <float.h>
#include <math.h>

/* Mathematical constants with full precision */
const double FB_PI = 3.141592653589793238462643383279502884197;
const double FB_E = 2.718281828459045235360287471352662497757;
const double FB_LN2 = 0.693147180559945309417232121458176568076;
const double FB_LN10 = 2.302585092994045684017991454684364207601;
const double FB_SQRT2 = 1.414213562373095048801688724209698078570;
const double FB_SQRT_PI = 1.772453850905516027298167483341145182798;

/* Machine epsilon for each precision */
const float FB_EPS_SINGLE = FLT_EPSILON;       /* ~1.19e-7 */
const double FB_EPS_DOUBLE = DBL_EPSILON;      /* ~2.22e-16 */
const long double FB_EPS_EXTENDED = LDBL_EPSILON;

/* Safe minimum (underflow threshold) */
const float FB_SAFE_MIN_SINGLE = FLT_MIN;      /* ~1.18e-38 */
const double FB_SAFE_MIN_DOUBLE = DBL_MIN;     /* ~2.23e-308 */

/* Safe maximum (overflow threshold) */
const float FB_SAFE_MAX_SINGLE = FLT_MAX;      /* ~3.40e38 */
const double FB_SAFE_MAX_DOUBLE = DBL_MAX;     /* ~1.80e308 */

/* Special constants for numerical algorithms */
const double FB_SQRT_EPS = 1.4901161193847656e-8;  /* sqrt(DBL_EPSILON) */
const double FB_CBRT_EPS = 6.0554544523933429e-6;  /* cbrt(DBL_EPSILON) */

/* Golden ratio */
const double FB_PHI = 1.618033988749894848204586834365638117720;

/* Euler-Mascheroni constant */
const double FB_GAMMA = 0.577215664901532860606512090082402431042;
