/* SproutGene full-width affine recurrence. No pruning, seeds or fast-math.
 * Stored float states are promoted to double before arithmetic, matching
 * Python array('f') reads and assignments. Calls cover bounded column chunks.
 */
#include <stddef.h>
#include <math.h>
#ifdef _WIN32
#define SG_EXPORT __declspec(dllexport)
#else
#define SG_EXPORT
#endif
static int canonical(unsigned char b) {
    return b=='A' || b=='C' || b=='G' || b=='T';
}
static double maximum(double a,double b,double c) {
    double v=a>b?a:b; return v>c?v:c;
}
#define RECURRENCE(TYPE, NAME) \
SG_EXPORT void NAME(const unsigned char *ref,unsigned char qb,size_t start,size_t stop, \
          const TYPE *pa,const TYPE *pb,const TYPE *pc,TYPE *a,TYPE *b,TYPE *c, \
          double match,double mismatch,double open,double extend,double ambiguous) { \
    for(size_t j=start;j<stop;j++) { \
        unsigned char rb=ref[j-1]; \
        double subst=(!canonical(qb)||!canonical(rb))?ambiguous:(qb==rb?match:mismatch); \
        a[j]=(TYPE)(maximum(pa[j-1],pb[j-1],pc[j-1])+subst); \
        b[j]=(TYPE)maximum((double)pa[j]+open,(double)pb[j]+extend,(double)pc[j]+open); \
        c[j]=(TYPE)maximum((double)a[j-1]+open,(double)b[j-1]+open,(double)c[j-1]+extend); \
    } \
}
RECURRENCE(float,sg_advance_f)
RECURRENCE(double,sg_advance_d)
