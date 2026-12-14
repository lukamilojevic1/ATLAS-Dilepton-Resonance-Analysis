#ifndef Z_VOIGT_TEST_MODELS_H
#define Z_VOIGT_TEST_MODELS_H
#include <TMath.h>
#include <cmath>
namespace voigt_audit {
// Parameter order: normalization, mass, Gaussian width, background, slope.
inline double additive(double*x,double*p){return p[0]*TMath::Voigt(x[0]-p[1],p[2],2.4952)+p[3]*std::exp(p[4]*(x[0]-91.1876));}
inline double tilted(double*x,double*p){return p[0]*TMath::Voigt(x[0]-p[1],p[2],2.4952)*std::exp(p[4]*(x[0]-91.1876))+p[3];}
inline double linear(double*x,double*p){return p[0]*TMath::Voigt(x[0]-p[1],p[2],2.4952)+p[3]*(1+p[4]*(x[0]-91.1876));}
}
#endif
