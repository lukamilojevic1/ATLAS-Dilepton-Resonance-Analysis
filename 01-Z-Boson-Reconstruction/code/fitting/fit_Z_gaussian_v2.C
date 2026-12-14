#include "ZAnalyticFitV2.h"
void fit_Z_gaussian_v2(const char *input="data.root",const char *output="../reproduced/analytic-v2") {
    zfit_v2::run(false,input,output);
}
