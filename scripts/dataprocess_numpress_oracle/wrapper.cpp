// Independent, development-only C ABI over the unmodified official source.
#include "MSNumpress.hpp"
#include <cstddef>
#include <cmath>
namespace np = ms::numpress::MSNumpress;
extern "C" {
long np_encode(int mode, const double* values, size_t size, unsigned char* output) {
    try {
        if (mode == 0) {
            double fp = np::optimalLinearFixedPoint(values, size);
            // A singleton zero has no finite optimal scale; pick a valid scale
            // as permitted by the official encoder's fixedPoint argument.
            if (size && !std::isfinite(fp)) fp = 1.0;
            return np::encodeLinear(values, size, output, fp);
        }
        if (mode == 1) return np::encodePic(values, size, output);
        return np::encodeSlof(values, size, output, np::optimalSlofFixedPoint(values, size));
    } catch (...) { return -1; }
}
long np_decode(int mode, const unsigned char* input, size_t size, double* output) {
    try {
        if (mode == 0) return np::decodeLinear(input, size, output);
        if (mode == 1) return np::decodePic(input, size, output);
        return np::decodeSlof(input, size, output);
    } catch (...) { return -1; }
}
}
