#pragma once

// Names that CUDA 13 (CUB 3, Thrust 3) removed and this project still uses.

#include <cub/version.cuh>

#if CUB_MAJOR_VERSION >= 3

#include <cuda/functional>
#include <cuda/std/functional>
#include <thrust/iterator/counting_iterator.h>

namespace cub {
    template<typename T> using CountingInputIterator = thrust::counting_iterator<T>;
    using Sum = cuda::std::plus<>;
    using Min = cuda::minimum<>;
}

namespace thrust {
    template<typename Argument, typename Result> struct unary_function {};
}

#endif
