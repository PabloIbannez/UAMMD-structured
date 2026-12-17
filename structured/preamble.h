
#ifndef UAMMD_EXTENSIONS_PREAMBLE_H
#define UAMMD_EXTENSIONS_PREAMBLE_H

#include "ThirdParty/CUBLegacy.cuh"

// UAMMD's container.h uses these names directly. CUDA 13 / Thrust 3 no
// longer includes their declaration transitively from device_vector.h.
#include <thrust/extrema.h>
#include <thrust/iterator/reverse_iterator.h>

// cuFFT 12 removed legacy result names that UAMMD still handles in its
// error-to-string switch. Preserve those numeric values for source
// compatibility; current cuFFT versions no longer return them.
#include <cufft.h>
#if CUFFT_VERSION >= 12000
#define CUFFT_INCOMPLETE_PARAMETER_LIST static_cast<cufftResult_t>(0xA)
#define CUFFT_PARSE_ERROR static_cast<cufftResult_t>(0xC)
#define CUFFT_LICENSE_ERROR static_cast<cufftResult_t>(0xF)
#endif

#define EXTRA_PARTICLE_PROPERTIES ((ResId,resId,int))\
                                  ((ChainId,chainId,int))\
                                  ((ModelId,modelId,int))\
                                  ((BatchId,batchId,int))\
                                  ((State,state,int4))\
                                  ((StateInfo,stateInfo,real4))\
                                  ((Stress,stress,tensor3))\
                                  ((FrictionConstant,frictionConstant,real))\
                                  ((TranslationalSelfDiffusion,TranslationalSelfDiffusion,real))\
                                  ((RotationalSelfDiffusion,rotationalSelfDiffusion,real))\
                                  ((SASA,SASA,real))\
                                  ((SASAweight,SASAweight,real))\
                                  ((InnerRadius,innerRadius,real))\
                                  ((Epsilon,epsilon,real))\
                                  ((Surface,surface,real))\
                                  ((PatchPos,patchPos,real4))\
                                  ((PatchVector,patchVector,real4))\
                                  ((ParentIndex,parentIndex,int))\
                                  ((Anisotropy,anisotropy,real))\
                                  ((MagneticField,magneticField,real4))\
                                  ((Magnetization,magnetization,real4))\
                                  ((TentativeState,tentativeState,int4))\
                                  ((TransitionProbability,transitionProbability,real))\
                                  ((SelectedId,selectedId,int))\
                                  ((Hessian,hessian,tensor3))\
                                  ((LambdaDerivative,lambdaDerivative,real))\
                                  ((Polarizability,polarizability,real))\
                                  ((PairwiseForce,pairwiseForce,real4))\




#define EXTRA_COMPUTABLES (magneticField)(transitionProbability)(hessian)(lambdaDerivative)(pairwiseForce)

#endif
