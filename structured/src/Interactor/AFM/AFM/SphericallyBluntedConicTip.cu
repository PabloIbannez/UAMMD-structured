#pragma once

#include "Interactor/AFM/AFM/SphericalTip.cu"

namespace uammd{
namespace structured{
namespace Potentials{
namespace AFM{

    //Only the tip-particle interaction is different from SphericalTip
    struct SphericallyBluntedConicTip_: public SphericalTip_{

        struct AFMParameters: public SphericalTip_::AFMParameters{

            real tipAngle;
        };

        template<typename T>
        static AFMParameters processAFMParameters(std::map<std::string,T>& afmParametersMap){

            AFMParameters param;

            static_cast<SphericalTip_::AFMParameters&>(param) = SphericalTip_::processAFMParameters(afmParametersMap);

            param.tipAngle = afmParametersMap.at("tipAngle");

            System::log<System::MESSAGE>("[SphericallyBluntedConicTip] AFM tipAngle: %f", param.tipAngle);

            //Check the angle is given in radians
            if(param.tipAngle < real(0.0) or param.tipAngle >= real(M_PI/2.0)){
                System::log<System::CRITICAL>("[SphericallyBluntedConicTip] tipAngle must be in the range [0,pi/2) (radians)");
            }

            return param;
        }

        //Energy and force definition

        static inline __device__ real energy(int index,
                                             int tipIndex,
                                             const ComputationalData &computational,
                                             const AFMParameters &afmParam){

            real e = real(0.0);
            if(index == tipIndex){
                //Tip-chip interaction
                e += SphericalTip_::energy(index,tipIndex,computational,afmParam);
            } else {
                //Tip-particle interaction
                const real3 pos    = make_real3(computational.pos[index]);
                const real3 tipPos = make_real3(computational.pos[tipIndex]);

                real eps = afmParam.epsilon;

                real A = real( 0.0);
                real B = real( 1.0);

                if( eps < real(0.0) ){
                    eps = -eps;
                    A = real( 1.0);
                    B = real(-2.0);
                }

                e += BasicPotentials::Tip::GenericSphericallyBluntedConicTip::energy(pos,tipPos,A,B,
                                                                                     computational.radius[tipIndex],afmParam.tipAngle,
                                                                                     eps,afmParam.sigma,
                                                                                     computational.box);
            }

            return e;
        }

        static inline __device__ real3 force(int index,
                                             int tipIndex,
                                             const ComputationalData &computational,
                                             const AFMParameters &afmParam){

            real3 f = make_real3(0.0);
            if(index == tipIndex){
                //Tip-chip interaction
                f += SphericalTip_::force(index,tipIndex,computational,afmParam);
            } else {
                //Tip-particle interaction
                const real3 pos    = make_real3(computational.pos[index]);
                const real3 tipPos = make_real3(computational.pos[tipIndex]);

                real eps = afmParam.epsilon;

                real A = real( 0.0);
                real B = real( 1.0);

                if( eps < real(0.0) ){
                    eps = -eps;
                    A = real( 1.0);
                    B = real(-2.0);
                }

                f += BasicPotentials::Tip::GenericSphericallyBluntedConicTip::force(pos,tipPos,A,B,
                                                                                    computational.radius[tipIndex],afmParam.tipAngle,
                                                                                    eps,afmParam.sigma,
                                                                                    computational.box);
            }

            return f;
        }

    };

    using SphericallyBluntedConicTip = AFM_<SphericallyBluntedConicTip_>;

}}}}

REGISTER_AFM_INTERACTOR(
    AFM,SphericallyBluntedConicTip,
    uammd::structured::Interactor::AFMInteractor<uammd::structured::Potentials::AFM::SphericallyBluntedConicTip>
)
