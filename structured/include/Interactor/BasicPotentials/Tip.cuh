#pragma once

#include "utils/quaternion.cuh"
#include "Definitions/Computations.cuh"

namespace uammd{
namespace structured{
namespace Potentials{
namespace BasicPotentials{

    namespace Tip{

        struct GenericSphericalTip{

            //Force
            static inline __device__ real3 force(const real3& pos, const real3& tipPos,
                                                 const real& A ,const real& B,
                                                 const real& tipRadius,const real& epsilon,const real& sigma,
                                                 Box box){

                const real3 dr = box.apply_pbc(tipPos - pos);

                const real r  = sqrt(dot(dr,dr));
                      real r2 = r-tipRadius;
                           r2 = r2*r2;

                const real sinvr2  = sigma*sigma/r2;
                const real sinvr6  = sinvr2*sinvr2*sinvr2;
                const real sinvr12 = sinvr6*sinvr6;

                real fmod = -epsilon*real(6.0)*(real(2.0)*A*sinvr12+B*sinvr6)/abs(r-tipRadius);

                real3 f = fmod*dr/r;

                return f;
            }

            //Energy
            static inline __device__ real energy(const real3& pos, const real3& tipPos,
                                                 const real& A ,const real& B,
                                                 const real& tipRadius,const real& epsilon,const real& sigma,
                                                 Box box){

                const real3 dr = box.apply_pbc(tipPos - pos);

                const real r  = sqrt(dot(dr,dr));
                      real r2 = r-tipRadius;
                           r2 = r2*r2;

                const real sinvr2  = sigma*sigma/r2;
                const real sinvr6  = sinvr2*sinvr2*sinvr2;
                const real sinvr12 = sinvr6*sinvr6;

                real e = epsilon*(A*sinvr12+B*sinvr6);

                return e;

            }
        };

        //Cone of half-angle tipAngle, opening towards +z, tangent to a sphere centered at tipPos.
        //Same potential as GenericSphericalTip, evaluated at the distance to the surface of the tip.
        struct GenericSphericallyBluntedConicTip{

            //Distance to the surface of the tip. The normal is the gradient of the distance.
            static inline __device__ real distance(const real3& pos, const real3& tipPos,
                                                   const real& tipRadius,const real& tipAngle,
                                                   real3& normal,
                                                   Box box){

                const real3 dr = box.apply_pbc(pos - tipPos);

                const real sinAngle = sin(tipAngle);
                const real cosAngle = cos(tipAngle);

                const real rho = sqrt(dr.x*dr.x + dr.y*dr.y);

                if(dr.z*cosAngle + rho*sinAngle <= real(0.0)){ //Sphere
                    const real r = sqrt(dot(dr,dr));

                    normal = dr/r;

                    return r - tipRadius;
                }

                //Cone. The radial direction is not defined at the axis
                const real invRho = (rho > real(0.0)) ? real(1.0)/rho : real(0.0);

                normal = make_real3(cosAngle*dr.x*invRho,cosAngle*dr.y*invRho,-sinAngle);

                return rho*cosAngle - dr.z*sinAngle - tipRadius;
            }

            //Force
            static inline __device__ real3 force(const real3& pos, const real3& tipPos,
                                                 const real& A ,const real& B,
                                                 const real& tipRadius,const real& tipAngle,
                                                 const real& epsilon,const real& sigma,
                                                 Box box){

                real3 normal;
                const real d = distance(pos,tipPos,tipRadius,tipAngle,normal,box);

                const real sinvr2  = sigma*sigma/(d*d);
                const real sinvr6  = sinvr2*sinvr2*sinvr2;
                const real sinvr12 = sinvr6*sinvr6;

                real fmod = epsilon*real(6.0)*(real(2.0)*A*sinvr12+B*sinvr6)/abs(d);

                real3 f = fmod*normal;

                return f;
            }

            //Energy
            static inline __device__ real energy(const real3& pos, const real3& tipPos,
                                                 const real& A ,const real& B,
                                                 const real& tipRadius,const real& tipAngle,
                                                 const real& epsilon,const real& sigma,
                                                 Box box){

                real3 normal;
                const real d = distance(pos,tipPos,tipRadius,tipAngle,normal,box);

                const real sinvr2  = sigma*sigma/(d*d);
                const real sinvr6  = sinvr2*sinvr2*sinvr2;
                const real sinvr12 = sinvr6*sinvr6;

                real e = epsilon*(A*sinvr12+B*sinvr6);

                return e;

            }
        };
    }

}}}}
