/* This file is part of the Palabos library.
 *
 * Copyright (C) 2011 FlowKit Sarl
 * Avenue de Chailly 23
 * 1012 Lausanne, Switzerland
 * E-mail contact: contact@flowkit.com
 *
 * The most recent release of Palabos can be downloaded at
 * <http://www.palabos.org/>
 *
 * The library Palabos is free software: you can redistribute it and/or
 * modify it under the terms of the GNU Affero General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * The library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef BOUNDARY_LAYER_DATA_PROCESSOR_3D_H
#define BOUNDARY_LAYER_DATA_PROCESSOR_3D_H

#include "core/globalDefs.h"
#include "atomicBlock/dataProcessorWrapper3D.h"

namespace plb {

template<typename T, template<typename U> class Descriptor, int direction, int orientation>
class BoxComputeFrictionVelocity3D : public BoxProcessingFunctional3D_LS<T,Descriptor,T>
{
public:
    BoxComputeFrictionVelocity3D(T distance_, T nu0_, plint lawKind_, plint numQuadPoints_ ) :
        distance(distance_), nu0(nu0_), lawKind(lawKind_), numQuadPoints(numQuadPoints_)
    {
        n[0] = (direction==0) ? -orientation : 0;
        n[1] = (direction==1) ? -orientation : 0;
        n[2] = (direction==2) ? -orientation : 0;
    }

    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor>& lattice,
                         ScalarField3D<T> &uTau)
    {
        Dot3D off = computeRelativeDisplacement(lattice, uTau);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint nextX = iX + n[0]; plint nextY = iY + n[1]; plint nextZ = iZ + n[2]; // new z basis vector
                    
//                     Cell<T,Descriptor>& cell = lattice.get(iX,iY,iZ);
                    Cell<T,Descriptor>& cell = lattice.get(nextX,nextY,nextZ);
                    Array<T,Descriptor<T>:: d> uLES;
                    cell.computeVelocity(uLES);

                    Array<T,Descriptor<T>::d> xPrime = uLES- VectorTemplate<T,Descriptor>::scalarProduct(uLES,n)*n;
                    xPrime /= std::sqrt(VectorTemplate<T,Descriptor>::normSqr(xPrime)); // new x basis vector

                    T uLESPrime = VectorTemplate<T,Descriptor>::scalarProduct(uLES,xPrime);

                    WallLawModel<T,Descriptor> *model;
                    if (lawKind == lawNature::oneD) {
//                         using namespace descriptors;
//                         Array<T,Descriptor<T>::d> drho; drho.resetToZero();
//                         //         T rho_p1 = lattice.get(nextX+1, nextY, nextZ).computeDensity();
//                         //         T rho_m1 = lattice.get(nextX-1, nextY, nextZ).computeDensity();
//                         //         drho[0] = (rho_p1-rho_m1) / (T)2;
//                         // 
//                         //         rho_p1 = lattice.get(nextX, nextY+1, nextZ).computeDensity();
//                         //         rho_m1 = lattice.get(nextX, nextY-1, nextZ).computeDensity();
//                         //         drho[1] = (rho_p1-rho_m1) / (T)2;
//                         
//                         for (plint iPop = 0; iPop < D2Q9Descriptor<T>::q; ++iPop) {
//                             T rhoTmp = lattice.get(nextX+D2Q9Descriptor<T>::c[iPop][0],
//                                                    nextY+D2Q9Descriptor<T>::c[iPop][1],
//                                                    nextZ).computeDensity();
//                                                    
//                             for (plint iA = 0; iA < D2Q9Descriptor<T>::d; ++iA) {
//                                 drho[iA] += D2Q9Descriptor<T>::t[iPop]*D2Q9Descriptor<T>::c[iPop][iA]*rhoTmp;
//                             }
//                         }
//                         drho *= Descriptor<T>::invCs2;
//                 
//                         T drhoPrime = VectorTemplate<T,Descriptor>::scalarProduct(drho,xPrime);
//                         drhoPrime *= Descriptor<T>::cs2;
//                         //         drhoPrime /= rhoFilter;
//                         
// //                         Array<T,3> force; force.from_cArray(cell.getExternal(Descriptor<T>::ExternalField::forceBeginsAt));
// //                         T drhoPrime = VectorTemplate<T,Descriptor>::scalarProduct(force,xPrime);
                        
                        T drhoPrime = T();
                        model = new OneDimEquation<T,Descriptor>(uLESPrime, nu0, drhoPrime, numQuadPoints);
                    } else if (lawKind == lawNature::muskerLaw) {
                        model = new MuskerLaw<T,Descriptor>(uLESPrime, nu0);
                    } else if (lawKind == lawNature::monkewitzLaw) {
                        model = new MonkewitzLaw<T,Descriptor>(uLESPrime, nu0);
                    } else {
                        model = 0;
                    }
                    PLB_ASSERT(model != 0);
                    uTau.get(iX+off.x, iY+off.y, iZ+off.z) = model->computeFrictionVelocity(model->computeFriction(distance));

                    delete model;
                }
            }
        }
    }
    virtual BoxComputeFrictionVelocity3D<T,Descriptor,direction,orientation>* clone() const {
        return new BoxComputeFrictionVelocity3D<T,Descriptor,direction,orientation>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
private:
    T distance, nu0;
    plint lawKind, numQuadPoints;
    Array<T,Descriptor<T>::d> n;
};

template<typename T, template<typename U> class Descriptor, int direction, int orientation>
class BoxComputeRansViscosity3D : public BoxProcessingFunctional3D_LS<T,Descriptor,T>
{
public:
    BoxComputeRansViscosity3D(T distance_, T nu0_, plint lawKind_, plint numQuadPoints_ ) :
        distance(distance_), nu0(nu0_), lawKind(lawKind_), numQuadPoints(numQuadPoints_)
    {
        n[0] = (direction==0) ? -orientation : 0;
        n[1] = (direction==1) ? -orientation : 0;
        n[2] = (direction==2) ? -orientation : 0;
    }

    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor>& lattice,
                         ScalarField3D<T> &ransVisc)
    {
        Dot3D off = computeRelativeDisplacement(lattice, ransVisc);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    Cell<T,Descriptor>& cell = lattice.get(iX,iY,iZ);
                    Array<T,Descriptor<T>:: d> uLES;
                    cell.computeVelocity(uLES);

                    Array<T,Descriptor<T>::d> xPrime = uLES- VectorTemplate<T,Descriptor>::scalarProduct(uLES,n)*n;
                    xPrime /= std::sqrt(VectorTemplate<T,Descriptor>::normSqr(xPrime)); // new x basis vector

                    T uLESPrime = VectorTemplate<T,Descriptor>::scalarProduct(uLES,xPrime);

                    WallLawModel<T,Descriptor> *model;
                    if (lawKind == lawNature::oneD) {
                        Array<T,Descriptor<T>::d> drho; drho.resetToZero();
                        //         T rho_p1 = lattice.get(nextX+1, nextY, nextZ).computeDensity();
                        //         T rho_m1 = lattice.get(nextX-1, nextY, nextZ).computeDensity();
                        //         drho[0] = (rho_p1-rho_m1) / (T)2;
                        // 
                        //         rho_p1 = lattice.get(nextX, nextY+1, nextZ).computeDensity();
                        //         rho_m1 = lattice.get(nextX, nextY-1, nextZ).computeDensity();
                        //         drho[1] = (rho_p1-rho_m1) / (T)2;
                        
                        //         for (plint iPop = 0; iPop < D2Q9Descriptor<T>::q; ++iPop) {
                            //             for (plint iA = 0; iA < D2Q9Descriptor<T>::d; ++iA) {
                                //                 T rhoTmp = lattice.get(nextX+D2Q9Descriptor<T>::c[iPop][iA],
                        //                                     nextY+D2Q9Descriptor<T>::c[iPop][iA],
                        //                                     nextZ).computeDensity();
                        //                 drho[iA] += D2Q9Descriptor<T>::t[iPop]*D2Q9Descriptor<T>::c[iPop][iA]*rhoTmp;
                        //             }
                        //         }
                        //         drho *= Descriptor<T>::invCs2;
                        // 
                        //         T drhoPrime = VectorTemplate<T,Descriptor>::scalarProduct(drho,xPrime);
                        //         drhoPrime *= Descriptor<T>::cs2;
                        //         drhoPrime /= rhoFilter;
                        
                        model = new OneDimEquation<T,Descriptor>(uLESPrime, nu0, T(), numQuadPoints);
                    } else if (lawKind == lawNature::muskerLaw) {
                        model = new MuskerLaw<T,Descriptor>(uLESPrime, nu0);
                    } else if (lawKind == lawNature::monkewitzLaw) {
                        model = new MonkewitzLaw<T,Descriptor>(uLESPrime, nu0);
                    } else {
                        model = 0;
                    }
                    PLB_ASSERT(model != 0);
                    ransVisc.get(iX+off.x, iY+off.y, iZ+off.z) = model->computeRANSviscosity(distance,model->computeFriction(distance));

                    delete model;
                }
            }
        }
    }
    virtual BoxComputeRansViscosity3D<T,Descriptor,direction,orientation>* clone() const {
        return new BoxComputeRansViscosity3D<T,Descriptor,direction,orientation>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
private:
    T distance, nu0;
    plint lawKind, numQuadPoints;
    Array<T,Descriptor<T>::d> n;
};

template<typename T, int iDim, int direction, int orientation>
class BoxDirectionalVorticity3D : public BoxProcessingFunctional3D_TT<T,iDim,T,iDim>
{
public:
    virtual void process(Box3D domain, TensorField3D<T,iDim> &vel,
                         TensorField3D<T,iDim> &vort)
    {
        Dot3D offset = computeRelativeDisplacement(vel, vort);
        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint iX2 = iX+offset.x;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint iY2 = iY+offset.y;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint iZ2 = iZ+offset.z;

                    vort.get(iX2,iY2,iZ2)[0] =
                        fdDataField::planeVorticityX(vel,direction,orientation, iX,iY,iZ);
                    vort.get(iX2,iY2,iZ2)[1] =
                        fdDataField::planeVorticityY(vel,direction,orientation, iX,iY,iZ);
                    vort.get(iX2,iY2,iZ2)[2] =
                        fdDataField::planeVorticityZ(vel,direction,orientation, iX,iY,iZ);
                }
            }
        }
    }
    virtual BoxDirectionalVorticity3D<T,iDim,direction,orientation>* clone() const {
        return new BoxDirectionalVorticity3D<T,iDim,direction,orientation>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
};

template<typename T, template<typename U> class Descriptor>
class BoxCopyExternalForceToTensorField3D : public BoxProcessingFunctional3D_LT<T,Descriptor,T,Descriptor<T>::d>
{
public:
    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor>& lattice,
                         TensorField3D<T,Descriptor<T>::d> &force)
    {
        Dot3D off = computeRelativeDisplacement(lattice, force);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    Cell<T,Descriptor>& cell = lattice.get(iX,iY,iZ);
                    Array<T,Descriptor<T>::d> f;
                    f.from_cArray(cell.getExternal(Descriptor<T>::ExternalField::forceBeginsAt));

                    force.get(iX+off.x, iY+off.y, iZ+off.z) = f;
                }
            }
        }
    }
    virtual BoxCopyExternalForceToTensorField3D<T,Descriptor>* clone() const {
        return new BoxCopyExternalForceToTensorField3D<T,Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
};

} // namespace plb

#endif  // BOUNDARY_LAYER_DATA_PROCESSOR_3D_H
