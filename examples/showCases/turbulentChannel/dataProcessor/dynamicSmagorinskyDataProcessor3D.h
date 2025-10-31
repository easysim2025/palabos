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

#ifndef DYNAMIC_SMAGORINSKY_DATA_PROCESSOR_3D_H
#define DYNAMIC_SMAGORINSKY_DATA_PROCESSOR_3D_H

#include "core/globalDefs.h"
#include "atomicBlock/dataProcessorWrapper3D.h"

namespace plb {

/** Computation of dynamic Smagorinsky procedure as proposed in
 * the paper of Premnath et al.: Dynamic subgrid scale modeling
 * of turbulent flows using lattice-Boltzmann method, Physica A, 2009
 **/

// filtering for a tensor field functional
template<typename T, int direction>
class BoxDirectedFilterScalarFieldFunctional3D :
    public BoxProcessingFunctional3D_SS<T,T>
{
public:
    BoxDirectedFilterScalarFieldFunctional3D()
    {
        c.resetToZero();
        c[direction] = 1;
    }

    virtual void process(Box3D domain, ScalarField3D<T>& bare,
                                       ScalarField3D<T>& filtered) {
        Dot3D offset = computeRelativeDisplacement(bare, filtered);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint oX = iX + offset.x;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint oY = iY + offset.y;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint oZ = iZ + offset.z;

                    T bareTmp    = bare.get(iX,iY,iZ);
                    T bare_p1 = bare.get(iX+c[0],iY+c[1],iZ+c[2]);
                    T bare_m1 = bare.get(iX-c[0],iY-c[1],iZ-c[2]);

                    filtered.get(oX,oY,oZ) = (T)1/(T)4 * (bare_p1 + (T)2*bareTmp + bare_m1);
                }
            }
        }
    }

    virtual BoxDirectedFilterScalarFieldFunctional3D<T,direction>* clone() const {
        return new BoxDirectedFilterScalarFieldFunctional3D<T,direction>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
private:
    Array<plint,3> c;
};

// filtering for a tensor field functional
template<typename T, int nDim, int direction>
class BoxDirectedFilterTensorFieldFunctional3D :
    public BoxProcessingFunctional3D_TT<T,nDim,T,nDim>
{
public:
    BoxDirectedFilterTensorFieldFunctional3D()
    {
        c.resetToZero();
        c[direction] = 1;
    }

    virtual void process(Box3D domain, TensorField3D<T,nDim>& bare,
                                       TensorField3D<T,nDim>& filtered) {
        Dot3D offset = computeRelativeDisplacement(bare, filtered);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint oX = iX + offset.x;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint oY = iY + offset.y;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint oZ = iZ + offset.z;

                    for (plint iA = 0; iA < nDim; ++iA) {
                        T bareTmp    = bare.get(iX,iY,iZ)[iA];
                        T bare_p1 = bare.get(iX+c[0],iY+c[1],iZ+c[2])[iA];
                        T bare_m1 = bare.get(iX-c[0],iY-c[1],iZ-c[2])[iA];

                        filtered.get(oX,oY,oZ)[iA] = (T)1/(T)4 * (bare_p1 + (T)2*bareTmp + bare_m1);
                    }
                }
            }
        }
    }

    virtual BoxDirectedFilterTensorFieldFunctional3D<T,nDim,direction>* clone() const {
        return new BoxDirectedFilterTensorFieldFunctional3D<T,nDim,direction>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
private:
    Array<plint,3> c;
};

// computation of the resolved turbulent stress tensor from filtered velocity and velocity velocity "squared"
template<typename T, template<typename U> class Descriptor>
class BoxComputeResolvedTurbulentStressFunctional3D :
    public BoxProcessingFunctional3D
{
public:
    BoxComputeResolvedTurbulentStressFunctional3D()
    {  }

    virtual void processGenericBlocks(Box3D domain, std::vector<AtomicBlock3D*> blocks) {

        PLB_PRECONDITION( blocks.size()==3 );
        TensorField3D<T,Descriptor<T>::d>& velBar =
            *dynamic_cast<TensorField3D<T,Descriptor<T>::d>*>(blocks[0]);
        TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>& velSqrBar =
            *dynamic_cast<TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>*>(blocks[1]);
        TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>& resStress =
            *dynamic_cast<TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>*>(blocks[2]);

        Dot3D oVelVel2   = computeRelativeDisplacement(velBar, velSqrBar);
        Dot3D oVelStress = computeRelativeDisplacement(velBar, resStress);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint oX_VV2 = iX + oVelVel2.x;
            plint oX_VS = iX + oVelStress.x;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint oY_VV2 = iY + oVelVel2.y;
                plint oY_VS  = iY + oVelStress.y;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint oZ_VV2 = iZ + oVelVel2.z;
                    plint oZ_VS  = iZ + oVelStress.z;

                    plint iPi = 0;
                    for (plint iA = 0; iA < Descriptor<T>::d; ++iA) {
                        for (plint iB = iA; iB < Descriptor<T>::d; ++iB) {
                            T velA  = velBar.get(iX,iY,iZ)[iA];
                            T velB  = velBar.get(iX,iY,iZ)[iB];
                            T velAB = velSqrBar.get(oX_VV2,oY_VV2,oZ_VV2)[iPi];

                            resStress.get(oX_VS,oY_VS,oZ_VS)[iPi] = velAB - velA*velB;

                            ++iPi;
                        }
                    }
                }
            }
        }
    }

    virtual BoxComputeResolvedTurbulentStressFunctional3D<T,Descriptor>* clone() const {
        return new BoxComputeResolvedTurbulentStressFunctional3D<T,Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::nothing;
        modified[2] = modif::staticVariables;
    }
};

// computation of the resolved turbulent stress tensor from filtered velocity and velocity velocity "squared"
template<typename T, template<typename U> class Descriptor>
class BoxComputeResolvedSubgridStressFunctional3D :
    public BoxProcessingFunctional3D
{
public:
    BoxComputeResolvedSubgridStressFunctional3D(T deltaT_) : deltaT(deltaT_)
    {  }

    virtual void processGenericBlocks(Box3D domain, std::vector<AtomicBlock3D*> blocks) {
        PLB_PRECONDITION( blocks.size()==4 );
        ScalarField3D<T>& sNormBar = *dynamic_cast<ScalarField3D<T>*>(blocks[0]);
        TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>& sBar =
            *dynamic_cast<TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>*>(blocks[1]);
        TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>& sNormSbar =
            *dynamic_cast<TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>*>(blocks[2]);
        TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>& resSubgrid =
            *dynamic_cast<TensorField3D<T,SymmetricTensorImpl<T,Descriptor<T>::d>::n>*>(blocks[3]);
            
        Dot3D offS   = computeRelativeDisplacement(sNormBar, sBar);
        Dot3D offSNS = computeRelativeDisplacement(sNormBar, sNormSbar);
        Dot3D offRS  = computeRelativeDisplacement(sNormBar, resSubgrid);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint oX_S   = iX + offS.x;
            plint oX_SNS = iX + offSNS.x;
            plint oX_RS  = iX + offRS.x;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint oY_S   = iY + offS.y;
                plint oY_SNS = iY + offSNS.y;
                plint oY_RS  = iY + offRS.y;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint oZ_S   = iZ + offS.z;
                    plint oZ_SNS = iZ + offSNS.z;
                    plint oZ_RS  = iZ + offRS.z;

                    T snBar  = sNormBar.get(iX,iY,iZ);
                    for (plint iA = 0; iA < SymmetricTensorImpl<T,Descriptor<T>::d>::n; ++iA) {
                        T sB   = sBar.get(oX_S,oY_S,oZ_S)[iA];
                        T snsBar = sNormSbar.get(oX_SNS,oY_SNS,oZ_SNS)[iA];

//                         pcout << deltaT*deltaT * snBar * sB - snsBar << " " << std::endl;

                        resSubgrid.get(oX_RS,oY_RS,oZ_RS)[iA] = (T)2* (snsBar - deltaT*deltaT * snBar * sB);
                    }
                }
            }
        }
    }

    virtual BoxComputeResolvedSubgridStressFunctional3D<T,Descriptor>* clone() const {
        return new BoxComputeResolvedSubgridStressFunctional3D<T,Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::nothing;
        modified[1] = modif::nothing;
        modified[2] = modif::nothing;
        modified[3] = modif::staticVariables;
    }

private:
    T deltaT;
};

} // namespace plb

#endif  // DYNAMIC_SMAGORINSKY_PROCESSOR_3D_H
