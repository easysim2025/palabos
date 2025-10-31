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

#ifndef SMAGORINSKY_PROCESSOR_3D_H
#define SMAGORINSKY_PROCESSOR_3D_H

#include "core/globalDefs.h"
#include "atomicBlock/dataProcessorWrapper3D.h"

namespace plb {

template<typename T, template<typename U> class Descriptor>
class ComputeSmagoOmegaFunctional3D : public BoxProcessingFunctional3D_L<T,Descriptor>
{
public:
    ComputeSmagoOmegaFunctional3D(T omega0_, T cSmago_) : omega0(omega0_), cSmago(cSmago_)
    {  }
    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor>& lattice) {
        typedef SymmetricTensorImpl<T,Descriptor<T>::d> tensor;

        TensorField3D<T,Descriptor<T>::d> velocity(lattice.getNx()+2, lattice.getNy()+2, lattice.getNz()+2 );
        for (plint iX=domain.x0; iX<=domain.x1+2; ++iX) {
            plint vX = iX - domain.x0;
            for (plint iY=domain.y0; iY<=domain.y1+2; ++iY) {
                plint vY = iY - domain.y0;
                for (plint iZ=domain.z0; iZ<=domain.z1+2; ++iZ) {
                    plint vZ = iZ - domain.z0;
                    lattice.get(iX-1,iY-1,iZ-1).computeVelocity(velocity.get(vX,vY,vZ));
                }
            }
        }

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint vX = iX - domain.x0+1;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint vY = iY - domain.y0+1;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint vZ = iZ - domain.z0+1;
                    
                    Array<T,tensor::n> el;
                    el[tensor::xx] = fdDataField::bulkXderiv(velocity, vX, vY, vZ, 0);
                    el[tensor::xy] = ( fdDataField::bulkXderiv(velocity, vX, vY, vZ, 1) +
                                    fdDataField::bulkYderiv(velocity, vX, vY, vZ, 0) ) / (T)2;
                    el[tensor::xz] = ( fdDataField::bulkXderiv(velocity, vX, vY, vZ, 2) +
                                    fdDataField::bulkZderiv(velocity, vX, vY, vZ, 0) ) / (T)2;
                    el[tensor::yy] = fdDataField::bulkYderiv(velocity, vX, vY, vZ, 1);
                    el[tensor::yz] = ( fdDataField::bulkYderiv(velocity, vX, vY, vZ, 2) +
                                    fdDataField::bulkZderiv(velocity, vX, vY, vZ, 1) ) / (T)2;
                    el[tensor::zz] = fdDataField::bulkZderiv(velocity, vX, vY, vZ, 2);

                    T nuT = cSmago * cSmago * std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(el));
                    T nu0 = Descriptor<T>::cs2*((T)1/omega0-0.5);

                    T nuTot = nu0 + nuT;
                    T omega = (T)1/(0.5+nuTot * Descriptor<T>::invCs2);

                    lattice.get(iX,iY,iZ).getDynamics().setOmega(omega);
                }
            }
        }
    }
    virtual ComputeSmagoOmegaFunctional3D<T,Descriptor>* clone() const {
        return new ComputeSmagoOmegaFunctional3D<T,Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::dynamicVariables;
    }
private:
    T omega0, cSmago;    //< "Laminar" relaxation parameter, used when the strain-rate is zero.
};

template<typename T, template<typename U> class Descriptor>
class ComputeLocalSmagoOmegaFunctional3D : public BoxProcessingFunctional3D_L<T,Descriptor>
{
public:
    ComputeLocalSmagoOmegaFunctional3D(T omega0_, T cSmago_) : omega0(omega0_), cSmago(cSmago_)
    {  }
    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor>& lattice) {
        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    Cell<T,Descriptor>& cell = lattice.get(iX,iY,iZ);
                    
                    T rhoBar = T();
                    Array<T,Descriptor<T>::d> j;
                    Array<T,SymmetricTensor<T,Descriptor>::n> PiNeq;
                    momentTemplates<T,Descriptor>::compute_rhoBar_j_PiNeq(cell, rhoBar, j, PiNeq);
                    T rho = Descriptor<T>::fullRho(rhoBar);

                    T tau = (T)1/omega0;

                    T normPiNeq = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(PiNeq));
                    normPiNeq *= (T)2*rho*util::sqr(Descriptor<T>::cs2*cSmago*cSmago);
                    
                    T tauSGS = T();
                    if (normPiNeq != T()) { // test to avoid division per 0
                        Array<T,SymmetricTensor<T,Descriptor>::n> S =
                                (-rho*tau*Descriptor<T>::cs2+std::sqrt(util::sqr(rho*tau*Descriptor<T>::cs2)+normPiNeq)) / normPiNeq * PiNeq;

                        T sNorm = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));
                    
                        tauSGS = cSmago*cSmago*sNorm*Descriptor<T>::invCs2;
                    }

                    T omega = (T)1/(tau+tauSGS);

                    cell.getDynamics().setOmega(omega);
                }
            }
        }
    }
    virtual ComputeLocalSmagoOmegaFunctional3D<T,Descriptor>* clone() const {
        return new ComputeLocalSmagoOmegaFunctional3D<T,Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::dynamicVariables;
    }
private:
    T omega0, cSmago;    //< "Laminar" relaxation parameter, used when the strain-rate is zero.
};


template<typename T, template<typename U> class Descriptor, int direction, int orientation>
class ComputeMomentumBalanceOmegaFunctional3D : public BoxProcessingFunctional3D_LT<T,Descriptor,T,4>
{
public:
    ComputeMomentumBalanceOmegaFunctional3D(T distance_, T nu0_, plint lawKind_) :
        distance(distance_), nu0(nu0_), lawKind(lawKind_)
    {
        n[0] = (direction==0) ? -orientation : 0;
        n[1] = (direction==1) ? -orientation : 0;
        n[2] = (direction==2) ? -orientation : 0;
    }
    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor>& lattice,
                                       TensorField3D<T,4> &others)
    {
        Dot3D off = computeRelativeDisplacement(lattice,others);
        plint time = lattice.getTimeCounter().getTime();

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint oX = iX + off.x;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint oY = iY + off.y;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint oZ = iZ + off.z;
                    
                    Cell<T,Descriptor>& cellOne = lattice.get(iX,iY,iZ);

                    plint nextX = iX + n[0]; plint nextY = iY + n[1]; plint nextZ = iZ + n[2]; // new z basis vector
                    Cell<T,Descriptor>& cellTwo = lattice.get(nextX,nextY,nextZ);

                    Array<T,Descriptor<T>:: d> uOne, uTwo;
                    cellOne.computeVelocity(uOne);
                    cellTwo.computeVelocity(uTwo);

                    T du_dyOne, du_dyTwo, nuOne, nuTwo;
                    velDerivAndViscosity(uOne, distance, du_dyOne, nuOne);
                    velDerivAndViscosity(uTwo, (T)1+distance, du_dyTwo, nuTwo);

                    others.get(oX,oY,oZ)[0] += nuOne;
                    others.get(oX,oY,oZ)[1] += du_dyOne;
                    others.get(oX,oY,oZ)[2] += nuTwo;
                    others.get(oX,oY,oZ)[3] += du_dyTwo;

                    T nuTotOne    = others.get(oX,oY,oZ)[0];
                    T du_dyTotOne = others.get(oX,oY,oZ)[1];
                    T nuTotTwo    = others.get(oX,oY,oZ)[2];
                    T du_dyTotTwo = others.get(oX,oY,oZ)[3];

                    T nuAvgOne = nuTotOne / ((T)time+(T)1);
                    T du_dyAvgOne = du_dyTotOne / ((T)time+(T)1);
                    T nuAvgTwo = nuTotTwo / ((T)time+(T)1);
                    T du_dyAvgTwo = du_dyTotTwo / ((T)time+(T)1);
                    
                    T nuTarget = (nu0 + nuAvgTwo) * du_dyAvgTwo / du_dyAvgOne - nu0;
                    T nu = nuTarget / nuAvgOne * nuOne;

//                     pcout << time << " " << nu0 << " " << nu << std::endl;

                    T omega = (T)1/(nu * Descriptor<T>::invCs2+(T)0.5);

                    cellOne.getDynamics().setOmega(omega);
                }
            }
        }
    }

    void velDerivAndViscosity(Array<T,Descriptor<T>::d> u, T dist, T &du_dy, T &nu) const {
        Array<T,Descriptor<T>::d> xPrime = u- VectorTemplate<T,Descriptor>::scalarProduct(u,n)*n;
        xPrime /= std::sqrt(VectorTemplate<T,Descriptor>::normSqr(xPrime)); // new x basis vector

        T uPrime = VectorTemplate<T,Descriptor>::scalarProduct(u,xPrime);

        T tauW = T();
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
            
            model = new OneDimEquation<T,Descriptor>(uPrime, nu0, T(), 10);
        } else if (lawKind == lawNature::muskerLaw) {
            model = new MuskerLaw<T,Descriptor>(uPrime, nu0);
        } else if (lawKind == lawNature::monkewitzLaw) {
            model = new MonkewitzLaw<T,Descriptor>(uPrime, nu0);
        } else {
            model = 0;
        }
        PLB_ASSERT(model != 0);
        du_dy = model->computeVelocityDeriv(distance,tauW);
        nu    = model->computeRANSviscosity(distance,tauW);

        delete model;
    }
    virtual ComputeMomentumBalanceOmegaFunctional3D<T,Descriptor,direction,orientation>* clone() const {
        return new ComputeMomentumBalanceOmegaFunctional3D<T,Descriptor,direction,orientation>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::dynamicVariables;
        modified[1] = modif::staticVariables;
    }
private:
    T distance, nu0;    //< "Laminar" relaxation parameter, used when the strain-rate is zero.
    plint lawKind;
    Array<T,Descriptor<T>::d> n;
};

template<typename T, template<typename U> class Descriptor>
class ComputeSelectiveLocalSmagoOmegaFunctional3D : public BoxProcessingFunctional3D_LT<T,Descriptor,T,Descriptor<T>::d>
{
public:
    ComputeSelectiveLocalSmagoOmegaFunctional3D(T nu0_, T cSmago_, T theta0_) : nu0(nu0_), cSmago(cSmago_),
        theta0(std::atan((T)1)*(T)4/(T)180*theta0_)
    {
        omega0 = (T)1/(Descriptor<T>::invCs2*nu0 + (T)0.5);
    }
    
    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor> &lattice, TensorField3D<T,Descriptor<T>::d> &vort) {
        using namespace descriptors;

        Dot3D vortOff    = computeRelativeDisplacement(lattice,vort);

        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            plint vX  = iX + vortOff.x;
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                plint vY  = iY + vortOff.y;
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    plint vZ  = iZ + vortOff.z;

                    Array<T,Descriptor<T>::d> om = vort.get(vX,vY,vZ);
                    Array<T,Descriptor<T>::d> avgOm = vort.get(vX,vY,vZ);
//                     Array<T,Descriptor<T>::d> avgOm; avgOm.resetToZero();
                    for (plint iPop = 1; iPop < D3Q27Descriptor<T>::q; ++iPop) {
                        avgOm += vort.get(vX+D3Q27Descriptor<T>::c[iPop][0],vY+D3Q27Descriptor<T>::c[iPop][1],vZ+D3Q27Descriptor<T>::c[iPop][2]);
                    }
                    avgOm /= (T)D3Q27Descriptor<T>::q;
                    
                    Cell<T,Descriptor>& cell = lattice.get(iX,iY,iZ);

                    T rhoBar = T();
                    Array<T,Descriptor<T>::d> j;
                    Array<T,SymmetricTensor<T,Descriptor>::n> PiNeq;
                    momentTemplates<T,Descriptor>::compute_rhoBar_j_PiNeq(cell, rhoBar, j, PiNeq);
                    T rho = Descriptor<T>::fullRho(rhoBar);

                    T tau = (T)1/omega0;

                    T normPiNeq = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(PiNeq));
                    normPiNeq *= (T)2*rho*util::sqr(Descriptor<T>::cs2*cSmago*cSmago);

                    T nuSGS = T();
                    if (normPiNeq != T()) { // test to avoid division per 0
                        Array<T,SymmetricTensor<T,Descriptor>::n> S =
                                (-rho*tau*Descriptor<T>::cs2+std::sqrt(util::sqr(rho*tau*Descriptor<T>::cs2)+normPiNeq)) / normPiNeq * PiNeq;

                        T sNorm = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S));

                        nuSGS = cSmago*cSmago*sNorm;
                    }
                    T denum = norm(om) * norm(avgOm);
                    T theta = (T)1;
                    if (denum > 1.0e-13) {
                        theta = std::asin(norm(crossProduct<T>(om,avgOm)) / denum);
                    }
                    T fun = (T)1;
                    if (theta < theta0) {
                        T tanSqr     = util::sqr(std::tan((T)theta/(T)2));
                        T tanZeroSqr = util::sqr(std::tan((T)theta0/(T)2));
                        fun = util::sqr(tanSqr / tanZeroSqr);
                    }
//                     else {
//                         pcout << theta*180/pi << std::endl;
//                     }
                    
//                     pcout << theta << " " << theta * 180 / pi << " " << 1.65*fun << std::endl;

                    nuSGS *= (T)1.65*fun;
                    
                    T nuTot = nu0 + nuSGS;

                    T omega = (T)1/(Descriptor<T>::invCs2*nuTot + (T)0.5);

                    cell.getDynamics().setOmega(omega);
                }
            }
        }
    }
    virtual ComputeSelectiveLocalSmagoOmegaFunctional3D<T,Descriptor>* clone() const {
        return new ComputeSelectiveLocalSmagoOmegaFunctional3D<T,Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::dynamicVariables;
        modified[1] = modif::nothing;
    }
private:
    T nu0, cSmago;
    T omega0;
    T theta0;
};


template<typename T, template<typename U> class Descriptor>
class ComputeShearImprovedLocalSmagoOmegaFunctional3D : public BoxProcessingFunctional3D_L<T,Descriptor>
{
public:
    ComputeShearImprovedLocalSmagoOmegaFunctional3D(T omega0_, T cSmago_, T avgFactor_) :
        omega0(omega0_), cSmago(cSmago_), avgFactor(avgFactor_)
    {  }
    virtual void process(Box3D domain, BlockLattice3D<T,Descriptor>& lattice) {
        for (plint iX=domain.x0; iX<=domain.x1; ++iX) {
            for (plint iY=domain.y0; iY<=domain.y1; ++iY) {
                for (plint iZ=domain.z0; iZ<=domain.z1; ++iZ) {
                    Cell<T,Descriptor>& cell = lattice.get(iX,iY,iZ);

                    T rhoBar = T();
                    Array<T,Descriptor<T>::d> j;
                    Array<T,SymmetricTensor<T,Descriptor>::n> PiNeq;
                    momentTemplates<T,Descriptor>::compute_rhoBar_j_PiNeq(cell, rhoBar, j, PiNeq);
                    T rho = Descriptor<T>::fullRho(rhoBar);

                    T tau = (T)1/omega0;

                    T normPiNeq = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(PiNeq));
                    normPiNeq *= (T)2*rho*util::sqr(Descriptor<T>::cs2*cSmago*cSmago);

                    Array<T,SymmetricTensor<T,Descriptor>::n> S; S.resetToZero();
                    if (normPiNeq != T()) { // test to avoid division per 0
                         S = (-rho*tau*Descriptor<T>::cs2+std::sqrt(util::sqr(rho*tau*Descriptor<T>::cs2)+normPiNeq)) / normPiNeq * PiNeq;
                    }

                    Array<T,SymmetricTensor<T,Descriptor>::n> Shist;
                    Shist.from_cArray(cell.getExternal(Descriptor<T>::ExternalField::symTensorBeginsAt));

                    T sNorm = std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(S))
                            - std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(Shist));
                    
                    Shist *= ((T)1-avgFactor);
                    Shist += avgFactor*S;
                    Shist.to_cArray(cell.getExternal(Descriptor<T>::ExternalField::symTensorBeginsAt));

                    T tauSGS = cSmago*cSmago*sNorm*Descriptor<T>::invCs2;
                    T omega = (T)1/(tau+tauSGS);

                    if (omega > omega0) omega = omega0;

                    cell.getDynamics().setOmega(omega);
                }
            }
        }
    }
    virtual ComputeShearImprovedLocalSmagoOmegaFunctional3D<T,Descriptor>* clone() const {
        return new ComputeShearImprovedLocalSmagoOmegaFunctional3D<T,Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT>& modified) const {
        modified[0] = modif::dynamicVariables;
    }
private:
    T omega0, cSmago;    //< "Laminar" relaxation parameter, used when the strain-rate is zero.
    T avgFactor; // < Factor used for the time average of the Shear Improved model
};

} // namespace plb

#endif  // DYNAMIC_SMAGORINSKY_PROCESSOR_3D_H
