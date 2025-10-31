/* This file is part of the Palabos library.
 * Copyright (C) 2009, 2010 Jonas Latt
 * E-mail contact: jonas@lbmethod.org
 * The most recent release of Palabos can be downloaded at
 * <http://www.lbmethod.org/palabos/>
 *
 * The library Palabos is free software: you can redistribute it and/or
 * modify it under the terms of the GNU General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * The library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef WALL_LAW_BOUNDARY_PROCESSOR_3D_HH
#define WALL_LAW_BOUNDARY_PROCESSOR_3D_HH

#include "wallModelBoundaryProcessor3D.h"
#include "finiteDifference/finiteDifference3D.h"
#include "atomicBlock/blockLattice3D.h"
#include "latticeBoltzmann/offEquilibriumTemplates.h"
#include "latticeBoltzmann/geometricOperationTemplates.h"
#include "latticeBoltzmann/nearestNeighborLattices2D.h"
#include "latticeBoltzmann/nearestNeighborLattices2D.hh"
#include "core/processorIdentifiers3D.h"
#include "../wallModels/wallLawModelsHelpers.h"
#include "chapmanEnskogHelpers.h"
#include <typeinfo>
#include <iomanip>
#include "boundaryCondition/generalizedIncompressibleBoundaryTemplates.h"

namespace plb {

struct uzInterp {
    enum { zero, first, second, extrapolation, log };
};

struct piInterp {
    enum { zero, extrapolation, local, bLayer };
};

struct bcNature {
    enum { local, fd, fdGradient };
};

struct lawNature {
    enum { oneD, muskerLaw, monkewitzLaw };
};

struct viscNature {
    enum { rans, smago, nothing };
};

struct firstCellNature {
    enum { rans, smago, streamwise, vorticity, nothing, dynSmago, entropic, adm };
};

namespace fdBoundaryAlgorithm {

template <typename T, template <typename U> class Descriptor>
T computeForceTerm(
    plint iPop, const Array<T, Descriptor<T>::d> &u, const Array<T, Descriptor<T>::d> &force,
    T omega)
{
    T c_u = T();
    for (int iD = 0; iD < Descriptor<T>::d; ++iD) {
        c_u += Descriptor<T>::c[iPop][iD] * u[iD];
    }
    c_u *= Descriptor<T>::invCs2 * Descriptor<T>::invCs2;
    T forceTerm = T();
    for (int iD = 0; iD < Descriptor<T>::d; ++iD) {
        forceTerm += (((T)Descriptor<T>::c[iPop][iD] - u[iD]) * Descriptor<T>::invCs2
                      + c_u * (T)Descriptor<T>::c[iPop][iD])
                     * force[iD];
    }
    forceTerm *= Descriptor<T>::t[iPop];
    forceTerm *= 1 - omega / (T)2;

    return forceTerm;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
T computeMassConservingDensity(
    const Cell<T, Descriptor> &cell, const Array<T, Descriptor<T>::d> &u, T uSqr,
    const Array<T, Descriptor<T>::d> &force, T omega)
{
    std::vector<plint> const &normalIndices =
        indexTemplates::subIndex<Descriptor<T>, direction, orientation>();

    T rhoNormal = T();
    T rhoU = T();
    T oneMinusOmega = (T)1 - omega;
    //     pcout << direction << " " << orientation << std::endl;
    std::vector<T> feq(normalIndices.size()), fneq(normalIndices.size());
    for (pluint fIndex = 0; fIndex < normalIndices.size(); ++fIndex) {
        //         pcout << normalIndices[fIndex] << " ";
        rhoNormal += fullF<T, Descriptor>(cell[normalIndices[fIndex]], normalIndices[fIndex]);
        plint iPop = indexTemplates::opposite<Descriptor<T> >(normalIndices[fIndex]);
        rhoNormal -= oneMinusOmega * fullF<T, Descriptor>(cell[iPop], iPop);
        rhoU += (T)omega
                * generalizedIncomprBoundaryTemplates<T, Descriptor>::equilibrium_ma2_over_rho(
                    iPop, u, uSqr);
        rhoNormal -= fdBoundaryAlgorithm::computeForceTerm<T, Descriptor>(iPop, u, force, omega);
    }
    //     pcout << std::endl;
    T rho = rhoNormal / rhoU;

    return rho;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
T computeRhoBar(const Cell<T, Descriptor> &cell, const Array<T, Descriptor<T>::d> &u)
{
    std::vector<plint> const &onWallIndices =
        indexTemplates::subIndex<Descriptor<T>, direction, 0>();

    std::vector<plint> const &normalIndices =
        indexTemplates::subIndex<Descriptor<T>, direction, orientation>();

    T rhoOnWall = T();
    for (pluint fIndex = 0; fIndex < onWallIndices.size(); ++fIndex) {
        rhoOnWall += cell[onWallIndices[fIndex]];
    }

    T rhoNormal = T();
    for (pluint fIndex = 0; fIndex < normalIndices.size(); ++fIndex) {
        rhoNormal += cell[normalIndices[fIndex]];
    }

    T velNormal =
        (T)orientation * (u[direction] - 0.5 * getExternalForceComponent(cell, direction));
    T rhoBar = ((T)2 * rhoNormal + rhoOnWall - Descriptor<T>::SkordosFactor() * velNormal)
               / ((T)1 + velNormal);

    return rhoBar;
}

}  // namespace fdBoundaryAlgorithm

////////  DefineRansViscosityFunctional3D ///////////////////////////////////
template <typename T, template <typename U> class Descriptor, int direction, int orientation>
DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation>::
    DefineRansViscosityFunctional3D(
        T distance_, T nu0_, plint lawKind_, T cSmago_, bool rhoFiltering_, bool velFiltering_,
        bool piFiltering_, bool useRotation_, plint numQuadPoints_) :
    distance(distance_),
    nu0(nu0_),
    relError(1.0e-12),
    lawKind(lawKind_),
    cSmago(cSmago_),
    rhoFiltering(rhoFiltering_),
    velFiltering(velFiltering_),
    piFiltering(piFiltering_),
    useRotation(useRotation_),
    numQuadPoints(numQuadPoints_)
{
    n[0] = (direction == 0) ? -orientation : 0;
    n[1] = (direction == 1) ? -orientation : 0;
    n[2] = (direction == 2) ? -orientation : 0;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation>::process(
    Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
{
    using namespace descriptors;
    typedef SymmetricTensorImpl<T, Descriptor<T>::d> S;
    typedef ChapmanEnskog<T, Descriptor> CE;
    typedef Descriptor<T> D;

    PLB_ASSERT(domain.x0 == domain.x1 || domain.y0 == domain.y1 || domain.z0 == domain.z1);

    if (rhoFiltering || velFiltering || piFiltering) {
        ScalarField3D<T> rhoBar(lattice.getNx() + 2, lattice.getNy() + 2, lattice.getNz() + 2);
        TensorField3D<T, Descriptor<T>::d> j(
            lattice.getNx() + 2, lattice.getNy() + 2, lattice.getNz() + 2);
        TensorField3D<T, SymmetricTensor<T, Descriptor>::n> piNeq(
            lattice.getNx() + 2, lattice.getNy() + 2, lattice.getNz() + 2);
        for (plint iX = domain.x0; iX <= domain.x1 + 2; ++iX) {
            plint vX = iX - domain.x0;
            for (plint iY = domain.y0; iY <= domain.y1 + 2; ++iY) {
                plint vY = iY - domain.y0;
                for (plint iZ = domain.z0; iZ <= domain.z1 + 2; ++iZ) {
                    plint vZ = iZ - domain.z0;

                    lattice.get(iX - 1, iY - 1, iZ - 1)
                        .getDynamics()
                        .computeRhoBarJPiNeq(
                            lattice.get(iX - 1, iY - 1, iZ - 1), rhoBar.get(vX, vY, vZ),
                            j.get(vX, vY, vZ), piNeq.get(vX, vY, vZ));
                }
            }
        }

        for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
            plint vX = iX - domain.x0 + 1;
            for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
                plint vY = iY - domain.y0 + 1;
                for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                    plint vZ = iZ - domain.z0 + 1;

                    Cell<T, Descriptor> &cell = lattice.get(iX, iY, iZ);
                    Dynamics<T, Descriptor> &dynamics = cell.getDynamics();

                    T rhoBarTmp = rhoBar.get(vX, vY, vZ);
                    Array<T, Descriptor<T>::d> jTmp = j.get(vX, vY, vZ);
                    Array<T, S::n> piTmp = piNeq.get(vX, vY, vZ);
                    T jSqrTmp = VectorTemplate<T, Descriptor>::normSqr(jTmp);

                    //                 plint weight = D2Q9Descriptor<T>::q-1;
                    //                plint weight = 1;

                    //                 T rhoBarFilter = (T)weight*rhoBarTmp;
                    T rhoBarFilter = (T)D2Q9Descriptor<T>::t[0] * rhoBarTmp;
                    //                 Array<T,Descriptor<T>::d> jFilter = (T)weight*jTmp;
                    Array<T, Descriptor<T>::d> jFilter = (T)D2Q9Descriptor<T>::t[0] * jTmp;
                    //                 Array<T,SymmetricTensor<T,Descriptor>::n> piFilter =
                    //                 (T)weight*piTmp;
                    Array<T, SymmetricTensor<T, Descriptor>::n> piFilter =
                        (T)D2Q9Descriptor<T>::t[0] * piTmp;
                    //                 plint norm = weight;
                    for (plint iPop = 1; iPop < D2Q9Descriptor<T>::q; ++iPop) {
                        plint nX = vX + D2Q9Descriptor<T>::c[iPop][0];
                        plint nY = vY + D2Q9Descriptor<T>::c[iPop][1];
                        plint nZ = vZ;

                        rhoBarFilter += D2Q9Descriptor<T>::t[iPop] * rhoBar.get(nX, nY, nZ);
                        jFilter += D2Q9Descriptor<T>::t[iPop] * j.get(nX, nY, nZ);
                        piFilter += D2Q9Descriptor<T>::t[iPop] * piNeq.get(nX, nY, nZ);
                        //                     ++norm ;
                    }
                    //                 rhoBarFilter /= (T)norm;
                    //                 jFilter      /= (T)norm;
                    //                 piFilter     /= (T)norm;

                    Array<T, Descriptor<T>::q> equ;
                    for (plint iPop = 0; iPop < D::q; ++iPop)
                        equ[iPop] = dynamics.computeEquilibrium(iPop, rhoBarTmp, jTmp, jSqrTmp);

                    Array<T, Descriptor<T>::q> decomp, decompEq;
                    ChapmanEnskog<T, Descriptor> ceHelper;

                    ceHelper.decompose(cell.getRawPopulations(), decomp);
                    ceHelper.decompose(equ, decompEq);

                    Array<T, Descriptor<T>::q> decompNeq = decomp - decompEq;

                    if (rhoFiltering) {
                        decompEq[CE::rho] = rhoBarFilter;
                    }
                    if (velFiltering) {
                        decompEq[CE::jx] = jFilter[0];
                        decompEq[CE::jy] = jFilter[1];
                        decompEq[CE::jz] = jFilter[2];

                        T invRho = D::invRho(rhoBarFilter);
                        decompEq[CE::xx] = util::sqr(jFilter[0]) * invRho;
                        decompEq[CE::yy] = util::sqr(jFilter[1]) * invRho;
                        decompEq[CE::zz] = util::sqr(jFilter[2]) * invRho;
                        decompEq[CE::xy] = jFilter[0] * jFilter[1] * invRho;
                        decompEq[CE::xz] = jFilter[0] * jFilter[2] * invRho;
                        decompEq[CE::yz] = jFilter[1] * jFilter[2] * invRho;
                    }
                    if (piFiltering) {
                        decompNeq[CE::xx] = piFilter[S::xx];
                        decompNeq[CE::xy] = piFilter[S::xy];
                        decompNeq[CE::xz] = piFilter[S::xz];
                        decompNeq[CE::yy] = piFilter[S::yy];
                        decompNeq[CE::yz] = piFilter[S::yz];
                        decompNeq[CE::zz] = piFilter[S::zz];
                    }

                    //                 plint iIni =
                    //                 1+Descriptor<T>::d+SymmetricTensor<T,Descriptor>::n; for
                    //                 (plint iPop = iIni; iPop < Descriptor<T>::q; ++iPop)
                    //                 decompNeq[iPop] = T();

                    decomp = decompEq + decompNeq;
                    for (plint iPop = 1 + Descriptor<T>::d + SymmetricTensor<T, Descriptor>::n;
                         iPop < Descriptor<T>::q; ++iPop)
                    {
                        decompNeq[iPop] = T();
                    }

                    ceHelper.recompose(cell.getRawPopulations(), decomp);

                    //                 processCell(iX,iY,iZ, decompEq, decompNeq, lattice);
                }
            }
        }
    }

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                Cell<T, Descriptor> &cell = lattice.get(iX, iY, iZ);
                Dynamics<T, Descriptor> &dynamics = cell.getDynamics();

                T rhoBar;
                Array<T, D::d> j;
                dynamics.computeRhoBarJ(cell, rhoBar, j);
                T jSqr = VectorTemplate<T, Descriptor>::normSqr(j);

                Array<T, Descriptor<T>::q> equ;
                for (plint iPop = 0; iPop < D::q; ++iPop)
                    equ[iPop] = dynamics.computeEquilibrium(iPop, rhoBar, j, jSqr);

                Array<T, Descriptor<T>::q> decomp, decompEq;
                ChapmanEnskog<T, Descriptor> ceHelper;

                ceHelper.decompose(cell.getRawPopulations(), decomp);
                ceHelper.decompose(equ, decompEq);

                Array<T, Descriptor<T>::q> decompNeq = decomp - decompEq;

                processCell(iX, iY, iZ, decompEq, decompNeq, lattice);
            }
        }
    }
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation>::processCell(
    plint iX, plint iY, plint iZ, const Array<T, Descriptor<T>::q> &decompEq,
    Array<T, Descriptor<T>::q> &decompNeq, BlockLattice3D<T, Descriptor> &lattice)
{
    using namespace descriptors;
    typedef SymmetricTensorImpl<T, Descriptor<T>::d> S;
    typedef ChapmanEnskog<T, Descriptor> CE;

    Cell<T, Descriptor> &cell = lattice.get(iX, iY, iZ);
    Dynamics<T, Descriptor> &dynamics = cell.getDynamics();

    T rho = cell.computeDensity();
    Array<T, Descriptor<T>::d> uLES;
    cell.computeVelocity(uLES);

    Array<T, Descriptor<T>::d> xPrime =
        (useRotation) ? uLES - VectorTemplate<T, Descriptor>::scalarProduct(uLES, n) * n
                      : Array<T, 3>(1.0, 0.0, 0.0);
    xPrime /= std::sqrt(VectorTemplate<T, Descriptor>::normSqr(xPrime));  // new x basis vector
    //     T uW = VectorTemplate<T,Descriptor>::scalarProduct(xPrime,uLES);

    Array<T, Descriptor<T>::d> yPrime;
    crossProduct(n, xPrime, yPrime);  // new y vector
    Eigen::Matrix3d invRot;           // rotation matrix between cartesian coordinates and ULES
    for (plint iA = 0; iA < Descriptor<T>::d; ++iA) {
        invRot(iA, 0) = xPrime[iA];
        invRot(iA, 1) = yPrime[iA];
        invRot(iA, 2) = n[iA];
    }
    if (std::fabs((invRot.fullPivLu().determinant() - (T)1)) > relError) {
        for (plint iA = 0; iA < Descriptor<T>::d; ++iA) {
            invRot(iA, 1) = -invRot(iA, 1);
        }
    }

    Eigen::Matrix3d rot = invRot.transpose();
#ifdef PLB_DEBUG
    T detOne = std::fabs((invRot.fullPivLu().determinant() - (T)1));
    PLB_ASSERT(detOne < relError);
    detOne = std::fabs((rot.fullPivLu().determinant() - (T)1));
    PLB_ASSERT(detOne < relError);
    T relErrorInv = std::fabs((rot * invRot).norm() - std::sqrt((T)3));
    PLB_ASSERT(relErrorInv < relError);
#endif

    T uLESPrime = VectorTemplate<T, Descriptor>::scalarProduct(uLES, xPrime);

    WallLawModel<T, Descriptor> *model;
    if (lawKind == lawNature::oneD) {
        model = new OneDimEquation<T, Descriptor>(uLESPrime, nu0, T(), numQuadPoints);
    } else if (lawKind == lawNature::muskerLaw) {
        model = new MuskerLaw<T, Descriptor>(uLESPrime, nu0);
    } else if (lawKind == lawNature::monkewitzLaw) {
        model = new MonkewitzLaw<T, Descriptor>(uLESPrime, nu0);
    } else {
        model = 0;
    }
    PLB_ASSERT(model != 0);

    T tauW = model->computeFriction(distance);

    //     Cell<T,Descriptor>& cellPrev = lattice.get(iX,iY,iZ+orientation);
    //     Eigen::Matrix3d stressPrev = computeStressNext(cellPrev,rot,invRot);
    // //     Cell<T,Descriptor>& cellNext = lattice.get(iX,iY,iZ-orientation);
    // //     Eigen::Matrix3d stressPrev = computeStressNext(cellNext,rot,invRot);
    // //     Eigen::Matrix3d stressPrev = (computeStressNext(cellNext,rot,invRot) +
    // computeStressNext(cellPrev,rot,invRot)) / (T)2;
    //
    //     Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
    //     T nuTot = cSmago*model->computeRANSviscosity(distance,tauW) ;
    // //     T nuTot = std::fabs(stressPrev(0,2) /
    // ((T)2*rho*model->computeVelocityDeriv(distance,tauW)));
    // //     T nuTot = D::cs2*((T)1/cellPrev.getDynamics().getOmega()-0.5);
    // //     nuTot += D::cs2*((T)1/cellNext.getDynamics().getOmega()-0.5);
    // //     nuTot /= (T)3;
    //
    //     T omega = (T)1/((T)0.5+nuTot*Descriptor<T>::invCs2);
    //     dynamics.setOmega(omega);
    //     T tau = (T)1/omega;
    //     T prefact = (T)2 * tau / ((T)2*tau - (T)1);
    //     T invPrefact = (T)1/prefact;
    //     stress(0,0) = decompNeq[CE::xx] * invPrefact;
    //     stress(1,1) = decompNeq[CE::yy] * invPrefact;
    //     stress(2,2) = decompNeq[CE::zz] * invPrefact;
    //     stress(0,1) = decompNeq[CE::xy] * invPrefact; stress(1,0) = stress(0,1);
    //     stress(0,2) = decompNeq[CE::xz] * invPrefact; stress(2,0) = stress(0,2);
    //     stress(1,2) = decompNeq[CE::yz] * invPrefact; stress(2,1) = stress(1,2);
    //
    //     Array<T,3> d_p;
    //     T rho_p1 = lattice.get(iX+1, iY, iZ).computeDensity();
    //     T rho_m1 = lattice.get(iX-1, iY, iZ).computeDensity();
    //     d_p[0] = (rho_p1-rho_m1) / (T)2 * D::cs2;
    //     rho_p1 = lattice.get(iX, iY+1, iZ).computeDensity();
    //     rho_m1 = lattice.get(iX, iY-1, iZ).computeDensity();
    //     d_p[1] = (rho_p1-rho_m1) / (T)2 * D::cs2;
    //     rho_p1 = lattice.get(iX, iY, iZ+1).computeDensity();
    //     rho_m1 = lattice.get(iX, iY, iZ-1).computeDensity();
    //     d_p[2] = (rho_p1-rho_m1) / (T)2 * D::cs2;
    //
    // //     T dx_p = VectorTemplate<T,Descriptor>::scalarProduct(d_p,xPrime);
    //     T dx_p = T();
    //
    //     Array<T,3> force; force.from_cArray(cell.getExternal(D::ExternalField::forceBeginsAt));
    // //     T gx = VectorTemplate<T,Descriptor>::scalarProduct(force,xPrime);
    //     T gx = T();
    //     stress = rot*stress*invRot;
    // //     stress = Eigen::Matrix3d::Zero();
    // //     stress(0,2) = -(T)2*rho*nuTot*model->computeVelocityDeriv(distance,tauW); stress(2,0)
    // = stress(2,0);
    // //     stress(0,2) = stressPrev(0,2); stress(2,0) = stress(2,0);
    // //     stress(0,2) = stressPrev(0,2)-rho*uW*gx*D::invCs2-dx_p; stress(2,0) = stress(0,2);
    //
    //     stress(0,2) = stressPrev(0,2)-rho*uW*gx*D::invCs2-dx_p; stress(2,0) =
    //     stressPrev(2,0)-rho*uW*gx*D::invCs2-dx_p; stress(1,2) =
    //     stressPrev(1,2)-rho*uW*gx*D::invCs2;      stress(2,1) =
    //     stressPrev(2,1)-rho*uW*gx*D::invCs2; stress(2,2) = stressPrev(2,2)-rho*uW*gx*D::invCs2;
    //
    // //     stress += stressPrev;
    // //     stress /=(T)2;
    //
    // //     stress(0,1) = stressPrev(0,1); stress(1,0) = stressPrev(1,0);
    // //     stress(1,1) = stressPrev(1,1);
    // //     stress(0,0) = stressPrev(0,0);
    //
    //     stress = invRot*stress*rot;
    //
    //     decompNeq[CE::xx] = prefact * stress(0,0);
    //     decompNeq[CE::xy] = prefact * stress(0,1);
    //     decompNeq[CE::xz] = prefact * stress(0,2);
    //     decompNeq[CE::yy] = prefact * stress(1,1);
    //     decompNeq[CE::yz] = prefact * stress(1,2);
    //     decompNeq[CE::zz] = prefact * stress(2,2);
    //
    //     Array<T,Descriptor<T>::q> decomp = decompEq + decompNeq;
    //     ChapmanEnskog<T,Descriptor> ceHelper;
    //     ceHelper.recompose(cell.getRawPopulations(),decomp);

    Array<T, SymmetricTensor<T, Descriptor>::n> piNeq;
    piNeq[S::xx] = decompNeq[CE::xx];
    piNeq[S::xy] = decompNeq[CE::xy];
    piNeq[S::xz] = decompNeq[CE::xz];
    piNeq[S::yy] = decompNeq[CE::yy];
    piNeq[S::yz] = decompNeq[CE::yz];
    piNeq[S::zz] = decompNeq[CE::zz];

    T omega0 = (T)1 / ((T)0.5 + nu0 * Descriptor<T>::invCs2);
    T tau = (T)1 / omega0;

    T uTau = std::sqrt(std::fabs(tauW));
    T yPlus = distance * (uTau / nu0);

    T cSmago2 = util::sqr(cSmago * ((T)1 - std::exp(-yPlus / 26.0)));

    T normPiNeq = std::sqrt((T)2 * SymmetricTensor<T, Descriptor>::tensorNormSqr(piNeq));
    normPiNeq *= (T)2 * rho * util::sqr(Descriptor<T>::cs2 * cSmago2);

    T tauSGS = T();
    if (normPiNeq != T()) {  // test to avoid division per 0
        Array<T, SymmetricTensor<T, Descriptor>::n> S =
            (-rho * tau * Descriptor<T>::cs2
             + std::sqrt(util::sqr(rho * tau * Descriptor<T>::cs2) + normPiNeq))
            / normPiNeq * piNeq;

        T sNorm = std::sqrt((T)2 * SymmetricTensor<T, Descriptor>::tensorNormSqr(S));

        tauSGS = cSmago2 * sNorm * Descriptor<T>::invCs2;
    }

    T omega = (T)1 / (tau + tauSGS);

    dynamics.setOmega(omega);

    //     T rhoBar = T();
    //     Array<T,Descriptor<T>::d> j;
    //     Array<T,SymmetricTensor<T,Descriptor>::n> PiNeq;
    //     momentTemplates<T,Descriptor>::compute_rhoBar_j_PiNeq(cell, rhoBar, j, PiNeq);
    //
    //     T tauW = model->computeFriction(distance);
    //     T nuTot =
    //     std::min(model->computeRANSviscosity(distance,tauW,rho,PiNeq),model->computeRANSviscosity(distance,tauW));
    // //     T nuTot =
    // model->computeRANSviscosity(distance,tauW,Descriptor<T>::fullRho(rhoBar),PiNeq);
    //     T omega = (T)1/((T)0.5+nuTot*Descriptor<T>::invCs2);
    //     dynamics.setOmega(omega);

    //     Array<T,Descriptor<T>::d> dx_u;
    //     fd::Gradients3D<T, Descriptor, 0>::
    //         o2_velocityDerivative(dx_u, lattice, iX, iY, iZ);
    //
    //     T dx_uz = dx_u[2];

    //     Array<T,SymmetricTensor<T,Descriptor>::n> PiNeq;
    //     PiNeq[S::xx] = decompNeq[CE::xx];
    //     PiNeq[S::xy] = decompNeq[CE::xy];
    //     PiNeq[S::xz] = decompNeq[CE::xz];
    //     PiNeq[S::yy] = decompNeq[CE::yy];
    //     PiNeq[S::yz] = decompNeq[CE::yz];
    //     PiNeq[S::zz] = decompNeq[CE::zz];
    //
    //     T tauW = model->computeFriction(distance);
    //     T dz_ux = model->computeVelocityDeriv(distance,tauW) * (-(T)orientation);
    //     T nuRANS = T();
    //     if (std::sqrt(SymmetricTensor<T,Descriptor>::tensorNormSqr(PiNeq)) > 1.0e-9) {
    //         nuRANS = model->computeRANSviscosity(distance,tauW,rho,PiNeq);
    //     } else {
    //         nuRANS = model->computeRANSviscosity(distance,tauW,dz_ux);
    //     }
    //     T omegaRANS = (T)1/((T)0.5+nuRANS*Descriptor<T>::invCs2);
    //
    //     T stress = - rho * dz_ux * nuRANS;
    //
    //     T pxz = decompNeq[CE::xz];
    //     T omega = (T)10;
    //     if ((stress - pxz) != T()) {
    //         omega = (T)1/(-(T)0.5 * pxz / (stress - pxz));
    //     }
    //
    //     ChapmanEnskog<T,Descriptor> ceHelper;
    //     if (omega < (T)2 && omega > omegaRANS) {
    //         T omegaOld = dynamics.getOmega();
    //         dynamics.setOmega(omega);
    //         decompNeq *= ((T)2-omegaOld)/((T)2-omega);
    //         decompNeq[CE::xz] = pxz;
    //         Array<T,Descriptor<T>::q> decomp = decompEq + decompNeq;
    //         ceHelper.recompose(cell.getRawPopulations(),decomp);
    //     } else {
    //         T omegaOld = dynamics.getOmega();
    //         T omega = omegaRANS;
    //
    //         T sToPi = - (T)2 * rho * Descriptor<T>::cs2 / omega;
    //         decompNeq *= ((T)2-omegaOld)/((T)2-omega);
    //         decompNeq[CE::xz] = dz_ux / (T)2 * sToPi;
    //         Array<T,Descriptor<T>::q> decomp = decompEq + decompNeq;
    //         dynamics.setOmega(omega);
    //         ceHelper.recompose(cell.getRawPopulations(),decomp);
    //     }

    delete model;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
Eigen::Matrix3d
    DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation>::computeStressNext(
        const Cell<T, Descriptor> &cell, const Eigen::Matrix3d &rot,
        const Eigen::Matrix3d &invRot) const
{
    typedef SymmetricTensorImpl<T, Descriptor<T>::d> S;

    T rhoBar = T();
    Array<T, Descriptor<T>::d> jNext;
    Array<T, SymmetricTensor<T, Descriptor>::n> PiNeq;
    momentTemplates<T, Descriptor>::compute_rhoBar_j_PiNeq(cell, rhoBar, jNext, PiNeq);

    T tau = (T)1 / cell.getDynamics().getOmega();
    T prefact = (T)2 * tau / ((T)2 * tau - (T)1);
    T invPrefact = (T)1 / prefact;

    Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
    stress(0, 0) = PiNeq[S::xx] * invPrefact;
    stress(1, 1) = PiNeq[S::yy] * invPrefact;
    stress(2, 2) = PiNeq[S::zz] * invPrefact;
    stress(0, 1) = PiNeq[S::xy] * invPrefact;
    stress(1, 0) = stress(0, 1);
    stress(0, 2) = PiNeq[S::xz] * invPrefact;
    stress(2, 0) = stress(0, 2);
    stress(1, 2) = PiNeq[S::yz] * invPrefact;
    stress(2, 1) = stress(1, 2);

    stress = rot * stress * invRot;

    return stress;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation> *
    DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation>::clone() const
{
    return new DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation>(*this);
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dataStructure;
}

////////  LocalPlaneWallLawBoundaryFunctional3D ///////////////////////////////////
template <typename T, template <typename U> class Descriptor, int direction, int orientation>
LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    LocalPlaneWallLawBoundaryFunctional3D(
        T distance_, T nu0_, T cSmago_, plint viscKind_, bool extrapDensity_, plint piKind_,
        plint uzKind_, plint lawKind_, bool useRotation_, plint numQuadPoints_) :
    distance(distance_),
    nu0(nu0_),
    cSmago(cSmago_),
    relError(1.0e-12),
    viscKind(viscKind_),
    extrapDensity(extrapDensity_),
    piKind(piKind_),
    uzKind(uzKind_),
    lawKind(lawKind_),
    useRotation(useRotation_),
    numQuadPoints(numQuadPoints_)
{
    n[0] = (direction == 0) ? -(T)orientation : T();
    n[1] = (direction == 1) ? -(T)orientation : T();
    n[2] = (direction == 2) ? -(T)orientation : T();
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::process(
    Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
{
    PLB_ASSERT(domain.x0 == domain.x1 || domain.y0 == domain.y1 || domain.z0 == domain.z1);

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                processCell(iX, iY, iZ, lattice);
            }
        }
    }
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::processCell(
    plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice)
{
    using namespace descriptors;
    typedef SymmetricTensorImpl<T, Descriptor<T>::d> S;
    typedef Descriptor<T> D;
    Cell<T, Descriptor> &cell = lattice.get(iX, iY, iZ);
    Dynamics<T, Descriptor> &dynamics = cell.getDynamics();

    plint nextX = iX + n[0];
    plint nextY = iY + n[1];
    plint nextZ = iZ + n[2];  // new z basis vector
    Cell<T, Descriptor> &cellNext = lattice.get(nextX, nextY, nextZ);

    Array<T, Descriptor<T>::d> uLES;
    cellNext.computeVelocity(uLES);

    Array<T, Descriptor<T>::d> xPrimeTmp =
        (uLES - VectorTemplate<T, Descriptor>::scalarProduct(uLES, n) * n);
    Array<T, Descriptor<T>::d> xPrime = (useRotation) ? xPrimeTmp : Array<T, 3>(1.0, 0.0, 0.0);
    xPrime /= std::sqrt(VectorTemplate<T, Descriptor>::normSqr(xPrime));  // new x basis vector

    Array<T, Descriptor<T>::d> yPrime;
    crossProduct(n, xPrime, yPrime);  // new y vector
    Eigen::Matrix3d invRot;           // rotation matrix between cartesian coordinates and ULES
    for (plint iA = 0; iA < Descriptor<T>::d; ++iA) {
        invRot(iA, 0) = xPrime[iA];
        invRot(iA, 1) = yPrime[iA];
        invRot(iA, 2) = n[iA];
    }
    if (std::fabs((invRot.fullPivLu().determinant() - (T)1)) > relError) {
        for (plint iA = 0; iA < Descriptor<T>::d; ++iA) {
            invRot(iA, 1) = -invRot(iA, 1);
        }
    }

    Eigen::Matrix3d rot = invRot.transpose();
#ifdef PLB_DEBUG
    T detOne = std::fabs((invRot.fullPivLu().determinant() - (T)1));
    PLB_ASSERT(detOne < relError);
    detOne = std::fabs((rot.fullPivLu().determinant() - (T)1));
    PLB_ASSERT(detOne < relError);
    T relErrorInv = std::fabs((rot * invRot).norm() - std::sqrt((T)3));
    PLB_ASSERT(relErrorInv < relError);
#endif

    T uLESPrime = VectorTemplate<T, Descriptor>::scalarProduct(uLES, xPrime);

    WallLawModel<T, Descriptor> *model;
    if (lawKind == lawNature::oneD) {
        //         Array<T,Descriptor<T>::d> drho; drho.resetToZero();
        // //         T rho_p1 = lattice.get(nextX+1, nextY, nextZ).computeDensity();
        // //         T rho_m1 = lattice.get(nextX-1, nextY, nextZ).computeDensity();
        // //         drho[0] = (rho_p1-rho_m1) / (T)2;
        // //
        // //         rho_p1 = lattice.get(nextX, nextY+1, nextZ).computeDensity();
        // //         rho_m1 = lattice.get(nextX, nextY-1, nextZ).computeDensity();
        // //         drho[1] = (rho_p1-rho_m1) / (T)2;
        //
        //         for (plint iPop = 0; iPop < D2Q9Descriptor<T>::q; ++iPop) {
        //             T rhoTmp = lattice.get(nextX+D2Q9Descriptor<T>::c[iPop][0],
        //                                    nextY+D2Q9Descriptor<T>::c[iPop][1],
        //                                    nextZ).computeDensity();
        //
        //             for (plint iA = 0; iA < D2Q9Descriptor<T>::d; ++iA) {
        //                 drho[iA] +=
        //                 D2Q9Descriptor<T>::t[iPop]*D2Q9Descriptor<T>::c[iPop][iA]*rhoTmp;
        //             }
        //         }
        //         drho *= Descriptor<T>::invCs2;
        //
        //         T drhoPrime = VectorTemplate<T,Descriptor>::scalarProduct(drho,xPrime);
        //         drhoPrime *= Descriptor<T>::cs2;
        //         Array<T,3> force;
        //         force.from_cArray(cell.getExternal(D::ExternalField::forceBeginsAt)); T drhoPrime
        //         = VectorTemplate<T,Descriptor>::scalarProduct(force,xPrime); drhoPrime /=
        //         rhoFilter;

        T drhoPrime = T();

        model = new OneDimEquation<T, Descriptor>(uLESPrime, nu0, drhoPrime, numQuadPoints);
    } else if (lawKind == lawNature::muskerLaw) {
        model = new MuskerLaw<T, Descriptor>(uLESPrime, nu0);
    } else if (lawKind == lawNature::monkewitzLaw) {
        model = new MonkewitzLaw<T, Descriptor>(uLESPrime, nu0);
    } else {
        model = 0;
    }
    PLB_ASSERT(model != 0);

    T tauW = model->computeFriction((T)1 + distance);
    T uW = model->computeVelocity(distance, tauW);

    Array<T, Descriptor<T>::d> u = xPrime * uW;
    if (!extrapDensity) {
        if (uzKind == uzInterp::log) {
            T uNorm = std::sqrt(VectorTemplate<T, Descriptor>::normSqr(u));
            u[direction] = uLES[direction] * uNorm / uLESPrime;
        } else if (uzKind == uzInterp::first) {
            u[direction] = distance * distance * uLES[direction]
                           / util::sqr((T)1 + distance);  // uz(z=0)=0, duz(z=0)/dz=0
        } else if (uzKind == uzInterp::extrapolation) {
            u[direction] = uLES[direction];
        } else if (uzKind == uzInterp::second) {
            plint nextNextX = iX + 2 * n[0];
            plint nextNextY = iY + 2 * n[1];
            plint nextNextZ = iZ + 2 * n[2];  // new z basis vector
            Cell<T, Descriptor> &cellNextNext = lattice.get(nextNextX, nextNextY, nextNextZ);
            Array<T, Descriptor<T>::d> uLES2;
            cellNextNext.computeVelocity(uLES2);

            u[direction] = distance * distance
                           * (2 * util::sqr(distance + (T)2) * uLES[direction]
                              - util::sqr((T)1 + distance) * uLES2[direction])
                           / (util::sqr(2 + distance)
                              * util::sqr(1 + distance));  // uz(z=0)=0, d uz(z=0)/ du =0
        }
    }

    Array<T, Descriptor<T>::d> uLb = u;
    for (int iD = 0; iD < Descriptor<T>::d; ++iD) {
        // Use the formula uLB = uP - 1/2 g. If there is no external force,
        //   the force term automatically evaluates to zero.
        uLb[iD] -= 0.5 * getExternalForceComponent(cell, iD);
    }

    T rhoBar = T();
    if (!extrapDensity) {
        rhoBar = fdBoundaryAlgorithm::computeRhoBar<T, Descriptor, direction, orientation>(cell, u);
    } else {
        rhoBar = cellNext.getDynamics().computeRhoBar(cellNext);

        //         rhoBar = Descriptor<T>::t[0]*cellNext.getDynamics().computeRhoBar(cellNext);
        //         for (plint iPop = 1; iPop < D2Q9Descriptor<T>::q; ++iPop) {
        //             rhoBar += D2Q9Descriptor<T>::t[iPop]*
        //                 lattice.get(nextX+D2Q9Descriptor<T>::c[iPop][0],nextY+D2Q9Descriptor<T>::c[iPop][1],nextZ).getDynamics().computeRhoBar(cellNext);
        //         }
        //
        std::vector<plint> const &onWallIndices =
            indexTemplates::subIndex<Descriptor<T>, direction, 0>();

        std::vector<plint> const &normalIndices =
            indexTemplates::subIndex<Descriptor<T>, direction, orientation>();

        T rhoOnWall = T();
        for (pluint fIndex = 0; fIndex < onWallIndices.size(); ++fIndex) {
            rhoOnWall += cell[onWallIndices[fIndex]];
        }

        T rhoNormal = T();
        for (pluint fIndex = 0; fIndex < normalIndices.size(); ++fIndex) {
            rhoNormal += cell[normalIndices[fIndex]];
        }

        uLb[direction] = (T)orientation * ((T)2 * rhoNormal + rhoOnWall - rhoBar)
                         / Descriptor<T>::fullRho(rhoBar);
    }
    T rho = Descriptor<T>::fullRho(rhoBar);
    Array<T, Descriptor<T>::d> j = rho * uLb;
    T jSqr = VectorTemplate<T, Descriptor>::normSqr(j);

    T omega = dynamics.getOmega();
    //     T sToPi = - (T)2 * rho * Descriptor<T>::cs2 / omega;

    T dn_uxPrime = T();
    Array<T, SymmetricTensor<T, Descriptor>::n> pi;
    pi.resetToZero();
    if (piKind == piInterp::zero) {
        Array<T, 3> force;
        force.from_cArray(cell.getExternal(D::ExternalField::forceBeginsAt));
        dn_uxPrime = model->computeVelocityDeriv(distance, tauW);

        //         T gx = VectorTemplate<T,Descriptor>::scalarProduct(force,xPrime);
        T gx = T();
        T nuTot = model->computeRANSviscosity(distance, tauW);
        T allVals = -nuTot * util::sqr(D::invCs2) * rho * uW * gx;
        //         T allVals = T();

        Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
        stress(0, 0) = (T)2 * rho * nu0 * gx * uW * D::invCs2;
        //         stress(0,0) = allVals;
        //         stress(1,1) = allVals;
        //         stress(2,2) = allVals;
        stress(0, 2) = -rho * nuTot * dn_uxPrime + allVals;
        stress(2, 0) = stress(0, 2);
        //         stress(1,2) = allVals; stress(2,1) = allVals;
        //         stress(0,1) = allVals; stress(1,0) = allVals;

        stress = invRot * stress * rot;
        T tauTot = nuTot * D::invCs2 + (T)1 / (T)2;
        T prefact = (T)2 * tauTot / ((T)2 * tauTot - (T)1);
        pi[S::xx] = prefact * stress(0, 0);
        pi[S::xy] = prefact * stress(0, 1);
        pi[S::yy] = prefact * stress(1, 1);
        pi[S::zz] = prefact * stress(2, 2);
        pi[S::xz] = prefact * stress(0, 2);
        pi[S::yz] = prefact * stress(1, 2);

        //         Array<T,SymmetricTensor<T,Descriptor>::n> piLocal;
        //         boundaryTemplates<T,Descriptor,direction,orientation>::compute_PiNeq (
        //             dynamics, cell, rhoBar, j, jSqr, piLocal );
        //
        //         pi += piLocal;
        //         pi /= (T)2;
    } else if (piKind == piInterp::extrapolation) {
        Array<T, SymmetricTensor<T, Descriptor>::n> stressNext;
        cellNext.getDynamics().computeShearStress(cellNext, stressNext);

        Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
        stress(0, 0) = stressNext[S::xx];
        stress(0, 1) = stressNext[S::xy];
        stress(1, 0) = stressNext[S::xy];
        stress(0, 2) = stressNext[S::xz];
        stress(2, 0) = stressNext[S::xz];
        stress(1, 1) = stressNext[S::yy];
        stress(1, 2) = stressNext[S::yz];
        stress(2, 1) = stressNext[S::yz];
        stress(2, 2) = stressNext[S::zz];

        stress = rot * stress * invRot;
        stress(0, 0) = T();
        stress(0, 1) = T();
        stress(1, 0) = T();
        stress(1, 1) = T();
        stress = invRot * stress * rot;

        Array<T, 3> force;
        force.from_cArray(cell.getExternal(D::ExternalField::forceBeginsAt));
        T nuTot = model->computeRANSviscosity(distance, tauW);
        T tauTot = nuTot * D::invCs2 + (T)1 / (T)2;
        T prefact = (T)2 * tauTot / ((T)2 * tauTot - (T)1);
        pi[S::xx] = prefact * stress(0, 0);
        pi[S::xy] = prefact * stress(0, 1);
        pi[S::xz] = prefact * stress(0, 2);
        pi[S::yy] = prefact * stress(1, 1);
        pi[S::yz] = prefact * stress(1, 2);
        pi[S::zz] = prefact * stress(2, 2);
    } else if (piKind == piInterp::local) {
        boundaryTemplates<T, Descriptor, direction, orientation>::compute_PiNeq(
            dynamics, cell, rhoBar, j, jSqr, pi);
    } else if (piKind == piInterp::bLayer) {
        // construction of c_i's
        T cRot[Descriptor<T>::q][Descriptor<T>::d];
        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
            for (plint iA = 0; iA < Descriptor<T>::d; ++iA) {
                cRot[iPop][iA] = T();
                for (plint iB = 0; iB < Descriptor<T>::d; ++iB) {
                    cRot[iPop][iA] += rot(iA, iB) * (T)Descriptor<T>::c[iPop][iB];
                }
                //                 pcout << cRot[iPop][iA] << " ";
            }
            //             pcout << std::endl;
        }
        //         ChapmanEnskog<T,Descriptor> ceRot(cRot), ce;
        //         Array<T,Descriptor<T>::q> decompRot;
        //         ceRot.decompose(cellTwo.getRawPopulations(),decompRot);
        //         ce.recompose(cellTwo.getRawPopulations(),decompRot);
        //
        //         if (lawKind == lawNature::oneD) {
        //             OneDimBoltzmannEquation<T,Descriptor,OneDimEquation<T,Descriptor>,direction>
        //                 boltzmannWallModel(nu0, dynamic_cast<OneDimEquation<T,Descriptor>&
        //                 >(*model), numQuadPoints);
        //             boltzmannWallModel.completePopulations(cell, cellTwo, rho, distance,
        //             (T)1+distance);
        //         } else if (lawKind == lawNature::muskerLaw) {
        //             OneDimBoltzmannEquation<T,Descriptor,MuskerLaw<T,Descriptor>,direction>
        //                 boltzmannWallModel(nu0, dynamic_cast<MuskerLaw<T,Descriptor>& >(*model),
        //                 numQuadPoints);
        //             boltzmannWallModel.completePopulations(cell, cellTwo, rho, distance,
        //             (T)1+distance);
        //         } else if (lawKind == lawNature::monkewitzLaw) {
        //             OneDimBoltzmannEquation<T,Descriptor,MonkewitzLaw<T,Descriptor>,direction>
        //                 boltzmannWallModel(nu0, dynamic_cast<MonkewitzLaw<T,Descriptor>&
        //                 >(*model), numQuadPoints);
        //             boltzmannWallModel.completePopulations(cell, cellTwo, rho, distance,
        //             (T)1+distance);
        //         }
        //         ce.decompose(cell.getRawPopulations(),decompRot);
        //         ceRot.recompose(cell.getRawPopulations(),decompRot);

        T dist = distance;
        dn_uxPrime = model->computeVelocityDeriv(dist, tauW);
        Array<T, Descriptor<T>::q> decompRot;
        ChapmanEnskog<T, Descriptor> ceRot(cRot), ce;
        Cell<T, Descriptor> cellTwo = cellNext;
        ceRot.decompose(cellTwo.getRawPopulations(), decompRot);
        ce.recompose(cellTwo.getRawPopulations(), decompRot);

        Array<T, SymmetricTensor<T, Descriptor>::n> stress;
        cellNext.getDynamics().computeShearStress(cellTwo, stress);

        T nuTot = stress[S::xz] / dn_uxPrime / rho;
        T omegaNew = omega;
        //         pcout << "bef = " << omegaNew << " " << nuTot << " " << stress[S::xz] << " " <<
        //         dn_uxPrime << std::endl;
        if (nuTot > nu0) {
            omegaNew = (T)1 / (0.5 + nuTot * Descriptor<T>::invCs2);
            dynamics.setOmega(omegaNew);
        } else {
            omegaNew =
                (T)1 / (0.5 + model->computeRANSviscosity(dist, tauW) * Descriptor<T>::invCs2);
            dynamics.setOmega(omegaNew);
        }

        ce.completePopulations(cell, rho, uW * Array<T, 3>(1.0, 0.0, 0.0), dn_uxPrime, omegaNew);
        ce.decompose(cell.getRawPopulations(), decompRot);
        ceRot.recompose(cell.getRawPopulations(), decompRot);
    }

    if (viscKind == viscNature::rans) {  // if rans viscosity is known a priori
                                         //         omega =
        //         (T)1/((T)0.5+model->computeRANSviscosity(distance,tauW,rho,pi)*Descriptor<T>::invCs2);
        omega =
            (T)1 / ((T)0.5 + model->computeRANSviscosity(distance, tauW) * Descriptor<T>::invCs2);
        dynamics.setOmega(omega);
    }  // if not the omega is just extrapolated at order 1 in time

    if (viscKind == viscNature::smago) {  // the smagorinsky omega is recomputed from S
                                          //         pi /= sToPi;
                                          //         T nuT = cSmago * cSmago *
        //         std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(pi));
        //
        //         T nuTot = nu0 + nuT;
        //         omega = (T)1/(0.5+nuTot * Descriptor<T>::invCs2);
        //         dynamics.setOmega(omega);
        //
        //         sToPi = - (T)2 * rho * Descriptor<T>::cs2 / omega;
        //         pi *= sToPi;

        T omega0 = (T)1 / ((T)0.5 + nu0 * Descriptor<T>::invCs2);
        T tau = (T)1 / omega0;

        T uTau = std::sqrt(std::fabs(tauW));
        T yPlus = distance * (uTau / nu0);

        T cSmago2 = util::sqr(cSmago * ((T)1 - std::exp(-yPlus / 26.0)));

        T normPiNeq = std::sqrt((T)2 * SymmetricTensor<T, Descriptor>::tensorNormSqr(pi));
        normPiNeq *= (T)2 * rho * util::sqr(Descriptor<T>::cs2 * cSmago2);

        T tauSGS = T();
        if (normPiNeq != T()) {  // test to avoid division per 0
            Array<T, SymmetricTensor<T, Descriptor>::n> S =
                (-rho * tau * Descriptor<T>::cs2
                 + std::sqrt(util::sqr(rho * tau * Descriptor<T>::cs2) + normPiNeq))
                / normPiNeq * pi;

            T sNorm = std::sqrt((T)2 * SymmetricTensor<T, Descriptor>::tensorNormSqr(S));

            tauSGS = cSmago2 * sNorm * Descriptor<T>::invCs2;
        }

        T omega = (T)1 / (tau + tauSGS);

        dynamics.setOmega(omega);
    }

    if (!(piKind == piInterp::bLayer) && !(piKind == piInterp::extrapolation)) {
        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
            cell[iPop] = dynamics.computeEquilibrium(iPop, rhoBar, j, jSqr)
                         + offEquilibriumTemplates<T, Descriptor>::fromPiToFneq(iPop, pi);
        }
    }

    /*    std::vector<plint> const& missingIndices =
            indexTemplates::subIndexOutgoing<Descriptor<T>,direction,orientation>();
        std::vector<plint> const& knownIndices = indexTemplates::remainingIndexes<Descriptor<T>
       >(missingIndices); DirichletVelocityBoundarySolver<T,Descriptor> bc(missingIndices,
       knownIndices, uLb); bc.apply(cell,dynamics);*/

    delete model;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation> *
    LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::clone() const
{
    return new LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>(*this);
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    getTypeOfModification(std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dataStructure;
}

////////  DefineVelocityWallLawFdBoundaryFunctional3D ///////////////////////////////////
template <typename T, template <typename U> class Descriptor, int direction, int orientation>
DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    DefineVelocityWallLawFdBoundaryFunctional3D(
        T distance_, T nu0_, plint viscKind_, plint uzKind_, plint lawKind_, bool useRotation_,
        bool extrapDensity_, plint numQuadPoints_) :
    distance(distance_),
    nu0(nu0_),
    relError(1.0e-12),
    viscKind(viscKind_),
    uzKind(uzKind_),
    lawKind(lawKind_),
    useRotation(useRotation_),
    extrapDensity(extrapDensity_),
    numQuadPoints(numQuadPoints_)
{
    PLB_ASSERT(
        uzKind == uzInterp::log || uzKind == uzInterp::first || uzKind == uzInterp::second
        || uzKind == uzInterp::zero || uzKind == uzInterp::extrapolation);

    n[0] = (direction == 0) ? -orientation : 0;
    n[1] = (direction == 1) ? -orientation : 0;
    n[2] = (direction == 2) ? -orientation : 0;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::process(
    Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
{
    PLB_ASSERT(domain.x0 == domain.x1 || domain.y0 == domain.y1 || domain.z0 == domain.z1);

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                processCell(iX, iY, iZ, lattice);
            }
        }
    }
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    processCell(plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice)
{
    Cell<T, Descriptor> &cell = lattice.get(iX, iY, iZ);
    plint nextX = iX + n[0];
    plint nextY = iY + n[1];
    plint nextZ = iZ + n[2];  // new z basis vector
    Cell<T, Descriptor> &cellNext = lattice.get(nextX, nextY, nextZ);

    Array<T, Descriptor<T>::d> uLES;
    cellNext.computeVelocity(uLES);

    Array<T, Descriptor<T>::d> xPrimeTmp =
        (uLES - VectorTemplate<T, Descriptor>::scalarProduct(uLES, n) * n);
    Array<T, Descriptor<T>::d> xPrime = (useRotation) ? xPrimeTmp : Array<T, 3>(1.0, 0.0, 0.0);
    xPrime /= std::sqrt(VectorTemplate<T, Descriptor>::normSqr(xPrime));  // new x basis vector

    T uLESPrime = VectorTemplate<T, Descriptor>::scalarProduct(uLES, xPrime);

    WallLawModel<T, Descriptor> *model;
    if (lawKind == lawNature::oneD) {
        Array<T, Descriptor<T>::d> drho;
        drho.resetToZero();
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
        //                 drho[iA] +=
        //                 D2Q9Descriptor<T>::t[iPop]*D2Q9Descriptor<T>::c[iPop][iA]*rhoTmp;
        //             }
        //         }
        //         drho *= Descriptor<T>::invCs2;
        //
        //         T drhoPrime = VectorTemplate<T,Descriptor>::scalarProduct(drho,xPrime);
        //         drhoPrime *= Descriptor<T>::cs2;
        //         drhoPrime /= rhoFilter;

        model = new OneDimEquation<T, Descriptor>(uLESPrime, nu0, T(), numQuadPoints);
    } else if (lawKind == lawNature::muskerLaw) {
        model = new MuskerLaw<T, Descriptor>(uLESPrime, nu0);
    } else if (lawKind == lawNature::monkewitzLaw) {
        model = new MonkewitzLaw<T, Descriptor>(uLESPrime, nu0);
    } else {
        model = 0;
    }
    PLB_ASSERT(model != 0);

    T tauW = model->computeFriction((T)1 + distance);
    T uW = model->computeVelocity(distance, tauW);

    Array<T, Descriptor<T>::d> u = xPrime * uW;

    if (!extrapDensity) {
        if (uzKind == uzInterp::log) {
            T uNorm = std::sqrt(VectorTemplate<T, Descriptor>::normSqr(u));
            u[direction] = uLES[direction] * uNorm / uLESPrime;
        } else if (uzKind == uzInterp::first) {
            u[direction] = distance * distance * uLES[direction]
                           / util::sqr((T)1 + distance);  // uz(z=0)=0, duz(z=0)/dz=0
        } else if (uzKind == uzInterp::extrapolation) {
            u[direction] = uLES[direction];
        } else if (uzKind == uzInterp::second) {
            plint nextNextX = iX + 2 * n[0];
            plint nextNextY = iY + 2 * n[1];
            plint nextNextZ = iZ + 2 * n[2];  // new z basis vector
            Cell<T, Descriptor> &cellNextNext = lattice.get(nextNextX, nextNextY, nextNextZ);
            Array<T, Descriptor<T>::d> uLES2;
            cellNextNext.computeVelocity(uLES2);

            u[direction] = distance * distance
                           * (2 * util::sqr(distance + (T)2) * uLES[direction]
                              - util::sqr((T)1 + distance) * uLES2[direction])
                           / (util::sqr(2 + distance)
                              * util::sqr(1 + distance));  // uz(z=0)=0, d uz(z=0)/ du =0
        }
    }

    T rhoBar = T();
    if (!extrapDensity) {
        rhoBar = fdBoundaryAlgorithm::computeRhoBar<T, Descriptor, direction, orientation>(cell, u);
    } else {
        rhoBar = cellNext.getDynamics().computeRhoBar(cellNext);

        //         rhoBar = Descriptor<T>::t[0]*cellNext.getDynamics().computeRhoBar(cellNext);
        //         for (plint iPop = 1; iPop < D2Q9Descriptor<T>::q; ++iPop) {
        //             rhoBar += D2Q9Descriptor<T>::t[iPop]*
        //                 lattice.get(nextX+D2Q9Descriptor<T>::c[iPop][0],nextY+D2Q9Descriptor<T>::c[iPop][1],nextZ).getDynamics().computeRhoBar(cellNext);
        //         }
        //
        std::vector<plint> const &onWallIndices =
            indexTemplates::subIndex<Descriptor<T>, direction, 0>();

        std::vector<plint> const &normalIndices =
            indexTemplates::subIndex<Descriptor<T>, direction, orientation>();

        T rhoOnWall = T();
        for (pluint fIndex = 0; fIndex < onWallIndices.size(); ++fIndex) {
            rhoOnWall += cell[onWallIndices[fIndex]];
        }

        T rhoNormal = T();
        for (pluint fIndex = 0; fIndex < normalIndices.size(); ++fIndex) {
            rhoNormal += cell[normalIndices[fIndex]];
        }

        u[direction] = (T)orientation * ((T)2 * rhoNormal + rhoOnWall - rhoBar)
                       / Descriptor<T>::fullRho(rhoBar);
        u[direction] += 0.5 * getExternalForceComponent(cell, direction);
    }

    cell.defineVelocity(u);

    if (viscKind == viscNature::rans) {  // if rans viscosity is known a priori
        Dynamics<T, Descriptor> &dynamics = cell.getDynamics();
        T omega =
            (T)1 / ((T)0.5 + model->computeRANSviscosity(distance, tauW) * Descriptor<T>::invCs2);
        dynamics.setOmega(omega);
    }

    delete model;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation> *
    DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::clone()
        const
{
    return new DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>(
        *this);
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    getTypeOfModification(std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dataStructure;
}

////////  DefineVelocityGradientWallLawFdBoundaryFunctional3D ///////////////////////////////////
template <typename T, template <typename U> class Descriptor, int direction, int orientation>
DefineVelocityGradientWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    DefineVelocityGradientWallLawFdBoundaryFunctional3D(
        T distance_, T nu0_, plint viscKind_, plint uzKind_, plint lawKind_, bool useRotation_,
        plint numQuadPoints_) :
    distance(distance_),
    nu0(nu0_),
    relError(1.0e-12),
    viscKind(viscKind_),
    uzKind(uzKind_),
    lawKind(lawKind_),
    useRotation(useRotation_),
    numQuadPoints(numQuadPoints_)
{
    PLB_ASSERT(
        uzKind == uzInterp::log || uzKind == uzInterp::first || uzKind == uzInterp::second
        || uzKind == uzInterp::zero || uzKind == uzInterp::extrapolation);

    n[0] = (direction == 0) ? -orientation : 0;
    n[1] = (direction == 1) ? -orientation : 0;
    n[2] = (direction == 2) ? -orientation : 0;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineVelocityGradientWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
{
    PLB_ASSERT(domain.x0 == domain.x1 || domain.y0 == domain.y1 || domain.z0 == domain.z1);

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                processCell(iX, iY, iZ, lattice);
            }
        }
    }
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineVelocityGradientWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    processCell(plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice)
{
    Cell<T, Descriptor> &cell = lattice.get(iX, iY, iZ);
    plint nextX = iX + n[0];
    plint nextY = iY + n[1];
    plint nextZ = iZ + n[2];  // new z basis vector
    Cell<T, Descriptor> &cellNext = lattice.get(nextX, nextY, nextZ);

    Array<T, Descriptor<T>::d> uLES;
    cellNext.computeVelocity(uLES);

    Array<T, Descriptor<T>::d> xPrimeTmp =
        (uLES - VectorTemplate<T, Descriptor>::scalarProduct(uLES, n) * n);
    Array<T, Descriptor<T>::d> xPrime = (useRotation) ? xPrimeTmp : Array<T, 3>(1.0, 0.0, 0.0);
    xPrime /= std::sqrt(VectorTemplate<T, Descriptor>::normSqr(xPrime));  // new x basis vector

    T uLESPrime = VectorTemplate<T, Descriptor>::scalarProduct(uLES, xPrime);

    WallLawModel<T, Descriptor> *model;
    if (lawKind == lawNature::oneD) {
        Array<T, Descriptor<T>::d> drho;
        drho.resetToZero();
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
        //                 drho[iA] +=
        //                 D2Q9Descriptor<T>::t[iPop]*D2Q9Descriptor<T>::c[iPop][iA]*rhoTmp;
        //             }
        //         }
        //         drho *= Descriptor<T>::invCs2;
        //
        //         T drhoPrime = VectorTemplate<T,Descriptor>::scalarProduct(drho,xPrime);
        //         drhoPrime *= Descriptor<T>::cs2;
        //         drhoPrime /= rhoFilter;

        model = new OneDimEquation<T, Descriptor>(uLESPrime, nu0, T(), numQuadPoints);
    } else if (lawKind == lawNature::muskerLaw) {
        model = new MuskerLaw<T, Descriptor>(uLESPrime, nu0);
    } else if (lawKind == lawNature::monkewitzLaw) {
        model = new MonkewitzLaw<T, Descriptor>(uLESPrime, nu0);
    } else {
        model = 0;
    }
    PLB_ASSERT(model != 0);

    T tauW = model->computeFriction((T)1 + distance);
    T du_dy = model->computeVelocityDeriv(distance, tauW);
    Array<T, Descriptor<T>::d> u = xPrime * (-du_dy / (T)2 + uLESPrime);

    cell.defineVelocity(u);

    if (viscKind == viscNature::rans) {  // if rans viscosity is known a priori
        Dynamics<T, Descriptor> &dynamics = cell.getDynamics();
        T omega =
            (T)1 / ((T)0.5 + model->computeRANSviscosity(distance, tauW) * Descriptor<T>::invCs2);
        dynamics.setOmega(omega);
    }

    delete model;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
DefineVelocityGradientWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation> *
    DefineVelocityGradientWallLawFdBoundaryFunctional3D<
        T, Descriptor, direction, orientation>::clone() const
{
    return new DefineVelocityGradientWallLawFdBoundaryFunctional3D<
        T, Descriptor, direction, orientation>(*this);
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void DefineVelocityGradientWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    getTypeOfModification(std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dataStructure;
}

////////  FdPlaneWallLawBoundaryFunctional3D ///////////////////////////////////
template <typename T, template <typename U> class Descriptor, int direction, int orientation>
FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    FdPlaneWallLawBoundaryFunctional3D(
        T distance_, T nu0_, T cSmago_, plint viscKind_, bool extrapDensity_, plint lawKind_,
        bool useRotation_) :
    distance(distance_),
    nu0(nu0_),
    cSmago(cSmago_),
    relError(1.0e-12),
    viscKind(viscKind_),
    extrapDensity(extrapDensity_),
    lawKind(lawKind_),
    useRotation(useRotation_)
{
    n[0] = (direction == 0) ? -orientation : 0;
    n[1] = (direction == 1) ? -orientation : 0;
    n[2] = (direction == 2) ? -orientation : 0;
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::process(
    Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
{
    PLB_ASSERT(domain.x0 == domain.x1 || domain.y0 == domain.y1 || domain.z0 == domain.z1);

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                processCell(iX, iY, iZ, lattice);
            }
        }
    }
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::processCell(
    plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice)
{
    typedef SymmetricTensorImpl<T, Descriptor<T>::d> S;
    Cell<T, Descriptor> &cell = lattice.get(iX, iY, iZ);
    Dynamics<T, Descriptor> &dynamics = cell.getDynamics();

    plint nextX = iX + n[0];
    plint nextY = iY + n[1];
    plint nextZ = iZ + n[2];  // new z basis vector
    Cell<T, Descriptor> &cellNext = lattice.get(nextX, nextY, nextZ);

    Array<T, Descriptor<T>::d> u;
    cell.computeVelocity(u);

    Array<T, Descriptor<T>::d> uLb = u;
    for (int iD = 0; iD < Descriptor<T>::d; ++iD) {
        // Use the formula uLB = uP - 1/2 g. If there is no external force,
        //   the force term automatically evaluates to zero.
        uLb[iD] -= 0.5 * getExternalForceComponent(cell, iD);
    }

    T rhoBar = T();
    if (!extrapDensity) {
        rhoBar = fdBoundaryAlgorithm::computeRhoBar<T, Descriptor, direction, orientation>(cell, u);
    } else {
        rhoBar = cellNext.getDynamics().computeRhoBar(cellNext);
    }

    T rho = Descriptor<T>::fullRho(rhoBar);
    Array<T, Descriptor<T>::d> j = rho * uLb;
    T jSqr = VectorTemplate<T, Descriptor>::normSqr(j);

    Array<T, Descriptor<T>::d> dx_u, dy_u, dz_u;
    fd::DirectedGradients3D<T, Descriptor, direction, orientation, 0, direction == 0>::
        o1_velocityDerivative(dx_u, lattice, iX, iY, iZ);
    fd::DirectedGradients3D<T, Descriptor, direction, orientation, 1, direction == 1>::
        o1_velocityDerivative(dy_u, lattice, iX, iY, iZ);
    fd::DirectedGradients3D<T, Descriptor, direction, orientation, 2, direction == 2>::
        o1_velocityDerivative(dz_u, lattice, iX, iY, iZ);

    T dx_ux = dx_u[0];
    T dy_ux = dy_u[0];
    T dz_ux = dz_u[0];
    T dx_uy = dx_u[1];
    T dy_uy = dy_u[1];
    T dz_uy = dz_u[1];
    T dx_uz = dx_u[2];
    T dy_uz = dy_u[2];
    T dz_uz = dz_u[2];

    //     Array<T,Descriptor<T>:: d> u;
    //     cell.computeVelocity(u);
    //
    //     Array<T,Descriptor<T>::d> xPrimeTmp = (u-
    //     VectorTemplate<T,Descriptor>::scalarProduct(u,n)*n); Array<T,Descriptor<T>::d> xPrime =
    //     (useRotation) ? xPrimeTmp : Array<T,3>(1.0,0.0,0.0); xPrime /=
    //     std::sqrt(VectorTemplate<T,Descriptor>::normSqr(xPrime)); // new x basis vector
    //
    //     T uPrime = VectorTemplate<T,Descriptor>::scalarProduct(u,xPrime);
    //     WallLawModel<T,Descriptor> *model;
    //     if (lawKind == lawNature::oneD) {
    //         model = new OneDimEquation<T,Descriptor>(uLESPrime, nu0, T(), numQuadPoints);
    //     } else if (lawKind == lawNature::muskerLaw) {
    //         model = new MuskerLaw<T,Descriptor>(uLESPrime, nu0);
    //     } else if (lawKind == lawNature::monkewitzLaw) {
    //         model = new MonkewitzLaw<T,Descriptor>(uLESPrime, nu0);
    //     } else {
    //         model = 0;
    //     }
    //     PLB_ASSERT(model != 0);

    //     T tauW = model->computeFriction(distance);
    //     dz_ux = -(T)orientation * model->computeVelocityDeriv(distance,tauW);

    //     delete model;

    T sxx = dx_ux;
    T syy = dy_uy;
    T szz = dz_uz;
    T sxy = (T)0.5 * (dx_uy + dy_ux);
    T sxz = (T)0.5 * (dx_uz + dz_ux);
    T syz = (T)0.5 * (dy_uz + dz_uy);

    Array<T, SymmetricTensor<T, Descriptor>::n> pi;
    pi[S::xx] = sxx;
    pi[S::xy] = sxy;
    pi[S::yy] = syy;
    pi[S::zz] = szz;
    pi[S::xz] = sxz;
    pi[S::yz] = syz;

    T sToPi = -(T)2 * rho * Descriptor<T>::cs2 / dynamics.getOmega();
    pi *= sToPi;

    //     Array<T,SymmetricTensor<T,Descriptor>::n> piLocal;
    //     boundaryTemplates<T,Descriptor,direction,orientation>::compute_PiNeq (
    //         dynamics, cell, rhoBar, j, jSqr, piLocal );
    //
    //     pi += piLocal;
    //     pi /= (T)2;

    //         Computation of the particle distribution functions
    //         according to the regularized formula
    for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop)
        cell[iPop] = dynamics.computeEquilibrium(iPop, rhoBar, j, jSqr)
                     + offEquilibriumTemplates<T, Descriptor>::fromPiToFneq(iPop, pi);

    //     T omega = dynamics.getOmega();
    //     if (viscKind == viscNature::smago) { // if rans viscosity is known a priori
    //         T nuT = cSmago * cSmago *
    //         std::sqrt((T)2*SymmetricTensor<T,Descriptor>::tensorNormSqr(pi));
    //
    //         T nuTot = nu0 + nuT;
    //         T omega = (T)1/(0.5+nuTot * Descriptor<T>::invCs2);
    //         dynamics.setOmega(omega);
    //     }
    //
    //     T ux = u[0]; T uy = u[1]; T uz = u[2];
    //     T ux2 = ux*ux; T uy2 = uy*uy; T uz2 = uz*uz;
    //     T dx_rho = T(); T dy_rho = T(); T dz_rho = T();
    //
    //     Array<T,Descriptor<T>::d> drho; drho.resetToZero();
    //     T rho_p1 = lattice.get(nextX+1, nextY, nextZ).computeDensity();
    //     T rho_m1 = lattice.get(nextX-1, nextY, nextZ).computeDensity();
    //     dx_rho = (rho_p1-rho_m1) / (T)2;
    //
    //     rho_p1 = lattice.get(nextX, nextY+1, nextZ).computeDensity();
    //     rho_m1 = lattice.get(nextX, nextY-1, nextZ).computeDensity();
    //     dy_rho = (rho_p1-rho_m1) / (T)2;
    //
    //     Array<T,Descriptor<T>::q> decomp; decomp.resetToZero();
    //     decomp[0] = rhoBar;
    //     decomp[1] = rho*ux;
    //     decomp[2] = rho*uy;
    //     decomp[3] = rho*uz;
    //     decomp[4] = rho*ux2-((T)2/(T)3)*rho*sxx/omega;
    //     decomp[5] = rho*uy2-((T)2/(T)3)*rho*syy/omega;
    //     decomp[6] = rho*uz2-((T)2/(T)3)*rho*szz/omega;
    //     decomp[7] = rho*ux*uy-((T)2/(T)3)*rho*sxy/omega;
    //     decomp[8] = rho*uy*uz-((T)2/(T)3)*rho*syz/omega;
    //     decomp[9] = rho*ux*uz-((T)2/(T)3)*rho*sxz/omega;
    //     decomp[10] =
    //     -(-((T)1/(T)6)*dx_rho*uz2+(-((T)1/(T)3)*dz_rho*ux-((T)2/(T)3)*sxz*rho)*uz+((T)1/(T)3)*dx_rho*uy2+(((T)4/(T)3)*sxy*rho+((T)2/(T)3)*dy_rho*ux)*uy+(((T)2/(T)3)*syy-((T)1/(T)3)*szz)*rho*ux)/omega;
    //     decomp[11] =
    //     -(((T)1/(T)3)*dy_rho*uz2+(((T)2/(T)3)*dz_rho*uy+((T)4/(T)3)*syz*rho)*uz+((((T)2/(T)3)*szz-((T)1/(T)3)*sxx)*rho-((T)1/(T)3)*dx_rho*ux)*uy-((T)1/(T)6)*dy_rho*ux2-((T)2/(T)3)*sxy*rho*ux)/omega;
    //     decomp[12] =
    //     -((-((T)1/(T)3)*dy_rho*uy+((T)2/(T)3)*dx_rho*ux+(-((T)1/(T)3)*syy+((T)2/(T)3)*sxx)*rho)*uz-((T)1/(T)6)*dz_rho*uy2-((T)2/(T)3)*syz*rho*uy+((T)1/(T)3)*dz_rho*ux2+((T)4/(T)3)*sxz*rho*ux)/omega;
    //     decomp[13] = T();
    //     decomp[14] = T();
    //     decomp[15] = T();
    //     decomp[16] =
    //     -(((T)3/(T)4)*dx_rho*uz2+(((T)3/(T)2)*dz_rho*ux+3*sxz*rho)*uz+((T)3/(T)2)*rho*szz*ux)/omega;
    //     decomp[17] =
    //     -((((T)3/(T)2)*dx_rho*ux+((T)3/(T)2)*rho*sxx)*uy+((T)3/(T)4)*dy_rho*ux2+3*sxy*rho*ux)/omega;
    //     decomp[18] =
    //     -((((T)3/(T)2)*dy_rho*uy+((T)3/(T)2)*rho*syy)*uz+((T)3/(T)4)*dz_rho*uy2+3*syz*rho*uy)/omega;
    //
    //     ChapmanEnskog<T,Descriptor> ce;
    //     ce.recompose(cell.getRawPopulations(),decomp);
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation> *
    FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::clone() const
{
    return new FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>(*this);
}

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
void FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation>::
    getTypeOfModification(std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dataStructure;
}

}  // namespace plb

#endif  // WALL_LAW_BOUNDARY_PROCESSOR_3D_HH
