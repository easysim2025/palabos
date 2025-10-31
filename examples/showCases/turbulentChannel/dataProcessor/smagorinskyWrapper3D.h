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

#ifndef SMAGORINSKY_WRAPPER_3D_H
#define SMAGORINSKY_WRAPPER_3D_H

#include "core/globalDefs.h"
#include "atomicBlock/dataProcessorWrapper3D.h"
#include "smagorinskyWrapper3D.h"
#include "boundaryLayerDataProcessor3D.h"

namespace plb {

template<typename T, template<typename U> class Descriptor>
void setSelectiveViscosity(MultiBlockLattice3D<T,Descriptor> &lattice, T nu, T cSmago, T theta0, Box3D domain)
{
    MultiTensorField3D<T,Descriptor<T>::d> velocity(lattice), vorticity(lattice);
    velocity.periodicity().toggleAll(true);
    vorticity.periodicity().toggleAll(true);

    Box3D velDomain(domain.x0, domain.x1,
                    domain.y0, domain.y1,
                    domain.z0-2, domain.z1+2 );

    Box3D vortDomain(domain.x0, domain.x1,
                     domain.y0, domain.y1,
                     domain.z0-1, domain.z1+1 );
    
    applyProcessingFunctional(new BoxVelocityFunctional3D<T,Descriptor>(),
                              velDomain, lattice, velocity);
    applyProcessingFunctional(new BoxBulkVorticityFunctional3D<T,Descriptor<T>::d>(),
                              vortDomain, velocity, vorticity);
    applyProcessingFunctional(new ComputeSelectiveLocalSmagoOmegaFunctional3D<T,Descriptor>(nu,cSmago,theta0),
                              domain, lattice, vorticity);
}

template<typename T, template<typename U> class Descriptor, int dir>
void setWallSelectiveViscosity(MultiBlockLattice3D<T,Descriptor> &lattice, T nu, T cSmago, T theta0, Box3D domain)
{
    MultiTensorField3D<T,Descriptor<T>::d> velocity(lattice), vorticity(lattice);
    velocity.periodicity().toggleAll(true);
    vorticity.periodicity().toggleAll(true);
    
    Box3D velBox(domain.x0, domain.x1,
                 domain.y0, domain.y1,
                 domain.z0 - ((dir == 1) ? 2 : 1), domain.z1 + ((dir == 1) ? 1 : 2) );

    applyProcessingFunctional(new BoxVelocityFunctional3D<T,Descriptor>(),
                              velBox, lattice, velocity);

    Box3D vortBox(domain.x0, domain.x1,
                  domain.y0, domain.y1,
                  domain.z0 - ((dir == 1) ? 1 : 0), domain.z1 + ((dir == 1) ? 0 : 1) );

    applyProcessingFunctional(new BoxBulkVorticityFunctional3D<T,Descriptor<T>::d>(),
                              vortBox, velocity, vorticity);

    plint z = (dir == 1) ? domain.z1 + 1 : domain.z0 - 1;
    Box3D vortWall(domain.x0, domain.x1,
                   domain.y0, domain.y1,
                   z,         z );

    applyProcessingFunctional(new BoxDirectionalVorticity3D<T,Descriptor<T>::d,2,dir>(),
                              vortWall, velocity, vorticity);

    applyProcessingFunctional(new ComputeSelectiveLocalSmagoOmegaFunctional3D<T,Descriptor>(nu,cSmago,theta0),
                              domain, lattice, vorticity);
}

template<typename T, template<typename U> class Descriptor, int dir>
void setStreamwiseViscosity(MultiBlockLattice3D<T,Descriptor> &lattice, T distance, T nu, plint lawKind, Box3D domain) {
//     MultiTensorField3D<T,SymmetricTensor<T,Descriptor>::n> strain(lattice);
//     strain.periodicity().toggleAll(true);
//     MultiScalarField3D<T> nuSgs(lattice), nuRans(lattice), one(lattice);
//     nuSgs.periodicity().toggleAll(true); nuRans.periodicity().toggleAll(true); one.periodicity().toggleAll(true);
//     setToConstant(one,domain,(T)1);
// 
//     computeStrainRateFromStress(lattice,strain,domain);
//     T du_dyAvgOne = computeAverage(*extractComponent(strain, domain, 2));
//     computeKinematicViscosity(lattice,nuSgs,domain);
//     T avgNuSgsOne = computeAverage(nuSgs, domain);
// //     applyProcessingFunctional(new BoxComputeRansViscosity3D<T,Descriptor,2,dir>(distance+(T)1, nu, lawKind),
// //                                 domain, lattice, nuRans);
// //     T avgNuRansOne = computeAverage(nuRans,  domain);
//     T avgNuRansOne = T();
// 
//     Box3D domainShift = domain.shift(0,0,-dir);
//     computeStrainRateFromStress(lattice,strain,domainShift);
//     T du_dyAvgTwo = computeAverage(*extractComponent(strain, domainShift, 2));
//     computeKinematicViscosity(lattice,nuSgs,domainShift);
//     T avgNuSgsTwo = computeAverage(nuSgs, domainShift);
// //     applyProcessingFunctional(new BoxComputeRansViscosity3D<T,Descriptor,2,dir>(distance+(T)2, nu, lawKind),
// //                                 domainShift, lattice, nuRans);
// //     T avgNuRansTwo = computeAverage(nuRans,  domainShift);
//     T avgNuRansTwo = Τ();
// 
//     T nuSgsTarget = (avgNuRansTwo+avgNuSgsTwo)*du_dyAvgTwo / du_dyAvgOne - avgNuRansOne;
//     if (nuSgsTarget < T()) nuSgsTarget = avgNuSgsTwo;
//     multiply(nuSgsTarget/avgNuSgsOne,nuSgs, nuSgs, domain);
//     multiply(Descriptor<T>::invCs2,nuSgs, nuSgs, domain);
//     add((T)0.5,nuSgs, nuSgs, domain);
//     divide(one,nuSgs, nuSgs, domain);
//     setOmega(lattice, nuSgs,  domain);

    MultiScalarField3D<T> nuSgs(lattice), one(lattice);
    nuSgs.periodicity().toggleAll(true); one.periodicity().toggleAll(true);
    setToConstant(one,domain,(T)1);

    T denum = -(T)2*computeAverage(*extractComponent(*computeStrainRateFromStress(lattice,domain),2));
    computeKinematicViscosity(lattice,nuSgs,domain);
    T avgNuSgsOne = computeAverage(nuSgs, domain);

    Box3D domainShift = domain.shift(0,0,-dir);
    T num = computeAverage(*extractComponent(*computeShearStress(lattice,domainShift),2));

    T nuSgsTarget = num / denum;

    T ratio = nuSgsTarget/avgNuSgsOne;
    if (ratio < 0.1) {
        ratio = ratio;
    }
    
//     if (ratio <= T()) ratio = (T)1;
    
    multiply(ratio,nuSgs, nuSgs, domain);
    multiply(Descriptor<T>::invCs2,nuSgs, nuSgs, domain);
    add((T)0.5,nuSgs, nuSgs, domain);
    divide(one,nuSgs, nuSgs, domain);
    setOmega(lattice, nuSgs,  domain);
}

} // namespace plb

#endif  // SMAGORINSKY_WRAPPER_3D_H
