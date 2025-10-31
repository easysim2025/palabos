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

#ifndef DYNAMIC_SMAGORINSKY_WRAPPER_3D_H
#define DYNAMIC_SMAGORINSKY_WRAPPER_3D_H

#include "core/globalDefs.h"
#include "atomicBlock/dataProcessorWrapper3D.h"
#include "dynamicSmagorinskyDataProcessor3D.h"

namespace plb {

template<typename T, template<typename U> class Descriptor>
void setDynamicSmagorinskyConstant(MultiBlockLattice3D<T,Descriptor> &lattice,
                                   T omega, Box3D domain)
{

    MultiScalarField3D<T> strainNorm(lattice);
    MultiTensorField3D<T,Descriptor<T>::d> vel(lattice);
    MultiTensorField3D<T,SymmetricTensor<T,Descriptor>::n> velSqr(lattice), strain(lattice), strainNormStrain(lattice);

    strainNorm.periodicity().toggleAll(true);
    vel.periodicity().toggleAll(true);
    velSqr.periodicity().toggleAll(true);
    strainNormStrain.periodicity().toggleAll(true);
    strain.periodicity().toggleAll(true);

    Box3D extBB(domain.x0, domain.x1, domain.y0, domain.y1, domain.z0-1, domain.z1+1);
    computeVelocity(lattice, vel, extBB);
    symmetricTensorProduct(vel, velSqr, extBB);
    computeStrainRate(vel, strain, extBB);
//     computeStrainRateFromStress(lattice, strain, extBB);
    computeSymmetricTensorNorm(strain, strainNorm, extBB);

    multiply(strainNorm, strain, strainNormStrain, extBB);

    MultiScalarField3D<T> strainNormFiltered(lattice);
    MultiTensorField3D<T,Descriptor<T>::d> velFiltered(lattice);
    MultiTensorField3D<T,SymmetricTensor<T,Descriptor>::n> velSqrFiltered(lattice), strainFiltered(lattice), strainNormStrainFiltered(lattice);

    strainNormFiltered.periodicity().toggleAll(true);
    velFiltered.periodicity().toggleAll(true);
    velSqrFiltered.periodicity().toggleAll(true);
    strainNormStrainFiltered.periodicity().toggleAll(true);
    strainFiltered.periodicity().toggleAll(true);

    applyProcessingFunctional(new BoxDirectedFilterScalarFieldFunctional3D<T,0>(), domain, strainNorm, strainNormFiltered);
    applyProcessingFunctional(new BoxDirectedFilterScalarFieldFunctional3D<T,1>(), domain, strainNormFiltered, strainNorm);
    applyProcessingFunctional(new BoxDirectedFilterScalarFieldFunctional3D<T,2>(), domain, strainNorm, strainNormFiltered);

    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,0>(),
                              domain, strainNormStrain, strainNormStrainFiltered);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,1>(),
                              domain, strainNormStrainFiltered, strainNormStrain);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,2>(),
                              domain, strainNormStrain, strainNormStrainFiltered);

    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,0>(),
                              domain, strain, strainFiltered);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,1>(),
                              domain, strainFiltered, strain);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,2>(),
                              domain, strain, strainFiltered);

    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,0>(),
                              domain, velSqr, velSqrFiltered);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,1>(),
                              domain, velSqrFiltered, velSqr);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,SymmetricTensor<T,Descriptor>::n,2>(),
                              domain, velSqr, velSqrFiltered);

    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,Descriptor<T>::d,0>(), domain, vel, velFiltered);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,Descriptor<T>::d,1>(), domain, velFiltered, vel);
    applyProcessingFunctional(new BoxDirectedFilterTensorFieldFunctional3D<T,Descriptor<T>::d,2>(), domain, vel, velFiltered);

    MultiTensorField3D<T,SymmetricTensor<T,Descriptor>::n> resStress(lattice);

    std::vector<MultiBlock3D* > resTurbStressArgs;
    resTurbStressArgs.push_back(&velFiltered);
    resTurbStressArgs.push_back(&velSqrFiltered);
    resTurbStressArgs.push_back(&resStress);
    applyProcessingFunctional(new BoxComputeResolvedTurbulentStressFunctional3D<T,Descriptor>(), domain, resTurbStressArgs);

    MultiTensorField3D<T,SymmetricTensor<T,Descriptor>::n> resSubgrid(lattice);
    std::vector<MultiBlock3D* > resSubgridArgs;
    resSubgridArgs.push_back(&strainNormFiltered);
    resSubgridArgs.push_back(&strainFiltered);
    resSubgridArgs.push_back(&strainNormStrainFiltered);
    resSubgridArgs.push_back(&resSubgrid);

    applyProcessingFunctional(new BoxComputeResolvedSubgridStressFunctional3D<T,Descriptor>((T)2), domain, resSubgridArgs);

    MultiScalarField3D<T> num(lattice), denum(lattice);
    fullIndexContractionOfSymmetricTensors<T,Descriptor<T>::d>(resStress, resSubgrid, num, domain);
    fullIndexContractionOfSymmetricTensors<T,Descriptor<T>::d>(resSubgrid, resSubgrid, denum, domain);

    for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
        Box3D slice(0, lattice.getNx()-1, 0, lattice.getNy()-1,iZ, iZ);

        T denumAvg = computeAverage(denum,slice);

        T C = (denumAvg != T()) ? computeAverage(num,slice) / denumAvg : T();
        if (C < T()) C = T();
        C = std::sqrt(C);
        if (C > 0.2) C = 0.2;

        if (C > 0.1) {
            pcout << C << std::endl;
        }

        applyProcessingFunctional(new ComputeLocalSmagoOmegaFunctional3D<T,Descriptor>(omega,C),
                                  domain, lattice);
    }

}

} // namespace plb

#endif  // DYNAMIC_SMAGORINSKY_PROCESSOR_3D_H
