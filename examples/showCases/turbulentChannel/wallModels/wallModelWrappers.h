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

#ifndef WALL_MODEL_WRAPPERS_H
#define WALL_MODEL_WRAPPERS_H

#include "wallLawModelsHelpers.h"

namespace plb {

template<typename T, template<typename U> class Descriptor>
Array<T,Descriptor<T>::d> computeWallModelVelocity(const Array<T,Descriptor<T>::d> &normal,
                                    const Array<T,Descriptor<T>::d> &bulkVel,
                                    T wallToVertexDistance,
                                    T vertexToBulkDistance,
                                    T nu0 ) 
{
    Array<T,Descriptor<T>::d> xPrime = 
        bulkVel - VectorTemplate<T,Descriptor>::scalarProduct(bulkVel,normal)*normal;
    xPrime /= std::sqrt(VectorTemplate<T,Descriptor>::normSqr(xPrime)); // new x basis vector
    
    T uPrime = VectorTemplate<T,Descriptor>::scalarProduct(bulkVel,xPrime);
    
//     WallLawModel<T,Descriptor> *model = new OneDimEquation<T,Descriptor>(uPrime, nu0, T(), 60);
    WallLawModel<T,Descriptor> *model = new MuskerLaw<T,Descriptor>(uPrime, nu0);
    
    T bulkToWallDistance = vertexToBulkDistance+wallToVertexDistance;
    T tauW = model->computeFriction(bulkToWallDistance );
    T uW   = model->computeVelocity(wallToVertexDistance,tauW);
    
    Array<T,Descriptor<T>::d> u = xPrime * uW;
    T uVert = VectorTemplate<T,Descriptor>::scalarProduct(bulkVel,normal);
    uVert = wallToVertexDistance*wallToVertexDistance*uVert/util::sqr(bulkToWallDistance); // uz(z=0)=0, duz(z=0)/dz=0
    u += (uVert*normal);
    
    return u;
}

}  // namespace plb

#endif  // FINITE_DIFFERENCE_BOUNDARY_PROCESSOR_3D_H
