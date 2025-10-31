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

#ifndef WALL_LAW_BOUNDARY_PROCESSOR_3D_H
#define WALL_LAW_BOUNDARY_PROCESSOR_3D_H

#include <Eigen3/Cholesky>
#include <Eigen3/LU>
#include "core/globalDefs.h"
#include "atomicBlock/dataProcessingFunctional3D.h"
#include "atomicBlock/blockLattice3D.h"

namespace plb {

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
class DefineRansViscosityFunctional3D : public BoxProcessingFunctional3D_L<T, Descriptor> {
public:
    DefineRansViscosityFunctional3D(
        T distance_, T nu0_, plint lawKind_, T cSmago_, bool rhoFiltering_, bool velFiltering_,
        bool piFiltering_, bool useRotation_, plint numQuadPoints_);

    virtual void process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice);
    virtual DefineRansViscosityFunctional3D<T, Descriptor, direction, orientation> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

public:
    void processCell(
        plint iX, plint iY, plint iZ, const Array<T, Descriptor<T>::q> &decompEq,
        Array<T, Descriptor<T>::q> &decompNeq, BlockLattice3D<T, Descriptor> &lattice);

private:
    Eigen::Matrix3d computeStressNext(
        const Cell<T, Descriptor> &cell, const Eigen::Matrix3d &rot,
        const Eigen::Matrix3d &invRot) const;

private:
    T distance, nu0;
    T relError;
    plint lawKind;
    T cSmago;
    bool rhoFiltering, velFiltering, piFiltering, useRotation;
    plint numQuadPoints;
    Array<T, Descriptor<T>::d> n;
};

/**
 * This class computes the Skordos BC
 * on a plane wall in 3D but with a limited number of terms added to the
 * equilibrium distributions (i.e. only the Q_i : Pi term)
 */
template <typename T, template <typename U> class Descriptor, int direction, int orientation>
class LocalPlaneWallLawBoundaryFunctional3D : public BoxProcessingFunctional3D_L<T, Descriptor> {
public:
    LocalPlaneWallLawBoundaryFunctional3D(
        T distance_, T nu0_, T cSmago_, plint viscKind_, bool extrapDensity_, plint piKind_,
        plint uzKind_, plint lawKind_, bool useRotation_, plint numQuadPoints_);
    virtual void process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice);
    virtual LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation> *clone()
        const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

public:
    void processCell(plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice);

private:
    T distance, nu0, cSmago;
    T threshold, relError;
    plint viscKind;
    bool extrapDensity;
    plint piKind, uzKind, lawKind;
    bool useRotation;
    plint numQuadPoints;
    Array<T, Descriptor<T>::d> n;
};

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
class DefineVelocityWallLawFdBoundaryFunctional3D :
    public BoxProcessingFunctional3D_L<T, Descriptor> {
public:
    DefineVelocityWallLawFdBoundaryFunctional3D(
        T distance_, T nu0_, plint viscKind_, plint uzKind_, plint lawKind_, bool useRotation_,
        bool extrapDensity_, plint numQuadPoints_);

    virtual void process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice);
    virtual DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, direction, orientation> *
        clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

public:
    void processCell(plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice);

private:
    T distance, nu0;
    T relError;
    plint viscKind, uzKind, lawKind;
    bool useRotation;
    bool extrapDensity;
    plint numQuadPoints;
    Array<T, Descriptor<T>::d> n;
};

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
class DefineVelocityGradientWallLawFdBoundaryFunctional3D :
    public BoxProcessingFunctional3D_L<T, Descriptor> {
public:
    DefineVelocityGradientWallLawFdBoundaryFunctional3D(
        T distance_, T nu0_, plint viscKind_, plint uzKind_, plint lawKind_, bool useRotation_,
        plint numQuadPoints_);

    virtual void process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice);
    virtual DefineVelocityGradientWallLawFdBoundaryFunctional3D<
        T, Descriptor, direction, orientation> *
        clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

public:
    void processCell(plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice);

private:
    T distance, nu0;
    T relError;
    plint viscKind, uzKind, lawKind;
    bool useRotation;
    plint numQuadPoints;
    Array<T, Descriptor<T>::d> n;
};

template <typename T, template <typename U> class Descriptor, int direction, int orientation>
class FdPlaneWallLawBoundaryFunctional3D : public BoxProcessingFunctional3D_L<T, Descriptor> {
public:
    FdPlaneWallLawBoundaryFunctional3D(
        T distance_, T nu0_, T cSmago_, plint viscKind_, bool extrapDensity_, plint lawKind_,
        bool useRotation_);
    virtual void process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice);
    virtual FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, direction, orientation> *clone()
        const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

public:
    void processCell(plint iX, plint iY, plint iZ, BlockLattice3D<T, Descriptor> &lattice);

private:
    T distance, nu0, cSmago;
    T threshold, relError;
    plint viscKind;
    bool extrapDensity;
    plint lawKind;
    bool useRotation;
    Array<T, Descriptor<T>::d> n;
};

}  // namespace plb

#endif  // FINITE_DIFFERENCE_BOUNDARY_PROCESSOR_3D_H
