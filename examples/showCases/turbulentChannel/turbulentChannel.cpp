/* This file is part of the Palabos library.
 * Copyright (C) 2009 Jonas Latt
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

/** \file
 * Flow in a lid-driven 3D cavity. The cavity is square and has no-slip walls,
 * except for the top wall which is diagonally driven with a constant
 * velocity. The benchmark is challenging because of the velocity
 * discontinuities on corner nodes.
 **/

#include "palabos3D.h"
#ifndef PLB_PRECOMPILED  // Unless precompiled version is used,
#include "palabos3D.hh"  // include full template code
#endif

#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <stdlib.h>
#include <stdio.h>

#include "dataProcessor/wallModelBoundaryProcessor3D.h"
#include "dataProcessor/wallModelBoundaryProcessor3D.hh"
#include "dataProcessor/wallModelBoundaryCondition3D.h"
#include "dataProcessor/wallModelBoundaryCondition3D.hh"
#include "dataProcessor/smagorinskyProcessor3D.h"
#include "dataProcessor/smagorinskyWrapper3D.h"
#include "dataProcessor/dynamicSmagorinskyDataProcessor3D.h"
#include "dataProcessor/dynamicSmagorinskyWrapper3D.h"
#include "wallModels/wallLawModelsHelpers.h"
#include "wallModels/gaussLegendreIntegration.h"
#include "dataProcessor/boundaryLayerDataProcessor3D.h"
#include "units.h"

using namespace plb;
using namespace std;

typedef double T;

#define DESCRIPTOR descriptors::ForcedMRTD3Q19Descriptor
// #define DYNAMICS IncGuoExternalForceBGKdynamics
// #define DYNAMICS GuoExternalForceSmagorinskyMRTdynamics

#define FILTER_BULK  stencils::SF5stencil
#define FILTER_FIRST stencils::SF3stencil

namespace stencils {
// ================== CENTERED STENCILS ======================//
/// D3SF5 stencil
template <typename T>
struct SF3stencil {
    enum { q = 3 };         ///< number of dimensions/distr. functions
    static const int c[q];  ///< filter directions
    static const int vicinity;
    static const T n[q];  ///< filters weights
};

template <typename T>
const int SF3stencil<T>::c[SF3stencil<T>::q] = {-1, 0, 1};
template <typename T>
const int SF3stencil<T>::vicinity = 1;
template <typename T>
const T SF3stencil<T>::n[SF3stencil<T>::q] = {-(T)1 / (T)4, (T)1 / (T)2, -(T)1 / (T)4};
}  // namespace stencils

namespace stencils {
// ================== CENTERED STENCILS ======================//
/// D3SF5 stencil
template <typename T>
struct SF5stencil {
    enum { q = 5 };         ///< number of dimensions/distr. functions
    static const int c[q];  ///< filter directions
    static const int vicinity;
    static const T n[q];  ///< filters weights
};

template <typename T>
const int SF5stencil<T>::c[SF5stencil<T>::q] = {-2, -1, 0, 1, 2};
template <typename T>
const int SF5stencil<T>::vicinity = 2;
template <typename T>
const T SF5stencil<T>::n[SF5stencil<T>::q] = {
    (T)1 / (T)16.0, -(T)4 / (T)16, (T)6 / (T)16, -(T)4 / (T)16, (T)1 / (T)16.0};
}  // namespace stencils

template <typename T, template <typename U> class Descriptor, template <typename U1> class Stencil>
class BoxFilterAndCopyToTensorFieldFunctional3D :
    public BoxProcessingFunctional3D_LT<T, Descriptor, T, Descriptor<T>::q> {
public:
    BoxFilterAndCopyToTensorFieldFunctional3D(T sigma_) : sigma(sigma_) { }
    BoxFilterAndCopyToTensorFieldFunctional3D(
        BoxFilterAndCopyToTensorFieldFunctional3D<T, Descriptor, Stencil> const &rhs) :
        sigma(rhs.sigma)
    { }
    BoxFilterAndCopyToTensorFieldFunctional3D &operator=(
        BoxFilterAndCopyToTensorFieldFunctional3D<T, Descriptor, Stencil> const &rhs)
    {
        sigma = rhs.sigma;
        return *this;
    }

    virtual void process(
        Box3D domain, BlockLattice3D<T, Descriptor> &lattice,
        TensorField3D<T, Descriptor<T>::q> &tensorField)
    {
        typedef Stencil<T> S;

        Dot3D offset = computeRelativeDisplacement(lattice, tensorField);
        for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
            plint tX = iX + offset.x;
            for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
                plint tY = iY + offset.y;
                for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                    plint tZ = iZ + offset.z;
                    for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
                        tensorField.get(tX, tY, tZ)[iPop] = lattice.get(iX, iY, iZ)[iPop];
                    }
                    for (plint iFil = 0; iFil < S::q; ++iFil) {
                        Cell<T, Descriptor> &nextCellX = lattice.get(iX + S::c[iFil], iY, iZ);
                        Cell<T, Descriptor> &nextCellY = lattice.get(iX, iY + S::c[iFil], iZ);
                        Cell<T, Descriptor> &nextCellZ = lattice.get(iX, iY, iZ + S::c[iFil]);
                        const T factor = S::n[iFil] * sigma;
                        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
                            tensorField.get(tX, tY, tZ)[iPop] -=
                                (nextCellX[iPop] + nextCellY[iPop] + nextCellZ[iPop]) * factor;
                        }
                    }
                }
            }
        }
    }
    virtual BoxFilterAndCopyToTensorFieldFunctional3D<T, Descriptor, Stencil> *clone() const
    {
        return new BoxFilterAndCopyToTensorFieldFunctional3D<T, Descriptor, Stencil>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const
    {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
    virtual BlockDomain::DomainT appliesTo() const
    {
        return BlockDomain::bulk;
    }

private:
    T sigma;
};

template <typename T, template <typename U> class Descriptor, template <typename U1> class Stencil>
class BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D :
    public BoxProcessingFunctional3D_LT<T, Descriptor, T, Descriptor<T>::q> {
public:
    BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D(T sigma_, plint dir_) :
        sigma(sigma_), dir(dir_), act(Array<plint, 3>(1, 1, 1))
    {
        act[dir] = 0;
    }
    BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D(
        BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<T, Descriptor, Stencil> const
            &rhs) :
        sigma(rhs.sigma), dir(rhs.dir), act(rhs.act)
    { }
    BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D &operator=(
        BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<T, Descriptor, Stencil> const
            &rhs)
    {
        sigma = rhs.sigma;
        dir = rhs.dir;
        act = rhs.act;
        return *this;
    }

    virtual void process(
        Box3D domain, BlockLattice3D<T, Descriptor> &lattice,
        TensorField3D<T, Descriptor<T>::q> &tensorField)
    {
        typedef Stencil<T> S;

        Dot3D offset = computeRelativeDisplacement(lattice, tensorField);
        for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
            plint tX = iX + offset.x;
            for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
                plint tY = iY + offset.y;
                for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                    plint tZ = iZ + offset.z;
                    for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
                        tensorField.get(tX, tY, tZ)[iPop] = lattice.get(iX, iY, iZ)[iPop];
                    }
                    for (plint iFil = 0; iFil < S::q; ++iFil) {
                        Cell<T, Descriptor> &nextCellX = lattice.get(iX + S::c[iFil], iY, iZ);
                        Cell<T, Descriptor> &nextCellY = lattice.get(iX, iY + S::c[iFil], iZ);
                        Cell<T, Descriptor> &nextCellZ = lattice.get(iX, iY, iZ + S::c[iFil]);
                        const T factor = S::n[iFil] * sigma;
                        for (plint iPop = 0; iPop < Descriptor<T>::q; ++iPop) {
                            tensorField.get(tX, tY, tZ)[iPop] -=
                                ((T)act[0] * nextCellX[iPop] + (T)act[1] * nextCellY[iPop]
                                 + (T)act[2] * nextCellZ[iPop])
                                * factor;
                        }
                    }
                }
            }
        }
    }
    virtual BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<T, Descriptor, Stencil> *
        clone() const
    {
        return new BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<
            T, Descriptor, Stencil>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const
    {
        modified[0] = modif::nothing;
        modified[1] = modif::staticVariables;
    }
    virtual BlockDomain::DomainT appliesTo() const
    {
        return BlockDomain::bulk;
    }

private:
    T sigma;
    plint dir;
    Array<plint, 3> act;
};

const T pi = (T)4. * std::atan((T)1.);

struct forceNature {
    enum { ReTau, ReMean, ReCenter };
};

// This structure holds all the user-defined parameters, and some
// derived values needed for the simulation.
struct Param {
    T N;                        // resolution
    T ReTau, ReMean, ReCenter;  // Reynolds number
    T uTau, uMean, uC, uRat;    // uTau related with the wall velocity = swqrt(tauW/rho)
    T nu;
    T lx;  // multiples of pi * N
    T ly;  // multiples of pi * N
    T lz;  // multiples of pi * N
    T omega;
    T force;
    T theta0, theta0firstCell;  // in degrees

    plint nx;
    plint ny;
    plint nz;

    T dx, dt;
    T wallDistance;

    std::string outDirName;
    T cSmago, cSmagoZerothCell, cSmagoFirstCell;
    T perturbAmplitude;
    T sigma;
    bool extrapDensity, firstCellRhoFilter, firstCellVelFilter, firstCellPiFilter, useRotation;

    plint lawKind, uzKind, piKind, bcKind, viscKind, firstCellKind, forceKind;

    T initializationTime, meanTime, rmsTime;
    T logT, imageT, avgT;
    plint logIter, imageIter, avgIter, iniIter, meanIter, rmsIter, maxIter;

    bool doMovie;
    T startTime, stopTime, movieTime;
    plint movieStartIter, movieStopIter, movieIter;

    std::string lawId;
    std::string smagoKind;
    std::string uzId, piId, bcId, viscId, firstCellId, forceId;
    plint envelopeWidth;
    T corrFactor;
    plint numQuadPoints;

    Box3D bulk, top, bottom, lesDomain, bottomPlusOne, topMinusOne;

    Param() { }
    Param(std::string xmlFname)
    {
        envelopeWidth = 1;

        XMLreader document(xmlFname);
        document["geom"]["N"].read(N);
        document["geom"]["lx"].read(lx);
        document["geom"]["ly"].read(ly);
        document["geom"]["lz"].read(lz);
        document["geom"]["wallDistance"].read(wallDistance);

        document["flow"]["ReTau"].read(ReTau);
        document["flow"]["uMean"].read(uMean);
        document["flow"]["pertubation"].read(perturbAmplitude);
        document["flow"]["extrapolateDensity"].read(extrapDensity);
        //         if (extrapDensity) envelopeWidth = 2;

        document["flow"]["forcingRef"].read(forceId);
        if (forceId == "ReMean") {
            forceKind = forceNature::ReMean;
        } else if (forceId == "ReCenter") {
            forceKind = forceNature::ReCenter;
        } else if (forceId == "ReTau") {
            forceKind = forceNature::ReTau;
        } else {
            pcout << "Error! no good force kind imposed (ReMean, ReTau and ReCenter)." << std::endl;
            exit(-1);
        }

        document["flow"]["Smago"]["cSmago"].read(cSmago);
        document["flow"]["Smago"]["theta0"].read(theta0);
        document["flow"]["Smago"]["kind"].read(smagoKind);
        if (smagoKind != "FD" && smagoKind != "local" && smagoKind != "vorticity"
            && smagoKind != "dynSmago" && smagoKind != "entropic" && smagoKind != "adm"
            && smagoKind != "mrt" && smagoKind != "consistent-mrt")
        {
            pcout << "Error! no good smagorinsky model (FD or local or vorticity or dynSmago or "
                     "entropic or adm or mrt or consistent-mrt)."
                  << std::endl;
            exit(-1);
        }

        document["flow"]["firstCell"]["kind"].read(firstCellId);
        if (firstCellId == "smago") {
            firstCellKind = firstCellNature::smago;
        } else if (firstCellId == "vorticity") {
            firstCellKind = firstCellNature::vorticity;
        } else if (firstCellId == "streamwise") {
            firstCellKind = firstCellNature::streamwise;
        } else if (firstCellId == "rans") {
            firstCellKind = firstCellNature::rans;
        } else if (firstCellId == "dynSmago") {
            firstCellKind = firstCellNature::dynSmago;
        } else if (firstCellId == "entropic") {
            firstCellKind = firstCellNature::entropic;
        } else if (firstCellId == "nothing") {
            firstCellKind = firstCellNature::nothing;
        } else if (firstCellId == "adm") {
            firstCellKind = firstCellNature::adm;
        } else {
            pcout << "Error! no good first cell treatment (smago, vorticity, streamwise, rans, adm "
                     "or nothing)."
                  << std::endl;
            exit(-1);
        }

        if (smagoKind == "adm") {
            envelopeWidth = FILTER_BULK<T>::vicinity;
        }
        if (firstCellId == "adm") {
            envelopeWidth = std::max(envelopeWidth, (plint)FILTER_FIRST<T>::vicinity);
        }

        document["flow"]["firstCell"]["cSmago"].read(cSmagoFirstCell);
        document["flow"]["firstCell"]["theta0"].read(theta0firstCell);

        document["flow"]["firstCell"]["filter"]["rho"].read(firstCellRhoFilter);
        document["flow"]["firstCell"]["filter"]["u"].read(firstCellVelFilter);
        document["flow"]["firstCell"]["filter"]["pi"].read(firstCellPiFilter);

        document["bc"]["useRotation"].read(useRotation);
        document["bc"]["viscosityModel"].read(viscId);
        cSmagoZerothCell = T();
        if (viscId == "rans")
            viscKind = viscNature::rans;
        else if (viscId == "smago") {
            viscKind = viscNature::smago;
            document["bc"]["cSmago"].read(cSmagoZerothCell);
        } else if (viscId == "nothing")
            viscKind = viscNature::nothing;
        else {
            pcout << "Error. viscId must be chosen among : rans, smago, and nothing." << std::endl;
            exit(1);
        }
        document["bc"]["law"].read(lawId);
        if (lawId == "1d")
            lawKind = lawNature::oneD;
        else if (lawId == "musker")
            lawKind = lawNature::muskerLaw;
        else if (lawId == "monkewitz")
            lawKind = lawNature::monkewitzLaw;
        else {
            pcout << "Error. lawId must be chosen among : 1d and musker, monkewitz or "
                     "monkewitz_musker."
                  << std::endl;
            exit(1);
        }
        document["bc"]["quadraturePoints"].read(numQuadPoints);

        document["bc"]["model"].read(bcId);
        if (bcId == "local")
            bcKind = bcNature::local;
        else if (bcId == "FD")
            bcKind = bcNature::fd;
        else if (bcId == "fdGradient")
            bcKind = bcNature::fdGradient;
        else {
            pcout << "Error. bcId must be chosen among : local, fdGradient and FD." << std::endl;
            exit(1);
        }

        document["bc"]["uzInterp"].read(uzId);
        if (uzId == "zero")
            uzKind = uzInterp::zero;
        else if (uzId == "first")
            uzKind = uzInterp::first;
        else if (uzId == "second") {
            uzKind = uzInterp::second;
            envelopeWidth = 2;
        } else if (uzId == "log")
            uzKind = uzInterp::log;
        else if (uzId == "extrapolation")
            uzKind = uzInterp::extrapolation;
        else {
            pcout << "Error. uzInterp must be chosen among : zero, first, second, extrapolation "
                     "and log."
                  << std::endl;
            exit(1);
        }
        document["bc"]["piInterp"].read(piId);

        if (bcKind == bcNature::local) {
            if (piId == "zero")
                piKind = piInterp::zero;  // no other contribution except log law
            else if (piId == "extrapolation")
                piKind = piInterp::extrapolation;  // pi is extrapolated
            else if (piId == "local")
                piKind = piInterp::local;  // pi is computed locally from the known populations
            else if (piId == "bLayer")
                piKind = piInterp::bLayer;  // pi is computed locally from bozltann boundary layer
            else {
                pcout << "Error. uzInterp must be chosen among : zero, extrapolation, bLayer and "
                         "local."
                      << std::endl;
                exit(1);
            }
        }
        document["io"]["output"].read(outDirName);
        document["io"]["logT"].read(logT);
        document["io"]["imageT"].read(imageT);
        document["io"]["avgT"].read(avgT);
        document["io"]["initializationTime"].read(initializationTime);
        document["io"]["meanTime"].read(meanTime);
        document["io"]["rmsTime"].read(rmsTime);
        document["io"]["movie"]["doMovie"].read(doMovie);
        document["io"]["movie"]["startTime"].read(startTime);
        document["io"]["movie"]["stopTime"].read(stopTime);
        document["io"]["movie"]["movieTime"].read(movieTime);

        //         wallDistance = 0.5;

        if (ReTau != 2003) {
            ReMean = std::pow((T)8 / (T)0.073, (T)4 / (T)7)
                     * std::pow(ReTau, (T)8 / (T)7);  // Dean correlation
            uRat = (T)1.28 * std::pow(ReMean, -(T)0.0116);
        } else {
            ReMean = 81025;  // Jimenez
            uRat = 1.20;     // Jimenez
        }

        //         plint Nref = 10;
        //         uMean *= (T)Nref / (T)N;

        lx *= pi;
        ly *= pi;

        dx = (T)1 / N;
        dt = uMean * dx;

        maxIter = (plint)((initializationTime + meanTime + rmsTime) / dt);
        if (maxIter < 1)
            maxIter = 1;
        meanIter = (plint)((initializationTime + meanTime) / dt);
        if (meanIter < 1)
            meanIter = 1;
        iniIter = (plint)(initializationTime / dt);
        if (iniIter < 1)
            iniIter = 1;

        movieStartIter = (plint)(startTime / dt);
        if (movieStartIter < 1)
            movieStartIter = 1;
        movieStopIter = (plint)(stopTime / dt);
        if (movieStopIter < 1)
            movieStopIter = 1;
        movieIter = (plint)(movieTime / dt);
        if (movieIter < 1)
            movieIter = 1;

        nu = uMean * (T)2 * N / ReMean;

        T nuPhys = (T)2 / ReMean;  // assuming that N=1, and uMean=1 in physical units
        T uTauPhys = ReTau * nuPhys;
        T physForce = uTauPhys * uTauPhys;
        force = physForce * dt * dt / dx;

        uTau = ReTau * nu / N;
        uC = uRat * uMean;
        ReCenter = uC * N / nu;

        omega = (T)1 / (nu * 3.0 + 0.5);
        logIter = (plint)(logT / dt);
        if (logIter == 0)
            logIter = 1;
        imageIter = (plint)(imageT / dt);
        if (imageIter == 0)
            imageIter = 1;
        avgIter = (plint)(avgT / dt);
        if (avgIter == 0)
            avgIter = 1;

        nx = (plint)(lx * (N - (plint)wallDistance));
        ny = (plint)(ly * (N - (plint)wallDistance));
        nz = (plint)(lz * (N - (plint)wallDistance));

        top = Box3D(0, nx - 1, 0, ny - 1, nz - 1, nz - 1);
        bottom = Box3D(0, nx - 1, 0, ny - 1, 0, 0);
        bulk = Box3D(0, nx - 1, 0, ny - 1, 1, nz - 2);

        topMinusOne = top.shift(0, 0, -1);
        bottomPlusOne = bottom.shift(0, 0, 1);

        lesDomain = Box3D(0, nx - 1, 0, ny - 1, 2, nz - 3);
    }

    void writeLog(plb_ofstream &fout)
    {
        fout << "dx  = " << dx << std::endl;
        fout << "dt  = " << dt << std::endl;
        fout << "N  = " << N << std::endl;
        fout << "lx = " << lx << std::endl;
        fout << "ly = " << ly << std::endl;
        fout << "lz = " << lz << std::endl;
        fout << "wall distance = " << wallDistance << std::endl;
        fout << "ReTau = " << ReTau << std::endl;
        fout << "ReMean = " << ReMean << std::endl;
        fout << "ReCenter = " << ReCenter << std::endl;
        fout << "uMean = " << uMean << std::endl;
        fout << "uTau = " << uTau << std::endl;
        fout << "uRat = " << uRat << std::endl;
        fout << "uC = " << uC << std::endl;
        fout << "force = " << force << std::endl;
        fout << "forceKind = " << forceId << std::endl;
        fout << "cSmago = " << cSmago << std::endl;
        fout << "cSmagoZerothCell = " << cSmagoZerothCell << std::endl;
        fout << "cSmagoFirstCell = " << cSmagoFirstCell << std::endl;
        fout << "theta0 = " << theta0 << std::endl;
        fout << "theta0firstCell = " << theta0firstCell << std::endl;
        fout << "nu = " << nu << std::endl;
        fout << "omega = " << omega << std::endl;
        fout << "nx = " << nx << std::endl;
        fout << "ny = " << ny << std::endl;
        fout << "nz = " << nz << std::endl;
        if (extrapDensity == true) {
            fout << "extrapDensity = " << "true" << std::endl;
        } else {
            fout << "extrapDensity = " << "false" << std::endl;
        }
        if (useRotation == true) {
            fout << "useRotation = " << "true" << std::endl;
        } else {
            fout << "useRotation = " << "false" << std::endl;
        }

        fout << "Filtering : " << std::endl;
        fout << "            Rho : " << firstCellRhoFilter << std::endl;
        fout << "            Vel : " << firstCellVelFilter << std::endl;
        fout << "            Pi  : " << firstCellPiFilter << std::endl;
        fout << "smago kind = " << smagoKind << std::endl;
        fout << "Wall law  = " << lawId << std::endl;
        fout << "pi interp = " << piId << std::endl;
        fout << "uz interp = " << uzId << std::endl;
        fout << "bc nature = " << bcId << std::endl;
        fout << "visc nature = " << viscId << std::endl;
        fout << "first nature = " << firstCellId << std::endl;

        fout << "normalization of gradient = " << uTau * uTau / nu << std::endl;
        fout << "envelope width = " << envelopeWidth << std::endl;
    }
};

T tChannelVelocity(T iZ, Param const &params)
{
    T z = (T)(iZ + params.wallDistance) / (T)params.N;
    T u = params.uMean * (T)8 / (T)7 * std::pow((T)1 - util::sqr(z - (T)1), (T)1 / (T)7);
    //     pcout << iZ << " " << z << " " << u << std::endl;
    return u;
}

template <typename T>
class ChannelDensityAndVelocity {
public:
    ChannelDensityAndVelocity(Param params_, T amplitude_ = 0.0001) :
        params(params_), amplitude(amplitude_)
    {
        srand(global::mpi().getRank() + time(NULL));
    }
    void operator()(plint iX, plint iY, plint iZ, T &rho, Array<T, 3> &u) const
    {
        rho = (T)1;

        u[0] =
            tChannelVelocity(iZ, params) + (0.5 - rand() / (T)RAND_MAX) * amplitude * params.uMean;
        u[1] = (0.5 - rand() / (T)RAND_MAX) * amplitude * (T)0.5 * params.uMean;
        u[2] = (0.5 - rand() / (T)RAND_MAX) * amplitude * (T)0.5 * params.uMean;
    }

    void operator()(plint iX, plint iY, plint iZ, Array<T, 3> &u) const
    {
        u[0] = tChannelVelocity(iZ, params);  //+(0.5-rand()/(T)RAND_MAX)*amplitude*params.uMean;
        u[1] = T();                           // (0.5-rand()/(T)RAND_MAX)*amplitude*params.uMean;
        u[2] = T();                           //(0.5-rand()/(T)RAND_MAX)*amplitude*params.uMean;
    }

private:
    Param params;
    T amplitude;
};

void writeSmagoVTK(
    MultiScalarField3D<T> &strainNorm, MultiScalarField3D<T> &strainNormFiltered,
    MultiTensorField3D<T, DESCRIPTOR<T>::d> &vel,
    MultiTensorField3D<T, DESCRIPTOR<T>::d> &velFiltered, MultiTensorField3D<T, 6> &velSqr,
    MultiTensorField3D<T, 6> &velSqrFiltered, MultiTensorField3D<T, 6> &strain,
    MultiTensorField3D<T, 6> &strainFiltered, MultiTensorField3D<T, 6> &strainNormStrain,
    MultiTensorField3D<T, 6> &strainNormStrainFiltered, MultiTensorField3D<T, 6> &resStress,
    MultiTensorField3D<T, 6> &resSubgrid, MultiScalarField3D<T> &num, MultiScalarField3D<T> &denum,
    plint iter)
{
    VtkImageOutput3D<T> vtkOut(createFileName("dynSmagoTest", 0, 8), (T)1);
    vtkOut.writeData<float>(strainNorm, "strainNorm", (T)1);
    vtkOut.writeData<float>(strainNormFiltered, "strainNormFiltered", (T)1);
    vtkOut.writeData<3, float>(vel, "velocity", (T)1);
    vtkOut.writeData<3, float>(velFiltered, "velocityFiltered", (T)1);
    vtkOut.writeData<6, float>(velSqr, "velSqr", (T)1);
    vtkOut.writeData<6, float>(velSqrFiltered, "velSqrFiltered", (T)1);
    vtkOut.writeData<6, float>(strain, "strain", (T)1);
    vtkOut.writeData<6, float>(strainFiltered, "strainFiltered", (T)1);
    vtkOut.writeData<6, float>(strainNormStrain, "strainNormStrain", (T)1);
    vtkOut.writeData<6, float>(strainNormStrainFiltered, "strainNormStrainFiltered", (T)1);
    vtkOut.writeData<6, float>(resStress, "resStress", (T)1);
    vtkOut.writeData<6, float>(resSubgrid, "resSubgrid", (T)1);
    vtkOut.writeData<float>(num, "num", (T)1);
    vtkOut.writeData<float>(denum, "denum", (T)1);
}

template <typename T, template <typename U> class Descriptor>
void channelSetup(
    MultiBlockLattice3D<T, Descriptor> &lattice,
    unique_ptr<MultiTensorField3D<T, Descriptor<T>::q> > &filterTensor, Param const &params)
{
    lattice.periodicity().toggleAll(true);
    if (params.smagoKind == "adm" || params.firstCellKind == firstCellNature::adm) {
        filterTensor->periodicity().toggleAll(true);
    }

    if (params.smagoKind != "mrt" && params.smagoKind != "consistent-mrt") {
        defineDynamics(
            lattice, lattice.getBoundingBox(),
            new IncGuoExternalForceBGKdynamics<T, Descriptor>(params.omega));
    } else {
        defineDynamics(
            lattice, params.bottom,
            new IncGuoExternalForceBGKdynamics<T, Descriptor>(params.omega));
        defineDynamics(
            lattice, params.top, new IncGuoExternalForceBGKdynamics<T, Descriptor>(params.omega));
    }

    plint iLevel = 1;

    if (params.smagoKind == "FD") {
        integrateProcessingFunctional(
            new ComputeSmagoOmegaFunctional3D<T, Descriptor>(params.omega, params.cSmago),
            params.lesDomain, lattice, iLevel);
        ++iLevel;

    } else if (params.smagoKind == "local") {
        integrateProcessingFunctional(
            new ComputeLocalSmagoOmegaFunctional3D<T, Descriptor>(params.omega, params.cSmago),
            params.lesDomain, lattice, iLevel);
        ++iLevel;
    } else if (params.smagoKind == "entropic") {
        defineDynamics(
            lattice, params.lesDomain, new ForcedEntropicDynamics<T, Descriptor>(params.omega));
    }

    if (params.firstCellKind == firstCellNature::entropic) {
        defineDynamics(
            lattice, params.topMinusOne, new ForcedEntropicDynamics<T, DESCRIPTOR>(params.omega));

        defineDynamics(
            lattice, params.bottomPlusOne, new ForcedEntropicDynamics<T, DESCRIPTOR>(params.omega));
    }

    if ((!(params.smagoKind == "adm")) && params.firstCellKind == firstCellNature::adm) {
        integrateProcessingFunctional(
            new BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<
                T, Descriptor, FILTER_FIRST>(params.cSmagoFirstCell, 2),
            params.topMinusOne, lattice, *filterTensor, iLevel);
        integrateProcessingFunctional(
            new BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<
                T, Descriptor, FILTER_FIRST>(params.cSmagoFirstCell, 2),
            params.bottomPlusOne, lattice, *filterTensor, iLevel);
        ++iLevel;
        integrateProcessingFunctional(
            new BoxAllPopulationsToLatticeFunctional3D<T, Descriptor>(), params.topMinusOne,
            lattice, *filterTensor, iLevel);
        integrateProcessingFunctional(
            new BoxAllPopulationsToLatticeFunctional3D<T, Descriptor>(), params.bottomPlusOne,
            lattice, *filterTensor, iLevel);

        ++iLevel;
    }

    if (params.firstCellKind == firstCellNature::smago
        || params.firstCellKind == firstCellNature::streamwise)
    {
        if (params.smagoKind == "FD") {
            integrateProcessingFunctional(
                new ComputeSmagoOmegaFunctional3D<T, Descriptor>(
                    params.omega, params.cSmagoFirstCell),
                params.topMinusOne, lattice, iLevel);

            integrateProcessingFunctional(
                new ComputeSmagoOmegaFunctional3D<T, Descriptor>(
                    params.omega, params.cSmagoFirstCell),
                params.bottomPlusOne, lattice, iLevel);
            ++iLevel;

        } else {
            integrateProcessingFunctional(
                new ComputeLocalSmagoOmegaFunctional3D<T, Descriptor>(
                    params.omega, params.cSmagoFirstCell),
                params.topMinusOne, lattice, iLevel);

            integrateProcessingFunctional(
                new ComputeLocalSmagoOmegaFunctional3D<T, Descriptor>(
                    params.omega, params.cSmagoFirstCell),
                params.bottomPlusOne, lattice, iLevel);

            ++iLevel;
        }
    }

    //     Array<T,Descriptor<T>::d> force0(params.force,0.,0.);
    Array<T, Descriptor<T>::d> force0(params.force, 0., 0.);
    setExternalVector(
        lattice, lattice.getBoundingBox(), Descriptor<T>::ExternalField::forceBeginsAt, force0);

    if (params.bcKind == bcNature::local) {
        integrateProcessingFunctional(
            new LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, 2, 1>(
                params.wallDistance, params.nu, params.cSmagoZerothCell, params.viscKind,
                params.extrapDensity, params.piKind, params.uzKind, params.lawKind,
                params.useRotation, params.numQuadPoints),
            params.top, lattice, iLevel);

        integrateProcessingFunctional(
            new LocalPlaneWallLawBoundaryFunctional3D<T, Descriptor, 2, -1>(
                params.wallDistance, params.nu, params.cSmagoZerothCell, params.viscKind,
                params.extrapDensity, params.piKind, params.uzKind, params.lawKind,
                params.useRotation, params.numQuadPoints),
            params.bottom, lattice, iLevel);

        ++iLevel;
    } else if (params.bcKind == bcNature::fd) {
        setCompositeDynamics(
            lattice, params.top,
            new StoreVelocityDynamics<T, Descriptor>(new NoDynamics<T, Descriptor>));

        setCompositeDynamics(
            lattice, params.bottom,
            new StoreVelocityDynamics<T, Descriptor>(new NoDynamics<T, Descriptor>));

        integrateProcessingFunctional(
            new DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, 2, 1>(
                params.wallDistance, params.nu, params.viscKind, params.uzKind, params.lawKind,
                params.useRotation, params.extrapDensity, params.numQuadPoints),
            params.top, lattice, iLevel);

        integrateProcessingFunctional(
            new DefineVelocityWallLawFdBoundaryFunctional3D<T, Descriptor, 2, -1>(
                params.wallDistance, params.nu, params.viscKind, params.uzKind, params.lawKind,
                params.useRotation, params.extrapDensity, params.numQuadPoints),
            params.bottom, lattice, iLevel);

        ++iLevel;

        integrateProcessingFunctional(
            new FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, 2, 1>(
                params.wallDistance, params.nu, params.cSmagoZerothCell, params.viscKind,
                params.extrapDensity, params.lawKind, params.useRotation),
            params.top, lattice, iLevel);
        integrateProcessingFunctional(
            new FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, 2, -1>(
                params.wallDistance, params.nu, params.cSmagoZerothCell, params.viscKind,
                params.extrapDensity, params.lawKind, params.useRotation),
            params.bottom, lattice, iLevel);
        ++iLevel;
    } else if (params.bcKind == bcNature::fdGradient) {
        setCompositeDynamics(
            lattice, params.top,
            new StoreVelocityDynamics<T, Descriptor>(new NoDynamics<T, Descriptor>));

        setCompositeDynamics(
            lattice, params.bottom,
            new StoreVelocityDynamics<T, Descriptor>(new NoDynamics<T, Descriptor>));

        integrateProcessingFunctional(
            new DefineVelocityGradientWallLawFdBoundaryFunctional3D<T, Descriptor, 2, 1>(
                params.wallDistance, params.nu, params.viscKind, params.uzKind, params.lawKind,
                params.useRotation, params.numQuadPoints),
            params.top, lattice, iLevel);

        integrateProcessingFunctional(
            new DefineVelocityGradientWallLawFdBoundaryFunctional3D<T, Descriptor, 2, -1>(
                params.wallDistance, params.nu, params.viscKind, params.uzKind, params.lawKind,
                params.useRotation, params.numQuadPoints),
            params.bottom, lattice, iLevel);

        ++iLevel;

        integrateProcessingFunctional(
            new FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, 2, 1>(
                params.wallDistance, params.nu, params.cSmagoZerothCell, params.viscKind,
                params.extrapDensity, params.lawKind, params.useRotation),
            params.top, lattice, iLevel);
        integrateProcessingFunctional(
            new FdPlaneWallLawBoundaryFunctional3D<T, Descriptor, 2, -1>(
                params.wallDistance, params.nu, params.cSmagoZerothCell, params.viscKind,
                params.extrapDensity, params.lawKind, params.useRotation),
            params.bottom, lattice, iLevel);

        ++iLevel;
    }

    if (params.firstCellKind == firstCellNature::rans) {
        integrateProcessingFunctional(
            new DefineRansViscosityFunctional3D<T, Descriptor, 2, 1>(
                params.wallDistance + (T)1, params.nu, params.lawKind, params.cSmagoFirstCell,
                params.firstCellRhoFilter, params.firstCellVelFilter, params.firstCellPiFilter,
                params.useRotation, params.numQuadPoints),
            params.topMinusOne, lattice, iLevel);

        integrateProcessingFunctional(
            new DefineRansViscosityFunctional3D<T, Descriptor, 2, -1>(
                params.wallDistance + (T)1, params.nu, params.lawKind, params.cSmagoFirstCell,
                params.firstCellRhoFilter, params.firstCellVelFilter, params.firstCellPiFilter,
                params.useRotation, params.numQuadPoints),
            params.bottomPlusOne, lattice, iLevel);

        ++iLevel;
    }

    if (params.smagoKind == "adm") {
        integrateProcessingFunctional(
            new BoxFilterAndCopyToTensorFieldFunctional3D<T, Descriptor, FILTER_BULK>(
                params.cSmago),
            params.lesDomain, lattice, *filterTensor, iLevel);
        if (params.firstCellKind == firstCellNature::adm) {
            integrateProcessingFunctional(
                new BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<
                    T, Descriptor, FILTER_FIRST>(params.cSmagoFirstCell, 2),
                params.topMinusOne, lattice, *filterTensor, iLevel);
            integrateProcessingFunctional(
                new BoxFilterDeactivatedDirectionAndCopyToTensorFieldFunctional3D<
                    T, Descriptor, FILTER_FIRST>(params.cSmagoFirstCell, 2),
                params.bottomPlusOne, lattice, *filterTensor, iLevel);
        }
        ++iLevel;
        integrateProcessingFunctional(
            new BoxAllPopulationsToLatticeFunctional3D<T, Descriptor>(), params.lesDomain, lattice,
            *filterTensor, iLevel);
        if (params.firstCellKind == firstCellNature::adm) {
            integrateProcessingFunctional(
                new BoxAllPopulationsToLatticeFunctional3D<T, Descriptor>(), params.topMinusOne,
                lattice, *filterTensor, iLevel);
            integrateProcessingFunctional(
                new BoxAllPopulationsToLatticeFunctional3D<T, Descriptor>(), params.bottomPlusOne,
                lattice, *filterTensor, iLevel);
        }
        ++iLevel;
    }

    setBoundaryVelocity(
        lattice, lattice.getBoundingBox(), ChannelDensityAndVelocity<T>(params, T()));

    initializeAtEquilibrium(
        lattice, lattice.getBoundingBox(),
        ChannelDensityAndVelocity<T>(params, params.perturbAmplitude));
}

void writeVTK(MultiBlockLattice3D<T, DESCRIPTOR> &lattice, Param const &params, plint iter)
{
    //     T dx = params.dx;
    //     T dt = params.dt;

    std::unique_ptr<MultiTensorField3D<T, 3> > vel = computeVelocity(lattice);
    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::d> > force =
        generateMultiTensorField<T, DESCRIPTOR<T>::d>(lattice, lattice.getBoundingBox());

    applyProcessingFunctional(
        new BoxCopyExternalForceToTensorField3D<T, DESCRIPTOR>(), lattice.getBoundingBox(), lattice,
        *force);

    VtkImageOutput3D<T> vtkOut(createFileName("vtk", iter, 8), (T)1);
    vtkOut.writeData<float>(*computeRhoBar(lattice), "density", (T)1);
    vtkOut.writeData<3, float>(*vel, "velocity", (T)1 /*dx/dt*/);
    //     vtkOut.writeData<3,float>(*force, "force", dx/(dt*dt));
    //     vtkOut.writeData<6,float>(*computeShearStress(lattice), "stress", (T)1 /*dx*dx/dt/dt*/);
    vtkOut.writeData<6, float>(
        *computeStrainRateFromStress(lattice), "strainFromStress", (T)1 /*(T)1/dt*/);
    vtkOut.writeData<6, float>(*computeStrainRate(*vel), "strain", (T)1 /*(T)1/dt*/);
    vtkOut.writeData<float>(*computeVelocityNorm(lattice), "velocityNorm", (T)1 /*dx/dt*/);
    vtkOut.writeData<float>(*computeOmega(lattice), "omega", (T)1);
    //     vtkOut.writeData<3,float>(*computeVorticity(*vel), "vorticity", (T)1/*1./(dt*dt)*/);
    //     vtkOut.writeData<float>(*computeQcriterion(*computeVorticity(*vel),*computeStrainRate(*vel)),
    //     "qFactor", (T)1/*1./(dt*dt)*/);
}

void movieVTK(MultiBlockLattice3D<T, DESCRIPTOR> &lattice, Param const &params, plint iter)
{
    T dx = params.dx;
    T dt = params.dt;

    std::unique_ptr<MultiTensorField3D<T, 3> > vel = computeVelocity(lattice);
    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::d> > force =
        generateMultiTensorField<T, DESCRIPTOR<T>::d>(lattice, lattice.getBoundingBox());

    applyProcessingFunctional(
        new BoxCopyExternalForceToTensorField3D<T, DESCRIPTOR>(), lattice.getBoundingBox(), lattice,
        *force);

    VtkImageOutput3D<T> vtkOut(createFileName("movie", iter, 8), (T)1);
    vtkOut.writeData<float>(*computeRhoBar(lattice), "density", (T)1);
    vtkOut.writeData<3, float>(*vel, "velocity", (T)dx / dt);
    //     vtkOut.writeData<3,float>(*force, "force", dx/(dt*dt));
    //     vtkOut.writeData<6,float>(*computeShearStress(lattice), "stress", (T)1 /*dx*dx/dt/dt*/);
    //     vtkOut.writeData<6,float>(*computeStrainRateFromStress(lattice), "strainFromStress",
    //     (T)1/*(T)1/dt*/); vtkOut.writeData<6,float>(*computeStrainRate(*vel), "strain",
    //     (T)1/*(T)1/dt*/);
    vtkOut.writeData<float>(*computeVelocityNorm(lattice), "velocityNorm", (T)dx / dt);
    //     vtkOut.writeData<float>(*computeOmega(lattice), "omega", (T)1);
    vtkOut.writeData<3, float>(*computeVorticity(*vel), "vorticity", (T)1. / (dt * dt));
    vtkOut.writeData<float>(
        *computeQcriterion(*computeVorticity(*vel), *computeStrainRate(*vel)), "qFactor",
        (T)1. / (dt * dt));
}

void writeVTK(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice, MultiTensorField3D<T, DESCRIPTOR<T>::q> &avgF,
    MultiTensorField3D<T, DESCRIPTOR<T>::q> &avgFeq,
    MultiTensorField3D<T, DESCRIPTOR<T>::q> &avgFneq,
    MultiTensorField3D<T, DESCRIPTOR<T>::d> &avgVel, MultiScalarField3D<T> &avgVisc,
    Param const &params, plint iter)
{
    T dx = params.dx;
    T dt = params.dt;

    VtkImageOutput3D<T> vtkOut(createFileName("distr", iter, 8), (T)1);
    vtkOut.writeData<19, float>(avgF, "f", (T)1);
    vtkOut.writeData<19, float>(avgFeq, "feq", (T)1);
    vtkOut.writeData<19, float>(avgFneq, "fneq", (T)1);
    vtkOut.writeData<3, float>(avgVel, "u", (T)dx / dt);
    vtkOut.writeData<3, float>(*subtract(*computeVelocity(lattice), avgVel), "uPrime", (T)dx / dt);
    vtkOut.writeData<float>(avgVisc, "visc", (T)1);
}

int main(int argc, char *argv[])
{
    plbInit(&argc, &argv);
    global::IOpolicy().activateParallelIO(true);

    // 1. Read command-line parameter: the input file name.
    string xmlFileName;
    try {
        global::argv(1).read(xmlFileName);
    } catch (PlbIOException &exception) {
        pcout << "Wrong parameters; the syntax is: " << (std::string)global::argv(0)
              << " input-file.xml" << std::endl;
        return -1;
    }

    Param param;

    // 2. Read input parameters from the XML file.
    try {
        param = Param(xmlFileName);
    } catch (PlbIOException &exception) {
        pcout << exception.what() << std::endl;
        return -1;
    }

    global::directories().setOutputDir(param.outDirName);

    plint nx = param.nx;
    plint ny = param.ny;
    plint nz = param.nz;

    std::string logname = global::directories().getImageOutDir() + "log.dat";
    plb_ofstream flog(logname.c_str());
    param.writeLog(flog);
    flog << "total simulation time = " << param.maxIter * param.dt << std::endl;
    pcout << setprecision(15) << "nu0 = " << param.nu << std::endl;

    //     T rho = (T)1;
    //     T distance = (T)0.5;
    //     pcout << "nu = " << param.nu << std::endl;
    //     MonkewitzLaw<T,DESCRIPTOR> model(0.08, param.nu);
    //     T tauW = model.computeFriction((T)1+distance);
    //     T uTau = model.computeFrictionVelocity(tauW);
    //     T uw = model.computeVelocity(distance, tauW);
    //     T du_dy = model.computeVelocityDeriv(distance, tauW);
    //     T nuRANS = model.computeRANSviscosity(distance, tauW);
    //     pcout << "uTau = " << uTau << " ; uw = " << uw << " ; du_dy = " << du_dy << " ; nu = " <<
    //     nuRANS/param.nu << std::endl;
    //
    //     T dp_dx = -(T)0.0001;
    //     distance = (T)1;
    //     OneDimEquation<T,DESCRIPTOR> model1D(0.08, param.nu, dp_dx, rho);
    //     tauW = 0.00001;
    //     uTau = model1D.computeFrictionVelocity(tauW);
    //     uw = model1D.computeVelocity(distance, tauW);
    //     du_dy = model1D.computeVelocityDeriv(distance, tauW);
    //     nuRANS = model1D.computeRANSviscosity(distance, tauW);
    //
    //     pcout << "uTau = " << uTau << " ; uw = " << uw << " ; du_dy = " << du_dy << " ; nu = " <<
    //     param.nu << std::endl;

    //     for (T iA = 0; iA < 10.0; iA += 0.001) {
    //         pcout << iA*uTau/param.nu << " " << model.computeVelocity(iA, uTau) << " " <<
    //         model.computeVelocityDeriv(iA, uTau) << " " << model.computeRANSviscosity(iA, uTau)
    //         << std::endl;
    //     }

    MultiBlockLattice3D<T, DESCRIPTOR> *lattice;

    if (param.smagoKind != "mrt" && param.smagoKind != "consistent-mrt") {
        lattice = new MultiBlockLattice3D<T, DESCRIPTOR>(
            defaultMultiBlockPolicy3D().getMultiBlockManagement(nx, ny, nz, param.envelopeWidth),
            defaultMultiBlockPolicy3D().getBlockCommunicator(),
            defaultMultiBlockPolicy3D().getCombinedStatistics(),
            defaultMultiBlockPolicy3D().getMultiCellAccess<T, DESCRIPTOR>(),
            new IncGuoExternalForceBGKdynamics<T, DESCRIPTOR>(param.omega));
    } else if (param.smagoKind == "mrt") {
        lattice = new MultiBlockLattice3D<T, DESCRIPTOR>(
            defaultMultiBlockPolicy3D().getMultiBlockManagement(nx, ny, nz, param.envelopeWidth),
            defaultMultiBlockPolicy3D().getBlockCommunicator(),
            defaultMultiBlockPolicy3D().getCombinedStatistics(),
            defaultMultiBlockPolicy3D().getMultiCellAccess<T, DESCRIPTOR>(),
            new GuoExternalForceSmagorinskyIncMRTdynamics<T, DESCRIPTOR>(
                param.omega, param.cSmago));
    } else if (param.smagoKind == "consistent-mrt") {
        lattice = new MultiBlockLattice3D<T, DESCRIPTOR>(
            defaultMultiBlockPolicy3D().getMultiBlockManagement(nx, ny, nz, param.envelopeWidth),
            defaultMultiBlockPolicy3D().getBlockCommunicator(),
            defaultMultiBlockPolicy3D().getCombinedStatistics(),
            defaultMultiBlockPolicy3D().getMultiCellAccess<T, DESCRIPTOR>(),
            new GuoExternalForceConsistentSmagorinskyIncMRTdynamics<T, DESCRIPTOR>(
                param.omega, param.cSmago));
    }

    flog << "first cell at : " << param.uTau / param.nu * param.wallDistance << std::endl;

    std::unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::q> > filterTensor;
    if (param.smagoKind == "adm" || param.firstCellKind == firstCellNature::adm) {
        filterTensor =
            generateMultiTensorField<T, DESCRIPTOR<T>::q>(*lattice, lattice->getBoundingBox());
    }
    channelSetup(*lattice, filterTensor, param);

    writeVTK(*lattice, param, -1);

    std::string fname = global::directories().getImageOutDir() + "energy.dat";
    plb_ofstream fenergy(fname.c_str());
    fenergy << "#time      energy" << std::endl;

    fname = global::directories().getImageOutDir() + "reynolds.dat";
    plb_ofstream freynolds(fname.c_str());
    freynolds
        << "#time      Re_tau     Re_c       Re_m       u_c/u_m   expected u_c     effective force"
        << std::endl;

    fname = global::directories().getImageOutDir() + "uTau.dat";
    plb_ofstream fuTau(fname.c_str());
    fuTau << "#time      uTau     uTauTop       uTauBottom" << std::endl;

    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::d> > avgVelocity =
        generateMultiTensorField<T, DESCRIPTOR<T>::d>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::d> > totVelocity =
        generateMultiTensorField<T, DESCRIPTOR<T>::d>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiScalarField3D<T> > uxRms =
        generateMultiScalarField<T>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiScalarField3D<T> > uyRms =
        generateMultiScalarField<T>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiScalarField3D<T> > uzRms =
        generateMultiScalarField<T>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiScalarField3D<T> > uxuzRms =
        generateMultiScalarField<T>(*lattice, lattice->getBoundingBox());

    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::q> > avgF =
        generateMultiTensorField<T, DESCRIPTOR<T>::q>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::q> > avgFeq =
        generateMultiTensorField<T, DESCRIPTOR<T>::q>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::q> > avgFneq =
        generateMultiTensorField<T, DESCRIPTOR<T>::q>(*lattice, lattice->getBoundingBox());
    unique_ptr<MultiScalarField3D<T> > avgVisc =
        generateMultiScalarField<T>(*lattice, lattice->getBoundingBox());

    //     integration::GaussIntegration<T,integration::Quartic<T> >
    //     bla(-(T)1,(T)10,(plint)11,integration::Quartic<T>()); pcout << bla.integrate() <<
    //     std::endl;

    T avgUtau = T();

    lattice->initialize();

    bool firstAvg = true;
    bool firstRms = true;
    plint iAvg = 0;
    plint iUtau = 0;
    plint iRms = 0;
    T previousIterationTime = T();
    plint iT = 0;
    for (; iT < param.maxIter; ++iT) {
        if (iT % param.imageIter == 0) {
            flog << "Saving VTK " << endl;
            writeVTK(*lattice, param, iT);
        }

        if (param.doMovie) {
            if ((iT % param.movieIter == 0) && (iT >= param.movieStartIter)
                && (iT <= param.movieStopIter))
            {
                flog << "Saving movie VTK " << endl;
                movieVTK(*lattice, param, iT);
            }
        }

        if (iT % param.avgIter == 0 && iAvg != 0) {
            flog << "Saving average VTK " << endl;
            writeVTK(
                *lattice, *multiply((T)1 / (T)iAvg, *avgF), *multiply((T)1 / (T)iAvg, *avgFeq),
                *multiply((T)1 / (T)iAvg, *avgFneq), *multiply((T)1 / (T)iAvg, *totVelocity),
                *multiply((T)1 / (T)iAvg, *avgVisc), param, iT);
        }

        if (iT % param.logIter == 0) {
            // compute ux at the middle of the channel
            T centerU = computeAverage(*extractComponent(
                *computeVelocity(*lattice, Box3D(0, nx - 1, 0, ny - 1, (nz - 1) / 2, (nz - 1) / 2)),
                0));
            // compute Re based on the channel half width and the center velocity
            T Rec = param.N * centerU / param.nu;
            // compute average velocity in the channel
            T avgU = computeAverage(*extractComponent(*computeVelocity(*lattice), 0));
            // compute average Re number based on the channel width and average velocity
            T Rem = param.N * 2 * avgU / param.nu;

            unique_ptr<MultiScalarField3D<T> > uTauTop =
                generateMultiScalarField<T>(*lattice, param.top);
            unique_ptr<MultiScalarField3D<T> > uTauBottom =
                generateMultiScalarField<T>(*lattice, param.bottom);

            applyProcessingFunctional(
                new BoxComputeFrictionVelocity3D<T, DESCRIPTOR, 2, 1>(
                    param.wallDistance, param.nu, param.lawKind, param.numQuadPoints),
                param.top, *lattice, *uTauTop);

            applyProcessingFunctional(
                new BoxComputeFrictionVelocity3D<T, DESCRIPTOR, 2, -1>(
                    param.wallDistance, param.nu, param.lawKind, param.numQuadPoints),
                param.bottom, *lattice, *uTauBottom);

            T uTauT = computeAverage(*uTauTop);
            T uTauB = computeAverage(*uTauBottom);
            T uTau = (uTauT + uTauB) / (T)2;

            // setting force according to the mass flux
            T effectiveForce = T();
            if (param.forceKind == forceNature::ReTau) {
                effectiveForce = param.force
                                 + (param.ReTau - uTau * param.N / param.nu) / param.ReTau
                                       * param.dt * param.dt / param.dx;
            } else if (param.forceKind == forceNature::ReCenter) {
                effectiveForce = param.force + (param.uC - centerU) * param.dt;
            } else if (param.forceKind == forceNature::ReMean) {
                effectiveForce = param.force + (param.uMean - avgU) * param.dt;
            }
            Array<T, DESCRIPTOR<T>::d> force0(effectiveForce, 0., 0.);
            setExternalVector(
                *lattice, lattice->getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                force0);
            //             setExternalVector(*lattice, param.bulk,
            //             DESCRIPTOR<T>::ExternalField::forceBeginsAt, force0);
            //             setExternalVector(*lattice, param.top,
            //             DESCRIPTOR<T>::ExternalField::forceBeginsAt, Array<T,3>(0.0,0.0,0.0));
            //             setExternalVector(*lattice, param.bottom,
            //             DESCRIPTOR<T>::ExternalField::forceBeginsAt, Array<T,3>(0.0,0.0,0.0));

            T Ret = param.N * uTau / param.nu;
            freynolds << iT * param.dt << " " << Ret << " " << Rec << " " << Rem << " "
                      << centerU / avgU << " " << param.uRat << " " << effectiveForce << std::endl;

            fuTau << iT * param.dt << " " << uTau << " " << uTauT << " " << uTauB << std::endl;

            if (iT > param.iniIter) {
                avgUtau += uTau;

                iUtau += 1;
            }

            if (iT > param.iniIter) {
                if (firstAvg) {
                    totVelocity = computeVelocity(*lattice);
                    firstAvg = false;

                    avgF = computeAllPopulations(*lattice);
                    avgFeq = computeEquilibrium(*lattice);
                    avgFneq = subtract(*avgF, *avgFeq);

                    avgVisc = computeKinematicViscosity(*lattice);
                } else {
                    totVelocity = add(*totVelocity, *computeVelocity(*lattice));

                    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::q> > f =
                        computeAllPopulations(*lattice);
                    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::q> > feq =
                        computeEquilibrium(*lattice);

                    avgF = add(*avgF, *f);
                    avgFeq = add(*avgFeq, *feq);
                    avgFneq = add(*avgFneq, *subtract(*f, *feq));

                    avgVisc = add(*avgVisc, *computeKinematicViscosity(*lattice));
                }
                iAvg += 1;
            }

            if (iT > param.meanIter) {
                if (firstRms) {
                    avgVelocity = multiply((T)1 / (T)iAvg, *totVelocity);

                    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::d> > diffVel =
                        subtract(*computeVelocity(*lattice), *avgVelocity);
                    uxRms =
                        multiply(*extractComponent(*diffVel, 0), *extractComponent(*diffVel, 0));
                    uyRms =
                        multiply(*extractComponent(*diffVel, 1), *extractComponent(*diffVel, 1));
                    uzRms =
                        multiply(*extractComponent(*diffVel, 2), *extractComponent(*diffVel, 2));
                    uxuzRms =
                        multiply(*extractComponent(*diffVel, 0), *extractComponent(*diffVel, 2));

                    firstRms = false;
                } else {
                    unique_ptr<MultiTensorField3D<T, DESCRIPTOR<T>::d> > diffVel =
                        subtract(*computeVelocity(*lattice), *avgVelocity);
                    uxRms = add(
                        *uxRms,
                        *multiply(*extractComponent(*diffVel, 0), *extractComponent(*diffVel, 0)));
                    uyRms = add(
                        *uyRms,
                        *multiply(*extractComponent(*diffVel, 1), *extractComponent(*diffVel, 1)));
                    uzRms = add(
                        *uzRms,
                        *multiply(*extractComponent(*diffVel, 2), *extractComponent(*diffVel, 2)));
                    uxuzRms = add(
                        *uxuzRms,
                        *multiply(*extractComponent(*diffVel, 0), *extractComponent(*diffVel, 2)));
                }
                iRms += 1;
            }
        }

        global::timer("mainLoop").restart();
        lattice->collideAndStream();
        //         stripeOffDensityOffset(*lattice,lattice->getBoundingBox(),
        //         computeAverage(*computeRhoBar(*lattice)));
        if (param.smagoKind == "dynSmago") {
            setDynamicSmagorinskyConstant(*lattice, param.omega, param.lesDomain);
        } else if (param.smagoKind == "vorticity") {
            setSelectiveViscosity(*lattice, param.nu, param.cSmago, param.theta0, param.lesDomain);
        }

        if (param.firstCellKind == firstCellNature::vorticity) {
            setWallSelectiveViscosity<T, DESCRIPTOR, +1>(
                *lattice, param.nu, param.cSmagoFirstCell, param.theta0firstCell,
                param.topMinusOne);
            setWallSelectiveViscosity<T, DESCRIPTOR, -1>(
                *lattice, param.nu, param.cSmagoFirstCell, param.theta0firstCell,
                param.bottomPlusOne);
        } else if (param.firstCellKind == firstCellNature::streamwise) {
            setStreamwiseViscosity<T, DESCRIPTOR, +1>(
                *lattice, param.wallDistance, param.nu, param.lawKind, param.topMinusOne);
            setStreamwiseViscosity<T, DESCRIPTOR, -1>(
                *lattice, param.wallDistance, param.nu, param.lawKind, param.bottomPlusOne);
        }
        if (param.firstCellKind == firstCellNature::dynSmago) {
            setDynamicSmagorinskyConstant(*lattice, param.omega, param.topMinusOne);
            setDynamicSmagorinskyConstant(*lattice, param.omega, param.bottomPlusOne);
        }

        previousIterationTime = global::timer("mainLoop").stop();

        if (iT % param.logIter == 0) {
            flog << "step " << iT << "; t=" << iT * param.dt
                 << "; Av Energy = " << getStoredAverageEnergy(*lattice)
                 << "; Av Density =" << getStoredAverageDensity(*lattice);
            flog << endl;

            flog << "Time spent during previous iteration: " << previousIterationTime << endl;

            fenergy << iT * param.dt << " " << getStoredAverageEnergy(*lattice) << std::endl;

            if (getStoredAverageEnergy(*lattice) != getStoredAverageEnergy(*lattice)) {
                pcout << "Error simulation diverged. Check params" << std::endl;
                exit(-1);
            }
        }
    }

    avgF = multiply((T)1 / (T)iAvg, *avgF);
    avgFeq = multiply((T)1 / (T)iAvg, *avgFeq);
    avgFneq = multiply((T)1 / (T)iAvg, *avgFneq);
    avgVisc = multiply((T)1 / (T)iAvg, *avgVisc);

    writeVTK(*lattice, *avgF, *avgFeq, *avgFneq, *avgVelocity, *avgVisc, param, iT);

    flog << "Simulation ended, number of iterations for average = " << iAvg
         << ", and for rms = " << iRms << std::endl;

    flog << "Computing uxRms." << std::endl;
    uxRms = multiply((T)1 / (T)iRms, *uxRms);
    flog << "Computing uyRms." << std::endl;
    uyRms = multiply((T)1 / (T)iRms, *uyRms);
    flog << "Computing uzRms." << std::endl;
    uzRms = multiply((T)1 / (T)iRms, *uzRms);
    flog << "Computing uxuzRms." << std::endl;
    uxuzRms = multiply((T)1 / (T)iRms, *uxuzRms);

    flog << "average uTau = " << avgUtau / (T)(iUtau) << std::endl;

    fname = global::directories().getImageOutDir() + "avgVel.dat";
    plb_ofstream fvel(fname.c_str());
    fvel << *avgVelocity;
    fvel.close();

    fname = global::directories().getImageOutDir() + "avgUxRms.dat";
    plb_ofstream fuxrms(fname.c_str());
    fuxrms << *uxRms;
    fuxrms.close();

    fname = global::directories().getImageOutDir() + "avgUyRms.dat";
    plb_ofstream fuyrms(fname.c_str());
    fuyrms << *uyRms;
    fuyrms.close();

    fname = global::directories().getImageOutDir() + "avgUzRms.dat";
    plb_ofstream fuzrms(fname.c_str());
    fuzrms << *uzRms;
    fuzrms.close();

    fname = global::directories().getImageOutDir() + "avgUxUzRms.dat";
    plb_ofstream fuxuzrms(fname.c_str());
    fuxuzrms << *uxuzRms;
    fuxuzrms.close();

    fenergy.close();
    freynolds.close();

    if (lattice != 0)
        delete lattice;
}
