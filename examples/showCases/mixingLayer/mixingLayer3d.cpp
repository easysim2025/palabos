/* This file is part of the Palabos library.
 *
 * The Palabos software is developed since 2011 by FlowKit-Numeca Group Sarl
 * (Switzerland) and the University of Geneva (Switzerland), which jointly
 * own the IP rights for most of the code base. Since October 2019, the
 * Palabos project is maintained by the University of Geneva and accepts
 * source code contributions from the community.
 *
 * Contact:
 * Jonas Latt
 * Computer Science Department
 * University of Geneva
 * 7 Route de Drize
 * 1227 Carouge, Switzerland
 * jonas.latt@unige.ch
 *
 * The most recent release of Palabos can be downloaded at
 * <https://palabos.unige.ch/>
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

/** \file
 * Flow in a lid-driven 3D cavity. The cavity is square and has no-slip walls,
 * except for the top wall which is diagonally driven with a constant
 * velocity. The benchmark is challenging because of the velocity
 * discontinuities on corner nodes.
 **/

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "argparse.hpp"
#include "atomicBlock/dataProcessingFunctional3D.h"
#include "boundaryCondition/boundaryCondition.h"
#include "complexDynamics/smagorinskyDynamics.h"
#include "core/units.h"
#include "dataProcessors/dataAnalysisWrapper3D.h"
#include "io/parallelIO.h"
#include "multiBlock/multiBlockLattice3D.h"
#include "multiBlock/multiDataField3D.h"
#include "palabos2D.h"
#include "palabos2D.hh"
#include "palabos3D.h"
#include "palabos3D.hh"

using namespace plb;
using namespace std;

typedef double T;
#define DESCRIPTOR descriptors::AbsorbingWaveD3Q19Descriptor

template <typename Ty>
std::string stringify(Ty number)
{
    std::ostringstream oss;
    if (!(oss << number)) {
        std::cout << "Error in function stringify" << std::endl;
        exit(1);
    }

    return oss.str();
}

template <typename T, template <class U> class Descriptor>
class InitialMixingLayerFunctional3D : public BoxProcessingFunctional3D_L<T, Descriptor> {
public:
    InitialMixingLayerFunctional3D(IncomprFlowParam<T> parameters_, T amplitude_, T phase_[36]) :
        parameters(parameters_), amplitude(amplitude_)
    {
        for (plint i = 0; i < 36; ++i) {
            phase[i] = phase_[i];
        }
    }

    virtual void process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
    {
        T rho = (T)1;

        const plint nx = parameters.getNx();
        const plint ny = parameters.getNy();
        const plint nz = parameters.getNz();

        T waveNumbers[12][2] = {{8, 0}, {4, 0},  {2, 0}, {1, 0},  {8, 8}, {8, -8},
                                {4, 4}, {4, -4}, {2, 2}, {2, -2}, {1, 1}, {1, -1}};

        Dot3D relativeOffset = lattice.getLocation();
        for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
            plint aX = iX + relativeOffset.x;
            for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
                plint aY = iY + relativeOffset.y;

                for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                    plint aZ = iZ + relativeOffset.z;

                    Array<T, Descriptor<T>::d> u;
                    u.resetToZero();

                    u[0] =
                        0.5 * parameters.getLatticeU()
                        * std::erf(
                            ((T)aY - (T)ny / (T)2) / sqrt(2 * M_PI) * parameters.getResolution());

                    *lattice.get(iX, iY, iZ)
                         .getExternal(Descriptor<T>::ExternalField::rhoBarBeginsAt) = T();
                    u.to_cArray(lattice.get(iX, iY, iZ)
                                    .getExternal(Descriptor<T>::ExternalField::uBeginsAt));

                    T perturbation[3] = {T(), T(), T()};
                    for (plint i = 0; i < 12; ++i) {
                        T kx = (T)2 * M_PI * waveNumbers[i][0] / (T)nx;
                        T kz = (T)2 * M_PI * waveNumbers[i][1] / (T)nz;
                        if (i >= 4) {
                            // perturbation[0] += cos(kx * aX + kz * aZ + phase[3 * i]);

                            perturbation[0] += cos(kx * aX + kz * aZ + phase[3 * i])
                                               + sin(kx * aX + kz * aZ + phase[3 * i]);
                            perturbation[1] += sin(kx * aX + kz * aZ + phase[3 * i + 1]);
                            perturbation[2] += -sin(kx * aX + kz * aZ + phase[3 * i + 2]);
                        }
                    }

                    for (int i = 0; i < 3; ++i) {
                        perturbation[i] *=
                            amplitude * parameters.getLatticeU()
                            * exp(
                                -0.5
                                * util::sqr(((T)aY - (T)ny / (T)2) / parameters.getResolution()));
                    }
                    for (int i = 0; i < 3; ++i) {
                        u[i] += perturbation[i] / (T)8;
                    }

                    iniCellAtEquilibrium(lattice.get(iX, iY, iZ), rho, u);
                }
            }
        }
    }
    virtual InitialMixingLayerFunctional3D<T, Descriptor> *clone() const
    {
        return new InitialMixingLayerFunctional3D<T, Descriptor>(*this);
    }
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const
    {
        modified[0] = modif::staticVariables;
    }

private:
    IncomprFlowParam<T> parameters;
    T amplitude;
    T phase[36];
};

template <typename T>
class SigmaFunction {
public:
    SigmaFunction(Box3D domain_, plint L_, T omega, T xiFactor) :
        domain(domain_), L(L_), xi(omega - xiFactor)
    { }
    T operator()(plint, plint iY, plint) const
    {
        std::vector<plint> distances;
        addDistance(domain.y0 + L, iY, distances);
        addDistance(iY, domain.y1 - L, distances);

        plint distance = 0;
        for (pluint i = 0; i < distances.size(); ++i) {
            if (distances[i] > distance) {
                distance = distances[i];
            }
        }

        if (distance == 0) {
            return T();
        } else {
            return xi * sigma(T(), (T)L, (T)distance);
        }
    }

private:
    void addDistance(plint from, plint pos, std::vector<plint> &distances) const
    {
        plint dist = from - pos;
        if (dist > 0) {
            distances.push_back(dist);
        }
    }
    static T sigma(T x0, T x1, T x)
    {
        return (3125. * (x1 - x) * pow(x - x0, 4.)) / (256. * pow(x1 - x0, 5.));
    }

private:
    Box3D domain;
    plint L;
    T xi;
};

plint getAbsorptionCells(plint n, T absorption)
{
    if (absorption == T()) {
        return 0;
    } else {
        return (plint)(n * absorption / 2 + 0.5);
    }
}

void mixinLayerSetup(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice, IncomprFlowParam<T> const &parameters, T amplitude,
    T absorption, OnLatticeBoundaryCondition3D<T, DESCRIPTOR> &boundaryCondition)
{
    const plint nx = parameters.getNx();
    const plint ny = parameters.getNy();
    const plint nz = parameters.getNz();
    Box3D top = Box3D(0, nx - 1, ny - 1, ny - 1, 0, nz - 1);
    Box3D bottom = Box3D(0, nx - 1, 0, 0, 0, nz - 1);

    // boundaryCondition.addVelocityBoundary1P(top, lattice, boundary::freeslip);
    // boundaryCondition.addVelocityBoundary1N(bottom, lattice, boundary::freeslip);
    boundaryCondition.addVelocityBoundary1P(top, lattice, boundary::dirichlet);
    boundaryCondition.addVelocityBoundary1N(bottom, lattice, boundary::dirichlet);
    setBoundaryVelocity(lattice, top, {parameters.getLatticeU() / 2, T(), T()});
    setBoundaryVelocity(lattice, bottom, {-parameters.getLatticeU() / 2, T(), T()});

    T phase[36] = {T()};
    for (plint i = 0; i < 36; ++i) {
        phase[i] = (T)rand() / (T)RAND_MAX * 2 * M_PI;
    }
    applyProcessingFunctional(
        new InitialMixingLayerFunctional3D<T, DESCRIPTOR>(parameters, amplitude, phase),
        lattice.getBoundingBox(), lattice);

    auto density = computeDensity(lattice);
    auto velocity = computeVelocity(lattice);
    std::unique_ptr<MultiTensorField3D<T, 6> > S = computeStrainRate(*velocity);

    recomposeFromFlowVariables(lattice, *density, *velocity, *S);

    plint numCells = getAbsorptionCells(parameters.getNy() - 1, absorption);
    pcout << "Number of absorption cells: " << numCells << std::endl;
    if (numCells > 0) {
        std::vector<MultiBlock3D *> args;
        args.push_back(&lattice);

        T xiFactor = 0.1 * parameters.getOmega();
        setGenericExternalScalar(
            lattice, lattice.getBoundingBox(), DESCRIPTOR<T>::ExternalField::sigmaBeginsAt,
            SigmaFunction<T>(lattice.getBoundingBox(), numCells, parameters.getOmega(), xiFactor));
    }

    lattice.periodicity().toggleAll(false);
    lattice.periodicity().toggle(0, true);
    lattice.periodicity().toggle(2, true);

    lattice.initialize();
}

template <typename T>
std::unique_ptr<MultiScalarField3D<T> > computeDissipation(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice, IncomprFlowParam<T> const &parameters)
{
    // std::unique_ptr<MultiTensorField3D<T, 6> > strain = computeStrainRateFromStress(lattice);
    auto velocity = computeVelocity(lattice);
    std::unique_ptr<MultiTensorField3D<T, 6> > strain = computeStrainRate(*velocity);
    std::unique_ptr<MultiScalarField3D<T> > strainSquared =
        fullIndexContractionOfSymmetricTensors<T, (plint)3>(*strain, *strain);
    auto dissipation = multiply((T)2 * parameters.getLatticeNu(), *strainSquared);

    return dissipation;
}

template <typename T>
T computeTotalDissipation(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice, IncomprFlowParam<T> const &parameters)
{
    auto dissipation = computeDissipation(lattice, parameters);
    return computeSum(*dissipation);
}

template <class BlockLatticeT>
void writeVTK(BlockLatticeT &lattice, IncomprFlowParam<T> const &parameters, plint iter)
{
    T dx = parameters.getDeltaX();
    T dt = parameters.getDeltaT();

    // VtkImageOutput3D<T> vtkOut(createFileName("vtk", iter, 6), dx);
    ParallelVtkImageOutput3D<T> vtkOut(createFileName("vtk", iter, 6), 7, dx);

    vtkOut.writeData<3, float>(*computeVelocity(lattice), "velocity", dx / dt);
    vtkOut.writeData<float>(*computeVelocityNorm(lattice), "velocityNorm", dx / dt);
    vtkOut.writeData<float>(*computeRhoBar(lattice), "rhoBar", 1.);
    vtkOut.writeData<3, float>(*computeVorticity(*computeVelocity(lattice)), "vorticity", 1. / dt);
    vtkOut.writeData<float>(*computeQcriterion(lattice), "q-criterion", 1. / dt);
    vtkOut.writeData<float>(
        *computeExternalScalar(lattice, DESCRIPTOR<T>::ExternalField::sigmaBeginsAt), "sigma", 1.);
    vtkOut.writeData<float>(
        *computeDissipation(lattice, parameters), "dissipation", 1. / (dt * dt * dt));
}

std::vector<T> computeAverageVelocityProfile(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice, T absorption)
{
    plint numCells = getAbsorptionCells(lattice.getNy() - 1, absorption);
    auto velocity = computeVelocity(lattice);
    std::vector<T> avgVelocityProfile;
    for (plint iY = numCells; iY < lattice.getNy() - numCells; ++iY) {
        Box3D slice(0, lattice.getNx() - 1, iY, iY, 0, lattice.getNz() - 1);
        auto avgVel = computeAverage(*velocity, slice);
        avgVelocityProfile.push_back(avgVel[0]);
    }
    return avgVelocityProfile;
}

T computeDeltaM(std::vector<T> const &averageVelocityProfile, IncomprFlowParam<T> &parameters)
{
    T deltaM = T();
    for (plint iY = 0; iY < (plint)averageVelocityProfile.size(); ++iY) {
        deltaM += (0.25 - util::sqr(averageVelocityProfile[iY] / parameters.getLatticeU()));
    }
    return deltaM;
}

plint nStep(T time, T deltaT)
{
    return (plint)(time / deltaT + (T)0.5);
}

int main(int argc, char *argv[])
{
    plbInit(&argc, &argv);
    argparse::ArgumentParser program("mixinLayer3d");

    T cSmago = 0.0;
    program.add_argument("-c", "--csmago")
        .help("smagorinsky constant value")
        .required()
        .default_value(0.16)
        .store_into(cSmago);

    T absorption = 0.0;
    program.add_argument("--absorption")
        .help("absorption layer width proportion [0-1]")
        .required()
        .default_value(0.0)
        .store_into(absorption);

    T amplitude = 0.0;
    program.add_argument("--amplitude")
        .help("amplitude of the perturbation [0-1]")
        .required()
        .default_value(0.1)
        .store_into(amplitude);

    try {
        program.parse_args(argc, argv);
    } catch (const std::exception &err) {
        std::cerr << err.what() << std::endl;
        std::cerr << program;
        std::exit(1);
    }

    global::directories().setOutputDir("./tmp/");
    // defaultMultiBlockPolicy3D().toggleBlockingCommunication(true);

    IncomprFlowParam<T> parameters(
        (T)5e-2,  // uMax
        (T)800.,  // Re
        1,        // N
        64.,      // lx
        64.,      // ly
        64.       // lz
    );
    const T logT = (T)1 / (T)10;
#ifndef PLB_REGRESSION
    const T vtkSave = (T)1;
    const T maxT = (T)600.1;
#else
    const T maxT = (T)0.51;
#endif
    pcout << "omega= " << parameters.getOmega() << std::endl;
    writeLogFile(parameters, "3D Mixing Layer");

    Dynamics<T, DESCRIPTOR> *dyn = new WaveAbsorptionDynamics<T, DESCRIPTOR>(
        // new ConsistentSmagorinskyCompleteRegularizedBGKdynamics<T, DESCRIPTOR>(
        //     parameters.getOmega(), cSmago));
        new ConsistentSmagorinskyBGKdynamics<T, DESCRIPTOR>(parameters.getOmega(), cSmago));
    // new SmagorinskyBGKdynamics<T, DESCRIPTOR>(parameters.getOmega(), cSmago));
    MultiBlockLattice3D<T, DESCRIPTOR> lattice(
        parameters.getNx(), parameters.getNy(), parameters.getNz(), dyn->clone());
    defineDynamics(lattice, lattice.getBoundingBox(), dyn->clone());

    OnLatticeBoundaryCondition3D<T, DESCRIPTOR> *boundaryCondition =
        createInterpBoundaryCondition3D<T, DESCRIPTOR>();

    mixinLayerSetup(lattice, parameters, amplitude, absorption, *boundaryCondition);

    std::vector<T> iniAvgVelocityProfile = computeAverageVelocityProfile(lattice, absorption);
    T iniDeltaM = computeDeltaM(iniAvgVelocityProfile, parameters);
    T deltaT = parameters.getLatticeU() / iniDeltaM;

    pcout << "Starting simulation" << std::endl;
    plb_ofstream deltaMfile("./tmp/delta_m.dat");

#ifndef PLB_REGRESSION
    T previousIterationTime = T();
#endif
    // Loop over main time iteration.
    for (plint iT = 0; iT < nStep(maxT, deltaT); ++iT) {
        global::timer("mainLoop").restart();

#ifndef PLB_REGRESSION
        if (iT % std::max(nStep(vtkSave, deltaT), (plint)1) == 0) {
            pcout << "Saving VTK file ..." << endl;
            writeVTK(lattice, parameters, iT);
        }
#endif

        if (iT % std::max(nStep(logT, deltaT), (plint)1) == 0) {
            pcout << "step " << iT << "; t=" << iT * parameters.getDeltaT();
        }

        // Execute a time iteration.
        lattice.collideAndStream();

        // Access averages from internal statistics ( their value is defined
        //   only after the call to lattice.collideAndStream() )
        if (iT % std::max(nStep(logT, deltaT), (plint)1) == 0) {
            plb_ofstream velFile(("./tmp/velocity_" + stringify(iT) + ".dat").c_str());
            std::vector<T> avgVelocityProfile = computeAverageVelocityProfile(lattice, absorption);
            T deltaM = computeDeltaM(avgVelocityProfile, parameters);
            deltaMfile << iT * deltaT << " " << setprecision(10) << deltaM << " "
                       << " " << computeTotalDissipation(lattice, parameters) << std::endl;
            for (plint iY = 0; iY < (plint)avgVelocityProfile.size(); ++iY) {
                velFile << ((T)iY + getAbsorptionCells(parameters.getNy() - 1, absorption)
                            - (T)parameters.getNy() / 2)
                               / deltaM
                        << " " << avgVelocityProfile[iY] << std::endl;
            }

            velFile.close();
            pcout << "; av energy= " << setprecision(10) << getStoredAverageEnergy<T>(lattice)
                  << "; av rho= " << setprecision(10) << getStoredAverageDensity<T>(lattice)
                  << endl;
#ifndef PLB_REGRESSION
            pcout << "Time spent during previous iteration: " << previousIterationTime << endl;

#endif
        }

#ifndef PLB_REGRESSION
        previousIterationTime = global::timer("mainLoop").stop();
#endif
    }
    deltaMfile.close();

    delete boundaryCondition;
}
