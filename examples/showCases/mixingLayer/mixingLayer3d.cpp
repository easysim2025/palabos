/* This file is part of the Palabos library.
 *
 * The Palabos softare is developed since 2011 by FlowKit-Numeca Group Sarl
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
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "atomicBlock/dataField3D.h"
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
#define DESCRIPTOR descriptors::D3Q19Descriptor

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
    InitialMixingLayerFunctional3D(
        IncomprFlowParam<T> parameters_, T amplitude_, uint32_t const *seed_) :
        parameters(parameters_), amplitude(amplitude_), seed(seed_)
    { }

    virtual void process(Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
    {
        T rho = (T)1;

        const plint nx = parameters.getNx();
        const plint ny = parameters.getNy();
        const plint nz = parameters.getNz();

        T waveNumbers[12][2] = {{8, 0}, {4, 0},  {2, 0}, {1, 0},  {8, 8}, {8, -8},
                                {4, 4}, {4, -4}, {2, 2}, {2, -2}, {1, 1}, {1, -1}};

        Dot3D relativeOffset = lattice.getLocation();
        sitmo::prng_engine eng(*seed);
        plint rng_index = 0;
        for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
            plint globalX = nx * (iX + relativeOffset.x);
            plint aX = iX + relativeOffset.x;
            for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
                plint globalY = nz * (iY + relativeOffset.y + globalX);
                plint aY = iY + relativeOffset.y;

                for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                    plint aZ = iZ + relativeOffset.z;

                    Array<T, Descriptor<T>::d> u;
                    u.resetToZero();

                    u[0] =
                        0.5 * parameters.getLatticeU()
                        * std::erf(
                            ((T)aY - (T)ny / (T)2) / sqrt(2 * M_PI) * parameters.getResolution());

                    plint globalZ = iZ + relativeOffset.z + globalY;

                    PLB_ASSERT(globalZ >= rng_index);
                    if (globalZ > rng_index) {
                        eng.discard(globalZ - rng_index);
                        rng_index = globalZ;
                    }

                    T perturbation[3] = {T(), T(), T()};
                    T rand_num = (T)eng() / (T)sitmo::prng_engine::max();
                    for (plint i = 0; i < 12; ++i) {
                        T kx = 2 * M_PI * waveNumbers[i][0] / nx;
                        T kz = 2 * M_PI * waveNumbers[i][1] / nz;
                        T phase = i > 3 ? 2 * M_PI * rand_num : T();
                        perturbation[0] +=
                            cos(kx * aX + kz * aZ + phase) + sin(kx * aX + kz * aZ + phase);
                        perturbation[1] += sin(kx * aX + kz * aZ + phase);
                        perturbation[2] += -sin(kx * aX + kz * aZ + phase);
                    }

                    for (int i = 0; i < 3; ++i) {
                        perturbation[i] *=
                            amplitude * parameters.getLatticeU()
                            * exp(
                                -0.5
                                * util::sqr(((T)aY - (T)ny / (T)2) / parameters.getResolution()));
                    }
                    for (int i = 0; i < 3; ++i) {
                        u[i] += perturbation[i];
                    }

                    iniCellAtEquilibrium(lattice.get(iX, iY, iZ), rho, u);
                    ++rng_index;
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
    uint32_t const *seed;
};

void mixinLayerSetup(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice, IncomprFlowParam<T> const &parameters,
    OnLatticeBoundaryCondition3D<T, DESCRIPTOR> &boundaryCondition)
{
    const plint nx = parameters.getNx();
    const plint ny = parameters.getNy();
    const plint nz = parameters.getNz();
    Box3D top = Box3D(0, nx - 1, ny - 1, ny - 1, 0, nz - 1);
    Box3D bottom = Box3D(0, nx - 1, 0, 0, 0, nz - 1);

    boundaryCondition.addVelocityBoundary1P(top, lattice, boundary::freeslip);
    boundaryCondition.addVelocityBoundary1N(bottom, lattice, boundary::freeslip);
    // boundaryCondition.addVelocityBoundary1P(top, lattice, boundary::dirichlet);
    // boundaryCondition.addVelocityBoundary1N(bottom, lattice, boundary::dirichlet);
    // setBoundaryVelocity(lattice, top, {parameters.getLatticeU() / 2, T(), T()});
    // setBoundaryVelocity(lattice, bottom, {-parameters.getLatticeU() / 2, T(), T()});

    T amplitude = 0.005;
    uint32_t seed = 1;

    applyProcessingFunctional(
        new InitialMixingLayerFunctional3D<T, DESCRIPTOR>(parameters, amplitude, &seed),
        lattice.getBoundingBox(), lattice);

    lattice.periodicity().toggleAll(false);
    lattice.periodicity().toggle(0, true);
    lattice.periodicity().toggle(2, true);

    lattice.initialize();
}

template <typename T>
std::unique_ptr<MultiScalarField3D<T> > computeDissipation(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice, IncomprFlowParam<T> const &parameters)
{
    std::unique_ptr<MultiTensorField3D<T, 6> > strain = computeStrainRateFromStress(lattice);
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
    ParallelVtkImageOutput3D<T> vtkOut(createFileName("vtk", iter, 6), 5, dx);

    vtkOut.writeData<3, float>(*computeVelocity(lattice), "velocity", dx / dt);
    vtkOut.writeData<float>(*computeVelocityNorm(lattice), "velocityNorm", dx / dt);
    vtkOut.writeData<3, float>(*computeVorticity(*computeVelocity(lattice)), "vorticity", 1. / dt);
    vtkOut.writeData<float>(*computeQcriterion(lattice), "q-criterion", 1. / dt);
    vtkOut.writeData<float>(
        *computeDissipation(lattice, parameters), "dissipation", 1. / (dt * dt * dt));
}

std::vector<T> computeAverageVelocityProfile(MultiBlockLattice3D<T, DESCRIPTOR> &lattice)
{
    auto velocity = computeVelocity(lattice);
    std::vector<T> avgVelocityProfile;
    for (plint iY = 0; iY < lattice.getNy(); ++iY) {
        Box3D slice(0, lattice.getNx() - 1, iY, iY, 0, lattice.getNz() - 1);
        auto avgVel = computeAverage(*velocity, slice);
        avgVelocityProfile.push_back(avgVel[0]);
    }
    return avgVelocityProfile;
}

T computeDeltaM(std::vector<T> const &averageVelocityProfile, IncomprFlowParam<T> &parameters)
{
    T deltaM = T();
    for (plint iY = 0; iY < parameters.getNy(); ++iY) {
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
    const T logT = (T)1 / (T)50;
#ifndef PLB_REGRESSION
    const T vtkSave = (T)1;
    const T maxT = (T)400.1;
#else
    const T maxT = (T)0.51;
#endif
    pcout << "omega= " << parameters.getOmega() << std::endl;
    writeLogFile(parameters, "3D Mixing Layer");

    T omega = parameters.getOmega();
    T cSmago = 0.16;

    MultiBlockLattice3D<T, DESCRIPTOR> lattice(
        parameters.getNx(), parameters.getNy(), parameters.getNz(),
        new ConsistentSmagorinskyBGKdynamics<T, DESCRIPTOR>(omega, cSmago));

    OnLatticeBoundaryCondition3D<T, DESCRIPTOR> *boundaryCondition =
        createInterpBoundaryCondition3D<T, DESCRIPTOR>();

    mixinLayerSetup(lattice, parameters, *boundaryCondition);

    std::vector<T> iniAvgVelocityProfile = computeAverageVelocityProfile(lattice);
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
            std::vector<T> avgVelocityProfile = computeAverageVelocityProfile(lattice);
            T deltaM = computeDeltaM(avgVelocityProfile, parameters);
            deltaMfile << iT * parameters.getLatticeU() / iniDeltaM << " " << setprecision(10)
                       << deltaM << " "
                       << " " << computeTotalDissipation(lattice, parameters) << std::endl;
            for (plint iY = 0; iY < parameters.getNy(); ++iY) {
                velFile << ((T)iY - (T)parameters.getNy() / 2) / deltaM << " "
                        << avgVelocityProfile[iY] << std::endl;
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
