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

/*
 * This code solves multiphase flow in resolved and homogenized (i.e. unresolved)
 * porous media. It introduces the homogenized multicomponent Shan-Chen
 * method. The flow around and through homogenized porous obstacles is
 * taken as an example.
 *
 * For further details see the corresponding paper:
 * https://doi.org/10.1016/j.advwatres.2022.104320
 * https://arxiv.org/abs/2206.11524
 */

#include "palabos3D.h"
#include "palabos3D.hh"

#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <time.h>

using namespace plb;
using namespace std;

typedef double T;  // Use double-precision arithmetics
// Use a grid which additionally to the f's stores two variables for the external force term,
// a solid fraction as permeability measure for each solid phase, and an ID for each solid phase.
#define DESCRIPTOR descriptors::GrayscaleForcedShanChenD3Q19Descriptor

// Create gifs
void writeGif(MultiBlockLattice3D<T, DESCRIPTOR> &lattice, string im_name, plint iT)
{
    const plint imSize = 300;
    const plint nx = lattice.getNx();
    const plint ny = lattice.getNy();
    const plint nz = lattice.getNz();
    Box3D slice(0, nx, 0, ny, nz / 2, nz / 2);

    ImageWriter<T> imageWriter("leeloo.map");
    imageWriter.writeScaledGif(
        createFileName(im_name, iT, 8), *computeDensity(lattice, slice), imSize, imSize);
}

// Initialize simulation domain
void PorousMediaInit(
    MultiBlockLattice3D<T, DESCRIPTOR> &lattice1, MultiBlockLattice3D<T, DESCRIPTOR> &lattice2,
    T rhoMain, T rhoRes, T forceX)
{
    Array<T, 3> zeroVelocity(0., 0., 0.);
    Box3D inlet(0, 2, 0, lattice1.getNy() - 1, 0, lattice1.getNz() - 1);

    initializeAtEquilibrium<T, DESCRIPTOR>(
        lattice1, lattice1.getBoundingBox(), rhoRes, zeroVelocity);
    initializeAtEquilibrium<T, DESCRIPTOR>(
        lattice2, lattice2.getBoundingBox(), rhoMain, zeroVelocity);
    initializeAtEquilibrium<T, DESCRIPTOR>(lattice1, inlet, rhoMain, zeroVelocity);
    initializeAtEquilibrium<T, DESCRIPTOR>(lattice2, inlet, rhoRes, zeroVelocity);

    // Define a body force on the whole fluid lattices
    Array<T, 3> force(forceX, (T)0, (T)0);
    setExternalVector(
        lattice1, lattice1.getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt, force);
    setExternalVector(
        lattice2, lattice2.getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt, force);

    lattice2.initialize();
    lattice1.initialize();
}

int main(int argc, char *argv[])
{
    // Declaration of variables
    plbInit(&argc, &argv);

    std::string fNameOut;
    plint nx, ny, nz;

    T omega_1, omega_2;
    T G, Gads_1, Gads_2;
    T grayscaleSolidFrac_1, grayscaleSolidFrac_2;
    T rhoMain, rhoRes;
    T forceIn;

    plint it_sim;
    plint it_gif;

    string xmlFname;
    try {
        global::argv(1).read(xmlFname);
    } catch (PlbIOException &exception) {
        pcout << "Wrong parameters; the syntax is: " << (std::string)global::argv(0)
              << " input-file.xml" << std::endl;
        return -1;
    }

    // Read input parameters from the XML file.
    pcout << "Reading inputs from xml file \n";
    try {
        XMLreader document(xmlFname);

        document["geometry"]["size"]["x"].read(nx);  // x-dim
        document["geometry"]["size"]["y"].read(ny);  // y-dim
        document["geometry"]["size"]["z"].read(nz);  // z-dim

        document["boundary"]["forceInlet"].read(forceIn);  // force in x

        document["fluids"]["G"].read(G);              // MCSC phase interaction parameter
        document["fluids"]["omega_1"].read(omega_1);  // 1 / relaxation time of fluid #1
        document["fluids"]["omega_2"].read(omega_2);  // 1 / relaxation time of fluid #2
        document["fluids"]["Gads_1"].read(
            Gads_1);  // MCSC solid-fluid interaction parameter of fluid #1
        document["fluids"]["Gads_2"].read(
            Gads_2);  // MCSC solid-fluid interaction parameter of fluid #2
        document["fluids"]["rhoMain"].read(rhoMain);  // main density
        document["fluids"]["rhoRes"].read(rhoRes);    // residual density
        document["fluids"]["grayscaleSolidFrac_1"].read(
            grayscaleSolidFrac_1);  // solid fraction of solid #1 w.r.t. fluid #1
        document["fluids"]["grayscaleSolidFrac_2"].read(
            grayscaleSolidFrac_2);  // solid fraction of solid #1 w.r.t. fluid #2

        document["output"]["out_folder"].read(fNameOut);  // path to output folder
        document["output"]["simTime"].read(it_sim);       // maximum iterations
        document["output"]["it_gif"].read(it_gif);        // frequency gif output
    } catch (PlbIOException &exception) {
        pcout << exception.what() << std::endl;
        pcout << exception.what() << std::endl;
        return -1;
    }

    std::string outDir = fNameOut;
    makeDirectory(fNameOut, false);

#ifdef PLB_REGRESSION
    it_sim = 100;
    it_gif = 10;
#endif

    // ExternalMomentGrayscaleBGKdynamics correspond to BGK dynamics with an external
    // force field and an additional field 'solidFraction', i.e. an interpolation
    // factor for the influence of nano-pores. Lattices are initialized with
    // solidFraction = 0 and afterwards cells with solidFraction = ]0, 1] are defined.
    MultiBlockLattice3D<T, DESCRIPTOR> lattice1(
        nx, ny, nz, new ExternalMomentGrayscaleBGKdynamics<T, DESCRIPTOR>(omega_1));
    MultiBlockLattice3D<T, DESCRIPTOR> lattice2(
        nx, ny, nz, new ExternalMomentGrayscaleBGKdynamics<T, DESCRIPTOR>(omega_2));

    // Scalar field used for indicating solid regions
    MultiScalarField3D<int> solidField(nx, ny, nz, 0);
    // Define domain sections
    Box3D inlet(0, 3, 0, ny - 1, 0, nz - 1);
    Box3D outlet(nx - 4, nx - 1, 0, ny - 1, 0, nz - 1);
    Box3D box1(
        round((nx - 1) * 1 / 6), round((nx - 1) * 2 / 6), round((ny - 1) * 1 / 4),
        round((ny - 1) * 3 / 4), round((nz - 1) * 1 / 4), round((nz - 1) * 3 / 4));
    Box3D box2(
        round((nx - 1) * 3 / 6), round((nx - 1) * 4 / 6), round((ny - 1) * 1 / 4),
        round((ny - 1) * 3 / 4), round((nz - 1) * 1 / 4), round((nz - 1) * 3 / 4));

    // Make all Fields/Lattices y/z-direction periodic.
    lattice1.periodicity().toggle(1, true);
    lattice2.periodicity().toggle(1, true);
    lattice1.periodicity().toggle(2, true);
    lattice2.periodicity().toggle(2, true);
    solidField.periodicity().toggle(1, true);
    solidField.periodicity().toggle(2, true);

    // Adding omega and MCSC solid-fluid interaction parameters to vectors
    std::vector<T> constOmegaValues;
    constOmegaValues.push_back(omega_1);
    constOmegaValues.push_back(omega_2);
    std::vector<T> constGadsValues;
    constGadsValues.push_back(Gads_1);
    constGadsValues.push_back(Gads_2);

    // Assign solid regions
    applyProcessingFunctional(new IniConstScalarFunctional3D<int>(1), box1, {&solidField});
    applyProcessingFunctional(new IniConstScalarFunctional3D<int>(1), box2, {&solidField});

    // Assign corresponding solid fractions
    // The solid fraction is an interpolation factor = [0,1] that interpolates between pure fluid
    // behavior (= 0) and pure solid behavior (= 1). It is used in the dynamics and as indicator for
    // solid phase = [0,1] when calculating adhesion force in Shan-Chen method; compares to s(x,t)
    // in 'H. Huang, Phys Rev E 76 (2007)'.
    setExternalScalar(
        lattice1, solidField, 1, lattice1.getBoundingBox(),
        DESCRIPTOR<T>::ExternalField::grayscaleSolidFractionBeginsAt, grayscaleSolidFrac_1);
    setExternalScalar(
        lattice2, solidField, 1, lattice2.getBoundingBox(),
        DESCRIPTOR<T>::ExternalField::grayscaleSolidFractionBeginsAt, grayscaleSolidFrac_2);

    // Assign corresponding solid phase IDs
    setExternalScalar(
        lattice1, solidField, 1, lattice1.getBoundingBox(),
        DESCRIPTOR<T>::ExternalField::solidPhaseTypeBeginsAt, 1.0);
    setExternalScalar(
        lattice2, solidField, 1, lattice2.getBoundingBox(),
        DESCRIPTOR<T>::ExternalField::solidPhaseTypeBeginsAt, 1.0);

    // Adding lattices to vector
    vector<MultiBlockLattice3D<T, DESCRIPTOR> *> blockLattices;
    blockLattices.push_back(&lattice1);
    blockLattices.push_back(&lattice2);

    // Add grayscale multi-component Shan-Chen data processor with adhesion term
    // to processing functionals and call it manually each timestep (see below)
    integrateProcessingFunctional(
        new GrayscaleAdhesionShanChenMultiComponentProcessor3D<T, DESCRIPTOR>(
            G, constGadsValues, constOmegaValues),
        lattice1.getBoundingBox(), blockLattices, -1);

    // Initialize simulation domain
    PorousMediaInit(lattice1, lattice2, rhoMain, rhoRes, forceIn);

    // Call grayscale multi-component Shan-Chen data processor once
    lattice1.executeInternalProcessors(-1);

    // Main loop
    pcout << " Started main loop! " << std::endl;
    for (plint iT = 0; iT <= it_sim; ++iT) {
        // Central command
        lattice2.collideAndStream();
        lattice1.collideAndStream();

        // Boundary condition
        Array<T, 3> zeroVelocity(0., 0., 0.);
        initializeAtEquilibrium(lattice1, inlet, rhoMain, zeroVelocity);
        initializeAtEquilibrium(lattice2, inlet, rhoRes, zeroVelocity);
        initializeAtEquilibrium(lattice1, outlet, rhoRes, zeroVelocity);
        initializeAtEquilibrium(lattice2, outlet, rhoMain, zeroVelocity);

        // Call grayscale multi-component Shan-Chen data processor
        lattice1.executeInternalProcessors(-1);

        // Data output
        if (iT % it_gif == 0 && iT > 0) {
#ifndef PLB_REGRESSION
            std::string f1GIF = fNameOut + "f1_";
            writeGif(lattice1, f1GIF, iT);
#endif

            std::unique_ptr<MultiScalarField3D<T> > rho(computeDensity(lattice1));
            pcout << iT << ": Average rho fluid one = " << computeAverage(*rho) << endl;
            pcout << "Minimum density: " << computeMin(*rho) << endl;
            pcout << "Maximum density: " << computeMax(*rho) << endl;
        }
    }
}
