#ifndef GRAYSCALE_DYNAMICS_TEMPLATES_H
#define GRAYSCALE_DYNAMICS_TEMPLATES_H

#include "core/globalDefs.h"
#include "core/cell.h"
#include "core/util.h"
#include "latticeBoltzmann/offEquilibriumTemplates.h"
#include "latticeBoltzmann/dynamicsTemplates.h"
#include <cmath>

namespace plb {

template <typename T, class Descriptor>
struct grayscaleDynamicsTemplatesImpl;

template <typename T, template <typename U> class Descriptor>
struct grayscaleDynamicsTemplates {
    // passthrough for when using cell instead of raw populations
    static T bgk_ma2_grayscale_collision(
        Cell<T, Descriptor> &cell, T rhoBar, Array<T, Descriptor<T>::d> const &j, T omega,
        T grayscaleSolidFraction)
    {
        return grayscaleDynamicsTemplatesImpl<T, typename Descriptor<T>::BaseDescriptor>::
            bgk_ma2_grayscale_collision(
                cell.getRawPopulations(), rhoBar, j, omega, grayscaleSolidFraction);
    }
};

template <typename T, class Descriptor>
struct grayscaleDynamicsTemplatesImpl {
    // computation of the grayscale BGK collision with second order equilibrium dynamics
    static T bgk_ma2_grayscale_collision(
        Array<T, Descriptor::q> &f, T rhoBar, Array<T, Descriptor::d> const &j, T omega,
        T grayscaleSolidFraction)
    {
        Array<T, Descriptor::q> ftmp(f);

        T invRho = Descriptor::invRho(rhoBar);
        const T jSqr = VectorTemplateImpl<T, Descriptor::d>::normSqr(j);

        // Standard BGK
        for (plint iPop = 0; iPop < Descriptor::q; ++iPop) {
            plint iOpp = indexTemplates::opposite<Descriptor>(iPop);

            f[iPop] = (T(1) - grayscaleSolidFraction)
                          * (f[iPop] * (T(1) - omega)
                             + omega
                                   * dynamicsTemplatesImpl<T, Descriptor>::bgk_ma2_equilibrium(
                                       iPop, rhoBar, invRho, j, jSqr))
                      + grayscaleSolidFraction * ftmp[iOpp];
        }

        return jSqr * invRho * invRho;
    }
};

}  // namespace plb

#endif  // GRAYSCALE_DYNAMICS_TEMPLATES_H
